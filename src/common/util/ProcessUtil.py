"""Child-process lifecycle management: own process group, registry and staged termination.

Design contract (maintainers read this first):

1. Every external command launched by CmdUtil must go through launch_managed():
   each child gets its own process group (start_new_session=True) and therefore
   never receives Ctrl+C directly; signals are forwarded by the parent (run.py)
   so behaviour does not depend on how the child was started.
2. Invariant: CmdUtil's launch functions (_run_cmd / _run_cmds_parallel) call
   terminate_all_children() in a try/finally. When the function returns or
   raises, every managed child and its process-group members are gone. Unix has
   no parent-death-kills-child semantics, so orphan cleanup must be explicit;
   this module is the single exit point for it.
3. run.py's exit path calls terminate_all_children() as a final sweep; its
   signal handlers contain no kill logic.
4. Staged termination: SIGINT (graceful, snakemake stops jobs and removes temp
   files) -> DEFAULT_GRACE_S grace -> SIGTERM -> short grace -> SIGKILL; a final
   best-effort SIGKILL sweep is issued per signalled process group (members
   may have inherited SIG_IGN, e.g. background jobs started with & from a
   non-interactive shell). force=True skips the graceful stage and sends
   SIGKILL immediately (used for the second signal and the final sweep).
"""
import logging
import os
import signal
import subprocess
import time
from typing import List, Optional

DEFAULT_GRACE_S = 30
KILL_GRACE_S = 5

_children: List[subprocess.Popen] = []


class SignalExit(BaseException):
    """Exception raised for an external termination signal (SIGTERM, ...).

    Inherits from BaseException rather than Exception so business code cannot
    swallow it with a blanket ``except Exception`` (e.g. the test-mode
    per-workflow error loop in run.py). It must reach the single exit path in
    __main__.

    Parameters
    ----------
    signum : int
        Signal number that triggered the exit.

    Attributes
    ----------
    signum : int
        Signal number that triggered the exit.
    """

    def __init__(self, signum: int):
        """Store the signal number that triggered the exit."""
        super().__init__(f"terminated by signal {signum}")
        self.signum = signum

    @property
    def exit_code(self) -> int:
        """Shell-style exit code for the signal (128 + signum)."""
        return 128 + self.signum


def launch_managed(cmd: List[str], cwd: Optional[str] = None,
                   env: Optional[dict] = None) -> subprocess.Popen:
    """Start a managed child in its own process group and register it.

    Parameters
    ----------
    cmd : list of str
        Command and arguments to execute.
    cwd : str, optional
        Working directory of the child.
    env : dict, optional
        Environment for the child; ``None`` inherits the parent environment.

    Returns
    -------
    subprocess.Popen
        The started process, with stdout/stderr as text pipes (same visibility
        as the former ``subprocess.run(capture_output=True)``).
    """
    p = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        cwd=cwd,
        env=env,
        start_new_session=True,
    )
    _children.append(p)
    return p


def _signal_children(children: List[subprocess.Popen], sig: int) -> None:
    """Send ``sig`` to each child's process group only (never the parent's)."""
    for p in children:
        try:
            os.killpg(os.getpgid(p.pid), sig)
        except (ProcessLookupError, PermissionError):
            try:
                p.send_signal(sig)
            except ProcessLookupError:
                pass


def _wait_children(children: List[subprocess.Popen], timeout: float) -> bool:
    """Wait up to ``timeout`` seconds for all children to exit.

    Returns
    -------
    bool
        True if every child exited, False on timeout.
    """
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if all(p.poll() is not None for p in children):
            return True
        time.sleep(0.2)
    return all(p.poll() is not None for p in children)


def terminate_all_children(grace_s: float = DEFAULT_GRACE_S,
                           force: bool = False,
                           logger: Optional[logging.Logger] = None) -> None:
    """Terminate all managed children including their process groups.

    Idempotent: safe to call repeatedly (the registry is cleared on return).

    Parameters
    ----------
    grace_s : float, default=DEFAULT_GRACE_S
        Seconds to wait after SIGINT before escalating to SIGTERM.
    force : bool, default=False
        If True, send SIGKILL immediately without waiting (used for the second
        signal and the pre-exit sweep).
    logger : logging.Logger, optional
        Logger to use; defaults to the module logger.

    Returns
    -------
    None

    Notes
    -----
    force=False runs SIGINT -> grace_s -> SIGTERM -> short grace -> SIGKILL.
    Either way a final SIGKILL sweep is sent to every signalled process group,
    so no member survives the call (members may have SIGINT inherited as
    SIG_IGN and ignore the graceful signals).
    """
    log = logger or logging.getLogger(__name__)
    alive = [p for p in _children if p.poll() is None]
    pgids = set()
    for p in alive:
        try:
            pgids.add(os.getpgid(p.pid))
        except ProcessLookupError:
            pass
    if alive:
        if force:
            _signal_children(alive, signal.SIGKILL)
        else:
            log.info("terminating %d child process(es): SIGINT -> %ds grace",
                     len(alive), grace_s)
            _signal_children(alive, signal.SIGINT)
            if not _wait_children(alive, grace_s):
                alive = [p for p in alive if p.poll() is None]
                if alive:
                    log.warning("%d child process(es) ignored SIGINT after %ds; "
                                "escalating to SIGTERM", len(alive), grace_s)
                    _signal_children(alive, signal.SIGTERM)
                    if not _wait_children(alive, KILL_GRACE_S):
                        alive = [p for p in alive if p.poll() is None]
                        if alive:
                            log.warning("%d child process(es) still alive; "
                                        "escalating to SIGKILL", len(alive))
                            _signal_children(alive, signal.SIGKILL)
                            _wait_children(alive, KILL_GRACE_S)
    for pgid in pgids:
        try:
            os.killpg(pgid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
    _children.clear()
