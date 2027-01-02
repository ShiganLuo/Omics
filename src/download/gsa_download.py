#!/usr/bin/env python3
"""Download NGDC/GSA (CNCB) run files from a GSA runinfo table.

GSA files live under https://download.cncb.ac.cn/<bucket>/<submission>/<run>/<file>
where <bucket> is one of gsa1..gsa6 (depends on the submission). The bucket is
auto-discovered by probing the table's first run, or passed explicitly.
The per-submission md5sum.txt is fetched when available and verified after
download; size and gzip integrity are checked for every file.
"""
import argparse
import fcntl
import hashlib
import logging
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

_SRC_DIR = Path(__file__).resolve().parent.parent.parent
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))
from src.common.util.SepUtil import detect_delimiter
from src.download.LogUtil import setup_logger

logger: logging.Logger = logging.getLogger("GSA_DOWNLOAD")

_BASE_URL = "https://download.cncb.ac.cn"
_BUCKETS = [f"gsa{i}" for i in range(1, 9)]
_ABORT_EVENT = threading.Event()


class NetworkHijackedError(RuntimeError):
    """Downloaded payload is a captive-portal page instead of gzip data."""


def _gzip_magic_ok(path: Path) -> bool:
    with open(path, "rb") as fh:
        head = fh.read(2)
    return head == b"\x1f\x8b"


def _probe_url(url: str, timeout: int = 30) -> bool:
    cmd = ["curl", "-s", "-o", "/dev/null", "-w", "%{http_code}",
           "-r", "0-0", "--max-time", str(timeout), url]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
    except subprocess.TimeoutExpired:
        return False
    return res.stdout.strip() in {"200", "206"}


def build_gsa_url(run: str, filename: str, submission: str,
                  bucket: str, base_url: str = _BASE_URL) -> str:
    return f"{base_url}/{bucket}/{submission}/{run}/{filename}"


def resolve_bucket(sample_url_fn, override: Optional[str] = None,
                   attempts: int = 3) -> str:
    """Find the gsa bucket holding the submission by probing one file.

    NGDC throttles bursty clients: a probe can time out transiently even
    though the bucket is fine, so retry the whole sweep a few times.
    """
    if override:
        return override
    for _ in range(attempts):
        for bucket in _BUCKETS:
            if _probe_url(sample_url_fn(bucket)):
                return bucket
        time.sleep(10)
    raise RuntimeError(
        "No gsa bucket (gsa1..gsa8) answered the probe; rerun later or pass -b/--bucket")


def fetch_md5_table(url: str, timeout: int = 60) -> Dict[str, str]:
    """Return {run: md5} from a GSA md5sum.txt ('<md5>\\t/CRA/CRR/file')."""
    cmd = ["curl", "-fsSL", "--max-time", str(timeout), url]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
    except subprocess.TimeoutExpired:
        return {}
    if res.returncode != 0:
        return {}
    table: Dict[str, str] = {}
    for line in res.stdout.splitlines():
        parts = line.split()
        if len(parts) == 2:
            run = Path(parts[1]).parent.name
            table[run] = parts[0]
    return table


def file_md5(path: Path, chunk: int = 8 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def _download_curl(url: str, dest: Path, retries: int, timeout: int) -> None:
    part = dest.with_suffix(dest.suffix + ".part")
    cmd = ["curl", "-fSL", "-C", "-", "--retry", str(retries),
           "--retry-delay", "10", "--connect-timeout", "30",
           "--max-time", str(timeout), "-o", str(part), url]
    res = subprocess.run(cmd)
    if res.returncode != 0:
        raise RuntimeError(f"curl exit {res.returncode}")
    part.replace(dest)


def _download_aria2c(url: str, dest: Path, connections: int, retries: int,
                     timeout: int = 0) -> None:
    cmd = ["aria2c", "-x", str(connections), "-s", str(connections),
           "-k", "1M", "--continue=true", "--auto-file-renaming=false",
           "--file-allocation=none", "--max-tries", str(retries),
           "--retry-wait", "5", "--summary-interval=30",
           "--console-log-level=warn", "--dir", str(dest.parent),
           "--out", dest.name, url]
    try:
        res = subprocess.run(cmd, timeout=timeout or None)
    except subprocess.TimeoutExpired:
        # aria2c handles SIGTERM by flushing its .aria2 control file; the
        # next attempt resumes from there.
        raise RuntimeError(f"aria2c timeout after {timeout}s")
    if res.returncode != 0:
        raise RuntimeError(f"aria2c exit {res.returncode}")


def _verify(run: str, dest: Path, expected: Optional[int], md5: Optional[str],
            gzip_test: bool) -> Optional[str]:
    """Return None when dest passes checks, else the failure tag."""
    if not _gzip_magic_ok(dest):
        _ABORT_EVENT.set()
        raise NetworkHijackedError(f"{dest} is not a gzip stream")
    if expected and dest.stat().st_size != expected:
        logger.error(f"{run} | size mismatch: {dest.stat().st_size} != {expected}")
        return "size_mismatch"
    if gzip_test and subprocess.run(["gzip", "-t", str(dest)]).returncode != 0:
        logger.error(f"{run} | gzip integrity check failed")
        return "gzip_bad"
    if md5:
        got = file_md5(dest)
        if got != md5:
            logger.error(f"{run} | md5 mismatch: {got} != {md5}")
            return "md5_mismatch"
    return None


def download_one(task: Dict, args: argparse.Namespace) -> str:
    run = task["run"]
    url = task["url"]
    dest: Path = Path(args.outdir) / task["filename"]
    expected = task["size"]
    md5 = task.get("md5")

    if _ABORT_EVENT.is_set():
        return f"{run}\taborted"

    ctrl = dest.with_name(dest.name + ".aria2")
    if dest.exists() and not args.overwrite:
        if ctrl.exists():
            logger.info(f"{run} | partial download (aria2 control file), resume")
        elif expected and dest.stat().st_size == expected:
            fail = _verify(run, dest, expected, md5, args.gzip_test)
            if fail is None:
                logger.info(f"{run} | already complete ({expected} bytes), skip")
                return f"{run}\tskipped"
            logger.warning(f"{run} | existing file fails {fail}, restart")
            dest.unlink()
        elif expected and dest.stat().st_size > expected:
            logger.warning(f"{run} | size larger than expected, restart")
            dest.unlink()
        else:
            logger.info(f"{run} | partial file present, resume")

    last_fail = "failed"
    for attempt in range(1, args.attempts + 1):
        if _ABORT_EVENT.is_set():
            return f"{run}\taborted"
        logger.info(f"{run} | attempt {attempt}/{args.attempts} {url}")
        try:
            if args.method == "aria2c":
                _download_aria2c(url, dest, args.connections, 0,
                                 args.attempt_timeout)
            else:
                _download_curl(url, dest, args.retries, args.timeout)
        except Exception as exc:  # noqa: BLE001
            logger.error(f"{run} | download failed: {exc}")
            last_fail = "failed"
        else:
            if not dest.exists():
                logger.error(f"{run} | file missing after download")
                last_fail = "failed"
            else:
                last_fail = _verify(run, dest, expected, md5, args.gzip_test) or ""
                if last_fail == "":
                    size_mb = dest.stat().st_size / 1024 / 1024
                    logger.info(f"{run} | verified ({size_mb:.1f} MiB)")
                    return f"{run}\tok"
        if attempt < args.attempts:
            time.sleep(args.retry_wait)
    return f"{run}\t{last_fail}"


def load_tasks(args: argparse.Namespace) -> List[Dict]:
    sep = detect_delimiter(args.runinfo)
    df = pd.read_csv(args.runinfo, sep=sep, dtype=str).fillna("")
    run_col = args.run_col if args.run_col in df.columns else "Run"
    if run_col not in df.columns:
        raise SystemExit(f"run column {run_col!r} not found in {args.runinfo}")

    tasks: List[Dict] = []
    sample = df.to_dict("records")[0]
    submission = args.submission or sample.get("Submission", "") or \
        sample.get("BioProject", "")

    def url_for(bucket: str, row: Dict = sample) -> str:
        filename = row.get("FileName") or f"{row[run_col]}.fq.gz"
        return build_gsa_url(row[run_col], filename, submission, bucket,
                             args.base_url)

    if args.url_prefix:
        bucket = None
    elif sample.get("Download_path"):
        bucket = None
    else:
        bucket = resolve_bucket(url_for, args.bucket)
        logger.info(f"resolved bucket {bucket} for {submission}")

    md5_table: Dict[str, str] = {}
    if bucket and not args.no_md5:
        md5_url = f"{args.base_url}/{bucket}/{submission}/md5sum.txt"
        md5_table = fetch_md5_table(md5_url)
        logger.info(f"md5sum.txt: {len(md5_table)} entries from {md5_url}")

    for row in df.to_dict("records"):
        run = row[run_col]
        filename = row.get("FileName") or f"{run}.fq.gz"
        if row.get("Download_path"):
            url = row["Download_path"]
        elif args.url_prefix:
            url = f"{args.url_prefix.rstrip('/')}/{run}/{filename}"
        else:
            url = url_for(bucket, row)
        size = row.get("FileSize", "")
        tasks.append({
            "run": run,
            "filename": filename,
            "url": url,
            "size": int(size) if size.isdigit() else None,
            "md5": md5_table.get(run) if args.verify_md5 else None,
        })
    return tasks


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="NGDC/GSA runinfo batch downloader")
    p.add_argument("-r", "--runinfo", type=Path, required=True,
                   help="GSA runinfo.tsv (Run/FileName/FileSize/Submission columns)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--run-col", default="Run", help="run accession column (default: Run)")
    p.add_argument("--submission", default=None,
                   help="override submission id (CRA...) from runinfo")
    p.add_argument("-b", "--bucket", default=None,
                   help="force gsa bucket (e.g. gsa5); default auto-probe")
    p.add_argument("--base-url", default=_BASE_URL)
    p.add_argument("--url-prefix", default=None,
                   help="force url root <prefix>/<run>/<file> instead of https bucket")
    p.add_argument("-m", "--method", choices=["aria2c", "curl"], default="aria2c")
    p.add_argument("-j", "--jobs", type=int, default=2)
    p.add_argument("--connections", type=int, default=8,
                   help="aria2c connections per file")
    p.add_argument("--retries", type=int, default=5)
    p.add_argument("--attempts", type=int, default=5,
                   help="whole-file attempts before giving up")
    p.add_argument("--retry-wait", type=int, default=30)
    p.add_argument("--attempt-timeout", type=int, default=1800,
                   help="kill and resume an aria2c attempt after N seconds (0 = never)")
    p.add_argument("--timeout", type=int, default=0, help="curl max-time seconds (0 = none)")
    p.add_argument("--verify-md5", dest="verify_md5", action="store_true", default=True)
    p.add_argument("--no-verify-md5", dest="verify_md5", action="store_false")
    p.add_argument("--no-md5", action="store_true", help="do not fetch md5sum.txt")
    p.add_argument("--gzip-test", dest="gzip_test", action="store_true", default=True)
    p.add_argument("--no-gzip-test", dest="gzip_test", action="store_false")
    p.add_argument("-w", "--overwrite", action="store_true")
    p.add_argument("-n", "--dry-run", action="store_true")
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args()


def main() -> int:
    args = parse_args()
    if args.log:
        args.log.parent.mkdir(parents=True, exist_ok=True)
    global logger
    logger = setup_logger("GSA_DOWNLOAD", log_file=str(args.log) if args.log else None)

    args.outdir.mkdir(parents=True, exist_ok=True)
    lock_fh = open(args.outdir / ".gsa_download.lock", "w")
    try:
        fcntl.flock(lock_fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        logger.error(f"another gsa_download is already writing to {args.outdir}")
        return 2
    lock_fh.write(str(os.getpid()))
    lock_fh.flush()

    tasks = load_tasks(args)
    for t in tasks:
        logger.info(f"plan | {t['run']} -> {t['url']} ({t['size']} B)")

    if args.dry_run:
        return 0

    results: List[str] = []
    hijacked = False
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(download_one, t, args): t for t in tasks}
        for fut in as_completed(futures):
            task = futures[fut]
            try:
                results.append(fut.result())
            except NetworkHijackedError as exc:
                hijacked = True
                logger.error(str(exc))
                results.append(f"{task['run']}\thijacked")

    failed = [r for r in results if not r.endswith(("ok", "skipped"))]
    if failed:
        (args.outdir / "download_failed.txt").write_text("\n".join(failed) + "\n")
        logger.error(f"{len(failed)} failed: {failed}")
    ok = sum(r.endswith(("ok", "skipped")) for r in results)
    logger.info(f"summary | {ok}/{len(tasks)} complete, {len(failed)} failed")
    if hijacked:
        logger.error("captive-portal payload detected; authenticate the network and retry")
    return 1 if failed or hijacked else 0


if __name__ == "__main__":
    sys.exit(main())
