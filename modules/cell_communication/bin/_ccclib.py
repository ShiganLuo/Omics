"""Private shared helpers for modules/cell_communication/bin scripts.

The body below is copied VERBATIM from src/common/util/LogUtil.py (repo rev
2026-12-14); re-sync by ast-diffing against LogUtil on touch. flatten_multi
normalizes multi-value CLI arguments (nargs list or comma-joined string)
into a flat list per modules.md 功能化 #5.
"""

from typing import Optional, TextIO, Literal
import logging
PlotFormat = Literal["png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg", "pgf", "raw", "rgba"]
def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    Parameters
    ----------
    logger_name : str
        Logger name.
    level : int, default=logging.INFO
        Logging level.
    log_file : Optional[str], default=None
        Optional log file path. If provided, file logging is enabled.
    stream : Optional[TextIO], default=None
        Console output stream for the stream handler. None keeps the
        logging default (sys.stderr); pass sys.stdout to log to stdout.

    Returns
    -------
    logging.Logger
        Configured logger instance.
    """
    logger = logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()

    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        logger.addHandler(file_handler)

    stream_handler = logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    logger.addHandler(stream_handler)

    return logger


def flatten_multi(values):
    """Normalize a multi-value CLI argument to a flat list of strings.

    Parameters:
        values: None, a list (nargs form), or a comma-joined string.

    Returns:
        Flat list of non-empty stripped strings; empty list for None/empty.
    """
    if values is None:
        return []
    items = values if isinstance(values, (list, tuple)) else [values]
    out = []
    for item in items:
        out.extend(s.strip() for s in str(item).split(",") if s.strip())
    return out
