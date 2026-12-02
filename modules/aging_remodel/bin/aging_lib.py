#!/usr/bin/env python3
"""Self-contained helpers for the aging_remodel module engines.

Verbatim copies of the house utilities (provenance:
src/common/util/LogUtil.py setup_logger, FiberlibUtil.py atomic_write/
write_tsv/bh_fdr) per modules.md rule #0.
"""
from __future__ import annotations

import logging
import os
from typing import Optional, Sequence, TextIO


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers."""
    logger = logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()
    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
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


def write_tsv(path: str, header: Sequence[str], rows: Sequence[Sequence]) -> None:
    """Atomically write a TSV table."""
    tmp = f"{path}.tmp"
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write("\t".join(str(x) for x in header) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")
    os.replace(tmp, path)


def bh_fdr(pvals: Sequence[float]) -> list:
    """Benjamini-Hochberg FDR correction; q-values in input order."""
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank_from_end, i in enumerate(reversed(order)):
        rank = n - rank_from_end
        val = min(prev, pvals[i] * n / rank)
        q[i] = val
        prev = val
    return q
