#!/usr/bin/env python3
"""Self-contained helpers for the chainet module engines.

Verbatim copies of the house utilities (provenance:
src/common/util/LogUtil.py setup_logger, FiberlibUtil.py atomic_write/
write_tsv) per modules.md rule #0, plus a minimal .fai-indexed FASTA
window reader.
"""
from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Dict, Optional, Sequence, TextIO, Tuple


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


def load_fai(path: str) -> Dict[str, Tuple[int, int, int]]:
    """Parse a .fai index: chrom -> (offset, line_bases, line_width)."""
    out: Dict[str, Tuple[int, int, int]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                out[f[0]] = (int(f[2]), int(f[3]), int(f[4]))
    if not out:
        raise ValueError(f"empty or unparsable .fai: {path}")
    return out


def read_fasta_window(fasta: str, fai: Dict[str, Tuple[int, int, int]],
                      chrom: str, start: int, end: str | int) -> str:
    """Read [start, end) of a chromosome via the .fai byte offsets."""
    end = int(end)
    if chrom not in fai:
        raise ValueError(f"chromosome {chrom!r} missing from {fasta}.fai")
    offset, line_bases, line_width = fai[chrom]
    with open(fasta, "rb") as fh:
        def seek(pos: int) -> int:
            return offset + (pos // line_bases) * line_width + pos % line_bases

        fh.seek(seek(start))
        raw = fh.read((end - start) + (end - start) // line_bases * 2 + 16)
    seq = raw.decode("ascii", errors="ignore").replace("\n", "")
    return seq[: end - start].upper()


def co_access_score(mat, diag_excl: int = 2, box: int = 8) -> float:
    """Observed co-accessibility score (Lee et al. 2026).

    Values within diag_excl bins of the main diagonal are zeroed, a
    box x box sliding mean is applied, and the maximum is the score.
    """
    import numpy as np
    m = np.array(mat, dtype=float, copy=True)
    n = m.shape[0]
    if m.ndim != 2 or m.shape[1] != n:
        raise ValueError("co_access_score expects a square matrix")
    ii = np.arange(n)
    m[np.abs(ii[:, None] - ii[None, :]) <= diag_excl] = 0.0
    k = box
    cum = np.cumsum(np.cumsum(m, axis=0), axis=1)
    cum = np.pad(cum, ((1, 0), (1, 0)))
    sums = (cum[k:, k:] - cum[:-k, k:] - cum[k:, :-k] + cum[:-k, :-k])
    return float(sums.max() / (k * k)) if sums.size else 0.0
