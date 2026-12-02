#!/usr/bin/env python3
"""Self-contained shared helpers for the fiberseq family analysis engines.

Verbatim copies from src/common/util/FiberlibUtil.py and
src/common/util/LogUtil.py (modules.md rule #0: module scripts must not
import src.common; the module directory must run when copied elsewhere),
plus two additions:
- iter_bed12_blocks(): BED12 streaming that drops fibertools sentinel blocks
  (reference implementation: modules/fibertools/bin/distributed_plot.py);
- storey_q(): Storey q-value correction used by the Ramani-lab single-molecule
  papers (Yang 2026, Zhang 2026, Ostrowski 2025).
"""
from __future__ import annotations

import gzip
import logging
import os
from bisect import bisect_left
from dataclasses import dataclass, field
from typing import Dict, Iterator, List, Optional, Sequence, TextIO, Tuple

import numpy as np

# Copied from src/common/util/LogUtil.py -----------------------------------
def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    With no log_file, logs to the given stream only; with a log_file, writes
    that file as well (parent directories are created at the call site).
    """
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


# Copied from src/common/util/FiberlibUtil.py -------------------------------
BED_COLUMNS = ["chrom", "start", "end", "name", "score", "strand"]


@dataclass
class BedRecord:
    """One BED/BED12 row with its element blocks as absolute intervals."""

    chrom: str
    start: int
    end: int
    name: str = "."
    score: float = 0.0
    strand: str = "."
    blocks: List[Tuple[int, int]] = field(default_factory=list)

    def iter_blocks(self) -> Iterator[Tuple[int, int]]:
        for b in self.blocks:
            yield b


def open_maybe_gzip(path: str):
    """Open plain or gzip-compressed text file for reading."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def read_bed(path: str) -> List[BedRecord]:
    """Parse a BED3-BED12 file (optionally gzipped) into BedRecord list."""
    records: List[BedRecord] = []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                continue
            chrom = f[0]
            name = f[3] if len(f) > 3 else "."
            score = float(f[4]) if len(f) > 4 and f[4] not in (".", "") else 0.0
            strand = f[5] if len(f) > 5 and f[5] else "."
            blocks: List[Tuple[int, int]] = []
            if len(f) >= 12:
                n = int(f[9])
                sizes = [int(x) for x in f[10].rstrip(",").split(",") if x != ""]
                starts = [int(x) for x in f[11].rstrip(",").split(",") if x != ""]
                for i in range(min(n, len(sizes), len(starts))):
                    bs = start + starts[i]
                    blocks.append((bs, bs + sizes[i]))
            if not blocks:
                blocks = [(start, end)]
            records.append(BedRecord(chrom, start, end, name, score, strand, blocks))
    return records


def stream_bed_records(path: str) -> Iterator[BedRecord]:
    """Stream a BED file record by record (O(1) memory, file order)."""
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                continue
            chrom = f[0]
            name = f[3] if len(f) > 3 else "."
            score = float(f[4]) if len(f) > 4 and f[4] not in (".", "") else 0.0
            strand = f[5] if len(f) > 5 and f[5] else "."
            blocks: List[Tuple[int, int]] = []
            if len(f) >= 12:
                n = int(f[9])
                sizes = [int(x) for x in f[10].rstrip(",").split(",") if x != ""]
                starts = [int(x) for x in f[11].rstrip(",").split(",") if x != ""]
                for i in range(min(n, len(sizes), len(starts))):
                    bs = start + starts[i]
                    blocks.append((bs, bs + sizes[i]))
            if not blocks:
                blocks = [(start, end)]
            yield BedRecord(chrom, start, end, name, score, strand, blocks)


class ChromSweep:
    """Position-sweep join between big BEDs and a small set of anchors.

    Chromosome processing order follows the files themselves (all paths
    must be chromosome-grouped in the same order); within a chromosome,
    anchors are evaluated in start order. Only records overlapping the
    current anchor window are retained, so memory stays proportional to
    the anchor neighborhood, not the file.
    """

    def __init__(self, paths: Sequence[str],
                 anchors: Sequence[Tuple[str, int, int]]) -> None:
        self._paths = list(paths)
        self._streams = [stream_bed_records(p) for p in self._paths]
        self._pending: List[Optional[BedRecord]] = [
            next(s, None) for s in self._streams
        ]
        self._active: List[List[BedRecord]] = [[] for _ in self._paths]
        self._last: List[Optional[str]] = [None] * len(self._paths)
        self._left: List[set] = [set() for _ in self._paths]
        self._anchors = list(anchors)

    def _advance_path(self, i: int, chrom: str) -> None:
        """Position stream *i* on chromosome *chrom* (or exhaust it)."""
        p = self._pending[i]
        prev = self._last[i]
        exited: set = set()
        while p is not None and p.chrom != chrom:
            x = p.chrom
            if x != prev:
                if prev is not None:
                    exited.add(prev)
                prev = x
            p = next(self._streams[i], None)
            self._pending[i] = p
        if p is not None:
            if prev is not None and prev != chrom:
                exited.add(prev)
                if chrom in exited or chrom in self._left[i]:
                    raise ValueError(
                        f"{self._paths[i]}: chromosome {chrom} re-appears after "
                        f"later chromosomes; BED not chromosome-grouped "
                        f"(run `sort -k1,1` on the input)")
            self._last[i] = chrom
        else:
            if prev is not None:
                exited.add(prev)
                if chrom in exited:
                    raise ValueError(
                        f"{self._paths[i]}: records for chromosome {chrom} were "
                        f"already passed; BED chromosome order diverges between "
                        f"files (run `sort -k1,1` on every input)")
            self._last[i] = None
        self._left[i] |= exited

    def _exit_block(self, i: int, chrom: str) -> None:
        """Move stream *i* past the remainder of its current *chrom* block."""
        p = self._pending[i]
        while p is not None and p.chrom == chrom:
            p = next(self._streams[i], None)
            self._pending[i] = p
        self._left[i].add(chrom)
        if p is not None:
            nxt = p.chrom
            if nxt in self._left[i]:
                raise ValueError(
                    f"{self._paths[i]}: chromosome {nxt} re-appears after "
                    f"later chromosomes; BED not chromosome-grouped "
                    f"(run `sort -k1,1` on the input)")
            self._last[i] = nxt
        else:
            self._last[i] = None

    def _anchors_by_chrom(self) -> Dict[str, List[Tuple[int, int, int]]]:
        buckets: Dict[str, List[Tuple[int, int, int]]] = {}
        for k, (c, s, e) in enumerate(self._anchors):
            buckets.setdefault(c, []).append((s, e, k))
        for c in buckets:
            buckets[c].sort()
        return buckets

    def advance(self) -> Iterator[Tuple[int, Tuple[str, int, int], List[List[BedRecord]]]]:
        """Yield (original_anchor_index, anchor, per-path overlapping records)."""
        buckets = self._anchors_by_chrom()
        seen: set = set()
        n = len(self._paths)
        while True:
            head = self._pending[0]
            if head is None:
                break
            chrom = head.chrom
            for i in range(n):
                self._advance_path(i, chrom)
                self._active[i] = []
            for (s, e, k) in buckets.get(chrom, []):
                seen.add(k)
                per_path: List[List[BedRecord]] = []
                for i in range(n):
                    p = self._pending[i]
                    while p is not None and p.chrom == chrom and p.start < e:
                        if self._active[i] and p.start < self._active[i][-1].start:
                            raise ValueError(
                                f"{self._paths[i]}: BED not sorted by start within "
                                f"chromosome {chrom} at position {p.start}; "
                                f"run `sort -k1,1 -k2,2n` on the input")
                        self._active[i].append(p)
                        p = next(self._streams[i], None)
                        self._pending[i] = p
                    self._active[i] = [r for r in self._active[i] if r.end > s]
                    per_path.append(
                        [r for r in self._active[i] if r.start < e and r.end > s])
                yield k, (chrom, s, e), per_path
            self._exit_block(0, chrom)
        for k, (c, s, e) in enumerate(self._anchors):
            if k not in seen:
                yield k, (c, s, e), [[] for _ in range(n)]


class RegionIndex:
    """Per-chromosome interval index for overlap queries."""

    def __init__(self, records: Sequence[BedRecord]) -> None:
        self.by_chrom: Dict[str, Tuple[List[int], List[int], List[int]]] = {}
        tmp: Dict[str, List[Tuple[int, int, int]]] = {}
        for i, r in enumerate(records):
            tmp.setdefault(r.chrom, []).append((r.start, r.end, i))
        for chrom, items in tmp.items():
            items.sort()
            self.by_chrom[chrom] = (
                [x[0] for x in items],
                [x[1] for x in items],
                [x[2] for x in items],
            )

    def query(self, chrom: str, start: int, end: int) -> List[int]:
        """Return record indices on *chrom* with interval overlap [start, end)."""
        if chrom not in self.by_chrom:
            return []
        starts, ends, idxs = self.by_chrom[chrom]
        hi = bisect_left(starts, end)
        out = []
        for i in range(hi):
            if ends[i] > start:
                out.append(idxs[i])
        return out


def bh_fdr(pvals: Sequence[float]) -> List[float]:
    """Benjamini-Hochberg FDR correction; returns q-values in input order."""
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


def atomic_write(path: str, write_fn) -> None:
    """Write via *write_fn(file_handle)* to a temp file, then os.replace."""
    tmp = f"{path}.tmp"
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(tmp, "w", encoding="utf-8") as fh:
        write_fn(fh)
    os.replace(tmp, path)


def write_tsv(path: str, header: Sequence[str], rows: Sequence[Sequence]) -> None:
    """Atomically write a TSV table."""

    def _w(fh):
        fh.write("\t".join(str(x) for x in header) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")

    atomic_write(path, _w)


def safe_div(a: float, b: float) -> float:
    """Division that returns 0.0 when the denominator is zero."""
    return a / b if b else 0.0
# End of FiberlibUtil copies -------------------------------------------------


def iter_bed12_blocks(path: str) -> Iterator[BedRecord]:
    """Stream true BED12 records with fibertools sentinel blocks dropped.

    fibertools-rs (v0.13.1) writes the first and last blocks of each BED12
    record as sentinels (first size 0, last size 1); only interior blocks
    are real element calls. The edge blocks are removed by position in the
    list, never by size (reference: modules/fibertools/bin/distributed_plot.py).
    Rows with fewer than 12 columns (plain BED3-6) are passed through with
    their single span block unchanged.
    """
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            try:
                start, end = int(f[1]), int(f[2])
                n = int(f[9])
            except ValueError:
                continue
            sizes = [int(x) for x in f[10].rstrip(",").split(",") if x != ""]
            starts = [int(x) for x in f[11].rstrip(",").split(",") if x != ""]
            blocks = []
            for i in range(min(n, len(sizes), len(starts))):
                bs = start + starts[i]
                blocks.append((bs, bs + sizes[i]))
            if len(blocks) >= 2:
                blocks = blocks[1:-1]
            if not blocks:
                blocks = [(start, end)]
            yield BedRecord(f[0], start, end, f[3],
                            float(f[4]) if len(f) > 4 and f[4] not in (".", "") else 0.0,
                            f[5] if len(f) > 5 and f[5] else ".",
                            blocks)


def storey_q(pvals: Sequence[float], lam: float = 0.5) -> List[float]:
    """Storey q-values with pi0 estimated from p > lam (default 0.5).

    Used by the Ramani-lab single-molecule footprinting papers (Yang et al.
    Nature 2026 IDLI; Zhang et al. 2026 LASSI; Ostrowski et al. Cell 2025
    RASAM), which report Storey q-values rather than plain BH. pi0 is the
    (capped at 1) estimate (n - #{p > lam}) / (n * (1 - lam)).
    """
    n = len(pvals)
    if n == 0:
        return []
    arr = [float(p) for p in pvals]
    pi0 = (n - sum(1 for p in arr if p > lam)) / (n * (1.0 - lam))
    pi0 = min(1.0, max(1.0 / max(n, 1), pi0))
    order = sorted(range(n), key=lambda i: arr[i])
    q = [0.0] * n
    prev = 1.0
    for rank_from_end, i in enumerate(reversed(order)):
        rank = n - rank_from_end
        val = min(prev, arr[i] * pi0 * n / rank)
        q[i] = val
        prev = val
    return q
