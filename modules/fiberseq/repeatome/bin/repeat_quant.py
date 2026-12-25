#!/usr/bin/env python3
"""Genome-wide repeatome modification-channel quantification (two groups).

Quantifies modification-mark densities per aligned Mb over four unit sets of
Mmul_T2T, youth vs aged.  Every selected channel is emitted as its own tagged
result set (--mod list, default all three):

  m6A         Hia5 accessibility footprint  (MM code A+a)
  5mC         endogenous 5-methylcytosine  (MM codes C+m / G-m)
  5hmC        endogenous 5-hydroxymethylcytosine (MM codes C+h / G-h)
  5mC+5hmC    optional combined channel = C+m/C+h/G-m/G-h (telocen_norm mCpG)

Unit sets:

  telocen_regions  Mmul_T2T.telocen_regions.bed     154 regions  (4 classes)
  sat_arrays       Mmul_T2T.sat_arrays.bed          9700 arrays  (5 classes)
  te_families      repeat_universe.bed              7.5M disjoint segments,
                                                    aggregated to (class, family)
  random_windows   length-weighted 5 kb windows     N=200 (seed 20261213)

Measurement semantics are copied from
modules/fiberseq/telocen_norm/bin/telocen_norm.py so that the per-Mb numbers
are directly comparable and reproduce its published log2FC anchors:

  * read filter      primary alignments only (drop unmapped/secondary/
                     supplementary); NO MAPQ filter on the metrics
  * aligned_bp       sum of pysam get_blocks() clipped to the unit
                     (= integral of the per-base aligned depth)
  * marks            MM-tag entries parsed exactly like telocen_norm.mm_positions,
                     then split by modification code: A+a -> m6A, C+m/G-m -> 5mC,
                     C+h/G-h -> 5hmC (5mC+5hmC = both cytosine codes).  Query
                     positions are mapped to the reference through M/=/X cigar
                     blocks (== get_aligned_pairs(matches_only=True))
  * density          marks / aligned_bp * 1e6   (NA when aligned_bp == 0)

On top of the metrics the engine adds the measurement-admission audit of
accessibility_comparability/README.md section 4 (four criteria, evaluated per
unit on BOTH samples):

  1. aligned reads >= 10          3. coverage breadth >= 0.90
  2. MAPQ>=20 reads >= 10         4. clustering-eligible fibers > 0

The five thresholds above are CLI knobs (--min-reads, --min-mapq-reads,
--min-breadth, --min-fibers, --mapq-min); the listed values are their
defaults, so an unflagged run reproduces this audit exactly.

verdict: comparable | mappable_subset | not_measurable | not_audited
  not_audited     unit sits on a contig that was not scanned (--chroms smoke run)
  not_measurable  criterion 1, 3 or 4 failed (too few reads / too sparse / no fiber)
  mappable_subset only criterion 2 failed
  comparable      all four criteria pass

Fiber definition: a read is clustering-eligible for a unit when its aligned
bases inside the unit cover >= 0.8 * min(unit length, read aligned length)
(SPAN_FRAC of modules/fibercluster, generalised so that units much longer or
much shorter than a fiber are both handled; the raw fibercluster rule
overlap/unit_len >= 0.8 is recovered for units <= fiber length).

Statistics (see README):
  log2FC       = log2(mean_aged / mean_youth)   (second group over reference,
                positive = higher in aged)
  big units    paired Wilcoxon over comparable units only
  TE families  pooled rate-ratio test with exposure = aligned bp
               (conditional binomial == exact Poisson rate ratio)

Outputs (all written atomically: temp file + os.replace; {tag} is the
modification tag _m6A / _5mC / _5hmC / _5mC_5hmC, one result set per
selected --mod entry):
  <outdir>/random_windows.bed          window coordinates (kept on disk)
  <outdir>/random_windows{tag}.tsv     per-window two-sample metrics + verdict
  <outdir>/telocen_regions_quant{tag}.tsv
  <outdir>/sat_arrays_quant{tag}.tsv
  <outdir>/te_family_quant{tag}.tsv
  <outdir>/class_summary{tag}.tsv

Usage:
  env -u PYTHONPATH /home/luosg/miniforge3/bin/python repeat_quant.py \
      --regions  .../Mmul_T2T.telocen_regions.bed \
      --sat-arrays .../Mmul_T2T.sat_arrays.bed \
      --repeat-universe .../repeat_universe.bed \
      --fai .../GCF_049350105.2_T2T-MMU8v2.0_genomic.fa.fai \
      --bams '{"luanchao-21310": "...bam", "luanchao-11236": "...bam"}' \
      --groups '{"youth": ["luanchao-21310"], "aged": ["luanchao-11236"]}' \
      --outdir out/ --threads 8 --log run.log
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import multiprocessing as mp
import os
import random
import re
import sys
import tempfile
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam
from scipy.stats import binomtest, wilcoxon

# ---------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------

SPAN_FRAC = 0.8          # fibercluster min_span_frac, generalised (see docstring)
MIN_READS = 10           # admission criterion 1
MIN_MAPQ_READS = 10      # admission criterion 2
MIN_BREADTH = 0.90       # admission criterion 3
MIN_FIBERS = 1           # admission criterion 4 (">0")
MAPQ_MIN = 20            # MAPQ>=20 audit column
FLUSH_MARKS = 400_000    # mark positions buffered before one bincount sweep

MM_RE = re.compile(r"([ACGTN])([+-])([a-z]+)(\.?)")
_EMPTY_I64 = np.empty(0, dtype=np.int64)

SMALL_SETS = ("tel", "sat", "win")
MOD_NAMES = ("m6A", "5mC", "5hmC", "5mC+5hmC")
DEFAULT_MODS = ("m6A", "5mC", "5hmC")
MOD_TAGS = {"m6A": "m6A", "5mC": "5mC", "5hmC": "5hmC", "5mC+5hmC": "5mC_5hmC"}
MOD_SLUGS = {"m6A": "m6a", "5mC": "5mc", "5hmC": "5hmc", "5mC+5hmC": "5mc_5hmc"}
MOD_PARTS = {"m6A": ("m6A",), "5mC": ("5mC",), "5hmC": ("5hmC",),
             "5mC+5hmC": ("5mC", "5hmC")}
VERDICTS = ("comparable", "mappable_subset", "not_measurable", "not_audited")


class Logger:
    """Minimal telocen_norm-style logger (timestamp | LEVEL | name | msg)."""

    def __init__(self, name: str, stream=None, log_file: Optional[str] = None):
        self.name = name
        self.stream = stream if stream is not None else sys.stdout
        self.fh = None
        if log_file:
            d = os.path.dirname(os.path.abspath(log_file))
            if d:
                os.makedirs(d, exist_ok=True)
            self.fh = open(log_file, "a", encoding="utf-8")

    def _emit(self, level: str, msg: str) -> None:
        line = (f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {level} | "
                f"{self.name} | {msg}")
        print(line, file=self.stream, flush=True)
        if self.fh:
            self.fh.write(line + "\n")
            self.fh.flush()

    def info(self, msg: str) -> None:
        self._emit("INFO", msg)

    def warning(self, msg: str) -> None:
        self._emit("WARNING", msg)

    def error(self, msg: str) -> None:
        self._emit("ERROR", msg)

    def close(self) -> None:
        if self.fh:
            self.fh.close()
            self.fh = None


logger = Logger("repeat_quant")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_json_map(text: str, what: str) -> Dict[str, Any]:
    """Parse a JSON object argument (config-native dict form)."""
    try:
        val = json.loads(text)
    except ValueError as e:
        raise ValueError(f"--{what} expects a JSON object: {e}")
    if not isinstance(val, dict):
        raise ValueError(f"--{what} expects a JSON object, got {type(val).__name__}")
    return val


def parse_groups(text: str) -> Dict[str, List[str]]:
    """Parse --groups: JSON object label -> [samples]; exactly 2 groups."""
    groups = parse_json_map(text, "groups")
    if len(groups) != 2:
        raise ValueError(
            f"exactly 2 groups required (got {len(groups)}); "
            "the comparison is a paired two-group design (first = reference)")
    return groups


def resolve_group_bams(bams: Dict[str, str], groups: Dict[str, List[str]]) -> None:
    """Validate that every group sample has an existing BAM path."""
    for label, slist in groups.items():
        missing = [s for s in slist if s not in bams]
        if missing:
            raise ValueError(f"group {label!r} references samples without --bam: {missing}")
        for s in slist:
            if not os.path.isfile(bams[s]):
                raise SystemExit(f"BAM not found for sample {s}: {bams[s]}")
            idx = bams[s] + ".bai"
            if not os.path.isfile(idx) and not os.path.isfile(re.sub(r"\.bam$", ".bai", bams[s])):
                logger.warning(f"no .bai index next to {bams[s]} (fetch will fail)")


def parse_cli() -> argparse.Namespace:
    """Parse and validate the command line."""
    ap = argparse.ArgumentParser(
        description="Genome-wide repeatome modification-channel per-aligned-Mb "
                    "quantification for two groups (telocen regions, satellite "
                    "arrays, TE families, random windows; --mod default "
                    "m6A/5mC/5hmC, optional 5mC+5hmC) + admission audit + "
                    "class summary.")
    ap.add_argument("--regions", required=True,
                    help="BED: chrom start end region_class (telocen regions)")
    ap.add_argument("--sat-arrays", required=True,
                    help="BED: chrom start end class (satellite arrays)")
    ap.add_argument("--repeat-universe", required=True,
                    help="BED: chrom start end source class_id family_id "
                         "(mutually exclusive repeat segments)")
    ap.add_argument("--fai", required=True, help="genome .fai (contig order/lengths)")
    ap.add_argument("--bams", required=True,
                    help="JSON object: sample -> aligned fiberseq BAM path")
    ap.add_argument("--groups", required=True,
                    help="JSON object: label -> [samples]; exactly 2 groups, "
                         "first group is the reference (youth)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("-m", "--mod", action="append", choices=MOD_NAMES,
                    default=None,
                    help="modification channel to quantify, repeatable; "
                         "default all three: m6A, 5mC, 5hmC")
    ap.add_argument("--threads", type=int, default=8,
                    help="worker processes (I/O bound; 4-8 saturates one HDD)")
    ap.add_argument("--windows", type=int, default=200, help="random window count")
    ap.add_argument("--window-size", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--chroms", default=None,
                    help="comma list: restrict the BAM scan to these contigs "
                         "(smoke test; units elsewhere become not_audited; "
                         "windows are then sampled from these contigs only)")
    ap.add_argument("--bam-threads", type=int, default=2,
                    help="BGZF decompression threads per BAM handle")
    ap.add_argument("--mapq-min", type=int, default=MAPQ_MIN,
                    help="MAPQ floor of the audit column and of admission "
                         "criterion 2 (read counted only above this MAPQ)")
    ap.add_argument("--min-reads", type=int, default=MIN_READS,
                    help="admission criterion 1: aligned reads per unit, "
                         "required in both samples")
    ap.add_argument("--min-mapq-reads", type=int, default=MIN_MAPQ_READS,
                    help="admission criterion 2: reads >= --mapq-min per "
                         "unit, required in both samples")
    ap.add_argument("--min-breadth", type=float, default=MIN_BREADTH,
                    help="admission criterion 3: coverage breadth "
                         "(covered bp / unit length), required in both samples")
    ap.add_argument("--min-fibers", type=int, default=MIN_FIBERS,
                    help="admission criterion 4: clustering-eligible fibers "
                         "per unit, required in both samples")
    ap.add_argument("--log", default=None, help="log file path")
    ap.add_argument("--selftest", action="store_true",
                    help="run built-in equivalence tests and exit (no BAM needed)")
    return ap.parse_args()

# ---------------------------------------------------------------------------
# input loading
# ---------------------------------------------------------------------------

def load_fai(path: str) -> List[Tuple[str, int]]:
    """Load contig order and lengths from a .fai file."""
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            p = line.split("\t")
            out.append((p[0], int(p[1])))
    if not out:
        raise SystemExit(f"empty fai: {path}")
    return out


def load_bed_classes(path: str) -> List[Tuple[str, int, int, str]]:
    """Load a 4+ column BED as (chrom, start, end, class)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split()
            if len(p) < 4:
                raise SystemExit(f"{path}: expected >=4 columns, got: {line[:80]}")
            rows.append((p[0], int(p[1]), int(p[2]), p[3]))
    if not rows:
        raise SystemExit(f"empty BED: {path}")
    return rows


class UnitSet:
    """One unit set: global arrays plus per-contig sorted views.

    ``label`` is the class used for aggregation (region class, satellite
    class, ``random_window``), ``unit_id`` is the row identifier.
    Views may contain overlapping intervals (the telocen and satellite sets
    do); candidate lookup therefore uses the prefix maximum of the end
    coordinates instead of assuming a disjoint partition.
    """

    def __init__(self, name: str, rows: Sequence[Tuple[str, int, int, str]],
                 lengths: Dict[str, int],
                 unit_ids: Optional[Sequence[str]] = None):
        self.name = name
        self.n = len(rows)
        self.chrom = [r[0] for r in rows]
        self.starts = np.array([r[1] for r in rows], dtype=np.int64)
        self.ends = np.array([r[2] for r in rows], dtype=np.int64)
        self.label = [r[3] for r in rows]
        self.unit_id = (list(unit_ids) if unit_ids is not None
                        else [f"{r[0]}:{r[1]}-{r[2]}" for r in rows])
        if len(self.unit_id) != self.n:
            raise SystemExit(f"{name}: unit_ids length mismatch")
        bad = sorted({c for c in self.chrom if c not in lengths})
        if bad:
            raise SystemExit(f"{name}: contigs absent from the fai: {bad[:5]}")
        self.by_chrom: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
        for c in sorted(set(self.chrom)):
            sel = np.array([i for i, cc in enumerate(self.chrom) if cc == c],
                           dtype=np.int64)
            sel = sel[np.argsort(self.starts[sel], kind="stable")]
            st = self.starts[sel]
            en = self.ends[sel]
            if np.any(st < 0) or np.any(en <= st):
                raise SystemExit(f"{name}: bad interval on {c}")
            self.by_chrom[c] = (sel, st, en, np.maximum.accumulate(en))

    def view(self, chrom: str):
        """(global ids, starts, ends, prefix-max ends) for one contig or None."""
        return self.by_chrom.get(chrom)


class RepeatUniverse:
    """Mutually exclusive repeat segments -> (class_id, family_id) pools."""

    def __init__(self, path: str, fai: List[Tuple[str, int]]):
        self.path = path
        lengths = dict(fai)
        pair_ids: Dict[Tuple[str, str], int] = {}
        pairs: List[Tuple[str, str]] = []
        per_chrom: Dict[str, List[Tuple[int, int, int]]] = {}
        n_rows = 0
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    raise SystemExit(f"{path}: expected 6 columns, got: {line[:80]}")
                chrom, s, e, cls, fam = p[0], int(p[1]), int(p[2]), p[4], p[5]
                if chrom not in lengths:
                    raise SystemExit(f"{path}: contig {chrom} not in fai")
                key = (cls, fam)
                pid = pair_ids.get(key)
                if pid is None:
                    pid = len(pairs)
                    pair_ids[key] = pid
                    pairs.append(key)
                per_chrom.setdefault(chrom, []).append((s, e, pid))
                n_rows += 1
        self.n_rows = n_rows
        self.pairs = pairs
        self.n_pairs = len(pairs)
        self.pair_class = [c for c, _ in pairs]
        self.pair_family = [f for _, f in pairs]
        self.by_chrom: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        for c, rows in per_chrom.items():
            rows.sort(key=lambda t: t[0])
            st = np.fromiter((r[0] for r in rows), dtype=np.int64, count=len(rows))
            en = np.fromiter((r[1] for r in rows), dtype=np.int64, count=len(rows))
            pr = np.fromiter((r[2] for r in rows), dtype=np.int32, count=len(rows))
            if np.any(en <= st):
                raise SystemExit(f"{path}: non-positive interval on {c}")
            # the universe is a documented disjoint partition: the mark lookup
            # uses a single-containment binary search and needs it
            if len(rows) > 1 and bool(np.any(st[1:] < en[:-1])):
                bad = int(np.flatnonzero(st[1:] < en[:-1])[0])
                raise SystemExit(
                    f"{path}: overlapping segments on {c} at {st[bad + 1]} "
                    "(the engine requires the documented mutually exclusive "
                    "partition)")
            self.by_chrom[c] = (st, en, pr)

    def view(self, chrom: str):
        return self.by_chrom.get(chrom)


def make_windows(fai: List[Tuple[str, int]], n: int, size: int, seed: int,
                 chrom_filter: Optional[Sequence[str]]) -> List[Tuple[str, int, int]]:
    """Length-weighted random windows (seeded, mutually non-overlapping).

    Contig choice is weighted by fai length, the start is uniform on
    [0, L - size]; a draw overlapping an earlier one is retried, so the window
    set stays a set of disjoint units.
    """
    pool = [(c, L) for c, L in fai if L > size]
    if chrom_filter is not None:
        keep = set(chrom_filter)
        pool = [(c, L) for c, L in pool if c in keep]
    if not pool:
        raise SystemExit("no contig longer than the window size")
    total = sum(L for _, L in pool)
    rng = random.Random(seed)
    chosen: List[Tuple[str, int, int]] = []
    attempts = 0
    while len(chosen) < n:
        attempts += 1
        if attempts > n * 200 + 1000:
            raise SystemExit("could not draw non-overlapping windows; "
                             "reduce --windows or --window-size")
        x = rng.random() * total
        acc = 0.0
        chrom, L = pool[-1]
        for c, cl in pool:
            acc += cl
            if x < acc:
                chrom, L = c, cl
                break
        start = rng.randrange(0, L - size + 1)
        end = start + size
        if any(c2 == chrom and start < e2 and s2 < end for c2, s2, e2 in chosen):
            continue
        chosen.append((chrom, start, end))
    return chosen


# ---------------------------------------------------------------------------
# mark parsing (equivalent to telocen_norm.mm_positions, vectorised)
# ---------------------------------------------------------------------------

def mm_positions_fast(entry: str, seq_arr: np.ndarray) -> np.ndarray:
    """One MM tag entry -> read offsets of modified bases (numpy fast path).

    Mirrors telocen_norm.mm_positions exactly: the base lookup is
    case-insensitive, the first delta is an absolute index into the base
    occurrences and every following delta is a gap of +1+d; parsing stops at
    the first out-of-range index, malformed entries yield no positions.
    """
    m = MM_RE.match(entry)
    if not m:
        return _EMPTY_I64
    base = m.group(1)
    nums = entry[m.end():].lstrip(",?")
    try:
        deltas = [int(x) for x in nums.split(",") if x != ""]
    except ValueError:
        return _EMPTY_I64
    if not deltas:
        return _EMPTY_I64
    lo, hi = ord(base), ord(base.lower())
    idx = np.flatnonzero((seq_arr == lo) | (seq_arr == hi))
    d = np.asarray(deltas, dtype=np.int64)
    cur = np.empty(d.size, dtype=np.int64)
    cur[0] = d[0]
    if d.size > 1:
        cur[1:] = d[1:] + np.cumsum(d[:-1] + 1)
    ok = (cur >= 0) & (cur < idx.size)
    if not ok.all():
        cur = cur[:int(np.argmax(~ok))]
    return idx[cur]


def parse_mm_channels(mm_tag: str, seq_arr: np.ndarray) -> Dict[str, np.ndarray]:
    """Split an MM tag into per-channel query positions.

    The entry classifier is byte-identical to telocen_norm.work(), except the
    cytosine family is split by modification code: C+m/G-m -> 5mC,
    C+h/G-h -> 5hmC, A+a -> m6A (no strand check on A).  The combined
    cytosine channel (5mC+5hmC) is the concatenation of the two, which equals
    the legacy telocen_norm mCpG count entry for entry.
    """
    parts: Dict[str, List[np.ndarray]] = {"m6A": [], "5mC": [], "5hmC": []}
    for entry in mm_tag.split(";"):
        if len(entry) < 3:
            continue
        base, strand, mod = entry[0], entry[1], entry[2]
        if base in ("C", "G") and strand in ("+", "-") and mod in "mh":
            if not ((base == "C" and strand == "+") or
                    (base == "G" and strand == "-")):
                continue
            kind = "5mC" if mod == "m" else "5hmC"
        elif base == "A" and mod == "a":
            kind = "m6A"
        else:
            continue
        pos = mm_positions_fast(entry, seq_arr)
        if pos.size:
            parts[kind].append(pos)
    return {k: (np.concatenate(v) if v else _EMPTY_I64)
            for k, v in parts.items()}


def cigar_query_blocks(cigartuples: Sequence[Tuple[int, int]],
                       reference_start: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """M/=/X blocks as (query start, reference start, length).

    Equivalent to get_aligned_pairs(matches_only=True): I/S consume query
    only, D/N consume reference only, H/P consume neither.
    """
    q_starts: List[int] = []
    r_starts: List[int] = []
    lens: List[int] = []
    q = 0
    rr = reference_start
    for op, l in cigartuples:
        if op in (0, 7, 8):          # M, =, X
            q_starts.append(q)
            r_starts.append(rr)
            lens.append(l)
            q += l
            rr += l
        elif op in (1, 4):           # I, S
            q += l
        elif op in (2, 3):           # D, N
            rr += l
        elif op in (5, 6):           # H, P
            pass
        else:
            raise SystemExit(f"unsupported cigar op {op}")
    return (np.asarray(q_starts, dtype=np.int64),
            np.asarray(r_starts, dtype=np.int64),
            np.asarray(lens, dtype=np.int64))


def qpos_to_ref(qpos: np.ndarray, q_starts: np.ndarray, r_starts: np.ndarray,
                lens: np.ndarray) -> np.ndarray:
    """Map query positions to reference positions through M/=/X blocks."""
    if qpos.size == 0 or q_starts.size == 0:
        return _EMPTY_I64
    j = np.searchsorted(q_starts, qpos, side="right") - 1
    valid = j >= 0
    jj = np.where(valid, j, 0)
    q0 = q_starts[jj]
    ln = lens[jj]
    valid &= (qpos >= q0) & (qpos < q0 + ln)
    ref = r_starts[jj] + (qpos - q0)
    return ref[valid]


# ---------------------------------------------------------------------------
# per-contig accumulation
# ---------------------------------------------------------------------------

CTX: Dict[str, Any] = {}


def _init_worker(ctx: Dict[str, Any]) -> None:
    """Pool initializer: publish the (large, read-only) scan context.

    Combined with the explicit ``fork`` start method this shares the loaded
    unit sets with every worker copy-on-write instead of pickling them.
    """
    CTX.clear()
    CTX.update(ctx)


class SetAcc:
    """Global-size accumulators for one unit set."""

    __slots__ = ("aligned", "marks", "reads", "mapq", "fibers",
                 "covered", "seen")

    def __init__(self, n: int, mods: Sequence[str]):
        z = lambda: np.zeros(n, dtype=np.int64)
        self.aligned = z()
        self.marks = {m: z() for m in mods}
        self.reads = z()
        self.mapq = z()
        self.fibers = z()
        self.covered = z()
        self.seen = np.zeros(n, dtype=bool)


def _merge_intervals(items: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Sort + merge a list of (start, end) intervals (touching merged too)."""
    items.sort()
    out = [items[0]]
    for s, e in items[1:]:
        ps, pe = out[-1]
        if s <= pe:
            if e > pe:
                out[-1] = (ps, e)
        else:
            out.append((s, e))
    return out


class CoverAcc:
    """Bounded-memory per-unit coverage union (breadth numerator).

    Aligned runs are added as (unit, start, end) pieces; each unit keeps its
    own interval list which is re-merged as soon as it grows past a threshold,
    so the retained state tracks the size of the unit's coverage union rather
    than the number of pieces (a deeply split read contributes dozens of
    pieces, and there are millions of reads).
    """

    __slots__ = ("lists", "thr", "n")

    def __init__(self, n_units: int, threshold: int = 64):
        self.lists: List[List[Tuple[int, int]]] = [[] for _ in range(n_units)]
        self.thr: List[int] = [threshold] * n_units
        self.n = n_units

    def add(self, gid: int, lo: int, hi: int) -> None:
        lst = self.lists[gid]
        lst.append((lo, hi))
        if len(lst) > self.thr[gid]:
            merged = _merge_intervals(lst)
            self.lists[gid] = merged
            self.thr[gid] = max(64, 2 * len(merged))

    def finish(self) -> np.ndarray:
        """Covered bases per unit."""
        out = np.zeros(self.n, dtype=np.int64)
        for gid, lst in enumerate(self.lists):
            if not lst:
                continue
            out[gid] = sum(e - s for s, e in _merge_intervals(lst))
        return out


class MarkSink:
    """Buffered mark positions -> per-segment counts (one sweep per flush)."""

    __slots__ = ("buf", "total", "starts", "ends", "acc", "n_iv", "limit")

    def __init__(self, starts: np.ndarray, ends: np.ndarray, acc: np.ndarray,
                 n_iv: int, limit: int = FLUSH_MARKS):
        self.buf: List[np.ndarray] = []
        self.total = 0
        self.starts = starts
        self.ends = ends
        self.acc = acc
        self.n_iv = n_iv
        self.limit = limit

    def add(self, pos: np.ndarray) -> None:
        if pos.size == 0:
            return
        self.buf.append(pos)
        self.total += pos.size
        if self.total >= self.limit:
            self.flush()

    def flush(self) -> None:
        if not self.buf:
            return
        pos = np.concatenate(self.buf)
        self.buf.clear()
        self.total = 0
        if pos.size == 0:
            return
        i = np.searchsorted(self.starts, pos, side="right") - 1
        valid = i >= 0
        ii = np.where(valid, i, 0)
        valid &= self.ends[ii] > pos
        self.acc += np.bincount(i[valid], minlength=self.n_iv)


def candidates(view, rs: int, re_: int) -> np.ndarray:
    """Local indices of units whose interval overlaps [rs, re).

    Handles the nesting/overlap present in the telocen and satellite sets:
    units starting at/after rs come from a start-coordinate search, units
    starting before rs are bounded by the prefix maximum of the end
    coordinates (non-decreasing, so the first index with premax > rs bounds
    every earlier candidate).
    """
    _gid, starts, ends, premax = view
    jlo = int(np.searchsorted(starts, rs, side="left"))
    jhi = int(np.searchsorted(starts, re_, side="left"))
    k0 = int(np.searchsorted(premax, rs, side="right"))
    parts: List[np.ndarray] = []
    if jlo > k0:
        a = np.arange(k0, jlo, dtype=np.int64)
        a = a[ends[a] > rs]
        if a.size:
            parts.append(a)
    if jhi > jlo:
        parts.append(np.arange(jlo, jhi, dtype=np.int64))
    if not parts:
        return _EMPTY_I64
    return parts[0] if len(parts) == 1 else np.concatenate(parts)


def merge_blocks(blocks: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Merge gapless get_blocks() runs.

    Reads are aligned with =/X cigar ops, so get_blocks() returns one block
    per cigar op (hundreds per read).  Adjacent runs carry identical aligned
    bp, overlap and coverage information, so merging them keeps every metric
    exact while shrinking the per-read work by two orders of magnitude.
    """
    merged: List[List[int]] = []
    for s, e in blocks:
        if merged and s == merged[-1][1]:
            merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def run_task(task: Tuple[str, str]) -> Dict[str, Any]:
    """Scan one (sample, contig): every metric of every unit set on it."""
    sample, chrom = task
    t0 = time.time()
    ctx = CTX
    bam = ctx["bams"][sample]
    mods: Sequence[str] = ctx["mods"]
    needed_bases = sorted({p for m in mods for p in MOD_PARTS[m]})
    tel: UnitSet = ctx["tel"]
    sat: UnitSet = ctx["sat"]
    win: UnitSet = ctx["win"]
    rep: RepeatUniverse = ctx["rep"]
    n_pairs = rep.n_pairs

    accs = {name: SetAcc(us.n, mods)
            for name, us in (("tel", tel), ("sat", sat), ("win", win))}
    views = {"tel": tel.view(chrom), "sat": sat.view(chrom), "win": win.view(chrom)}
    covers = {"tel": CoverAcc(tel.n), "sat": CoverAcc(sat.n),
              "win": CoverAcc(win.n)}
    for name, view in views.items():
        if view is not None:
            accs[name].seen[view[0]] = True

    fam = {"aligned": np.zeros(n_pairs, dtype=np.float64)}
    for k in ("reads", "mapq", "nelem"):
        fam[k] = np.zeros(n_pairs, dtype=np.int64)
    for mod in mods:
        fam[f"marks_{mod}"] = np.zeros(n_pairs, dtype=np.float64)
        fam[f"nelem_marks_{mod}"] = np.zeros(n_pairs, dtype=np.int64)
    fam_seen = np.zeros(n_pairs, dtype=bool)

    rep_view = rep.view(chrom)
    if rep_view is not None:
        r_starts, r_ends, r_pairs = rep_view
        n_iv = int(r_starts.size)
        counts = np.bincount(r_pairs, minlength=n_pairs)
        fam["nelem"] += counts
        fam_seen |= counts > 0
        iv_marks = {mod: np.zeros(n_iv, dtype=np.int64) for mod in mods}
        sinks = {mod: MarkSink(r_starts, r_ends, iv_marks[mod], n_iv)
                 for mod in mods}
    else:
        r_starts = r_ends = r_pairs = None
        iv_marks = sinks = None

    af = pysam.AlignmentFile(bam, "rb", threads=ctx["bam_threads"])
    n_reads = 0
    mod_totals = {mod: 0 for mod in mods}
    try:
        for r in af.fetch(chrom):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            blocks = merge_blocks(r.get_blocks())
            if not blocks:
                continue
            n_reads += 1
            rs = blocks[0][0]
            re_ = blocks[-1][1]
            read_aln = sum(e - s for s, e in blocks)
            mapq_ok = r.mapping_quality >= MAPQ_MIN
            n_blocks = len(blocks)
            bs = np.fromiter((b[0] for b in blocks), dtype=np.int64,
                             count=n_blocks)
            be = np.fromiter((b[1] for b in blocks), dtype=np.int64,
                             count=n_blocks)

            # --- MM tags -> reference positions per selected channel ---
            mod_ref: Dict[str, np.ndarray] = {}
            if r.has_tag("MM"):
                seq = r.query_sequence
                if seq:
                    seq_arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
                    ch_q = parse_mm_channels(r.get_tag("MM"), seq_arr)
                    if any(ch_q[b].size for b in needed_bases):
                        q0, r0, ln = cigar_query_blocks(r.cigartuples,
                                                        r.reference_start)
                        base_ref = {b: (qpos_to_ref(ch_q[b], q0, r0, ln)
                                        if ch_q[b].size else _EMPTY_I64)
                                    for b in needed_bases}
                        for mod in mods:
                            parts = [base_ref[p] for p in MOD_PARTS[mod]
                                     if base_ref[p].size]
                            if not parts:
                                mod_ref[mod] = _EMPTY_I64
                            elif len(parts) == 1:
                                mod_ref[mod] = parts[0]
                            else:
                                mod_ref[mod] = np.concatenate(parts)
            marks_here = [(mod, mod_ref[mod]) for mod in mods
                          if mod_ref.get(mod, _EMPTY_I64).size]
            for mod, pos in marks_here:
                mod_totals[mod] += int(pos.size)

            # --- telocen regions / satellite arrays / random windows ---
            for name in SMALL_SETS:
                view = views[name]
                if view is None:
                    continue
                cand = candidates(view, rs, re_)
                if cand.size == 0:
                    continue
                _gid, u_starts, u_ends, _pre = view
                acc = accs[name]
                sink = covers[name]
                for u in cand:
                    s0 = int(u_starts[u])
                    e0 = int(u_ends[u])
                    lo = np.maximum(bs, s0)
                    hi = np.minimum(be, e0)
                    hit = hi > lo
                    if not hit.any():
                        continue
                    ov = int(np.sum(hi[hit] - lo[hit]))
                    gid = int(_gid[u])
                    acc.aligned[gid] += ov
                    acc.reads[gid] += 1
                    if mapq_ok:
                        acc.mapq[gid] += 1
                    if ov >= SPAN_FRAC * min(e0 - s0, read_aln):
                        acc.fibers[gid] += 1
                    for mod, pos in marks_here:
                        acc.marks[mod][gid] += int(np.count_nonzero(
                            (pos >= s0) & (pos < e0)))
                    for a, b in zip(lo[hit].tolist(), hi[hit].tolist()):
                        sink.add(gid, a, b)

            # --- repeat segments -> (class_id, family_id) pools ---
            if r_pairs is not None:
                i0 = r_starts.searchsorted(bs, side="left")
                i1 = r_starts.searchsorted(be, side="left")
                pid_parts: List[np.ndarray] = []
                ov_parts: List[np.ndarray] = []
                for k in range(n_blocks):
                    b0 = int(bs[k])
                    b1 = int(be[k])
                    j0 = int(i0[k])
                    parts: List[np.ndarray] = []
                    if j0 > 0 and int(r_ends[j0 - 1]) > b0:
                        parts.append(np.array([j0 - 1], dtype=np.int64))
                    j1 = int(i1[k])
                    if j1 > j0:
                        parts.append(np.arange(j0, j1, dtype=np.int64))
                    if not parts:
                        continue
                    idx = parts[0] if len(parts) == 1 else np.concatenate(parts)
                    ov = (np.minimum(r_ends[idx], b1)
                          - np.maximum(r_starts[idx], b0))
                    keep = ov > 0
                    if not keep.any():
                        continue
                    pid_parts.append(r_pairs[idx][keep])
                    ov_parts.append(ov[keep])
                if pid_parts:
                    pid = np.concatenate(pid_parts)
                    ovv = np.concatenate(ov_parts)
                    fam["aligned"] += np.bincount(pid, weights=ovv,
                                                  minlength=n_pairs)
                    # one read counts once per (class, family) it touches
                    hit = np.flatnonzero(np.bincount(pid, minlength=n_pairs))
                    fam["reads"][hit] += 1
                    if mapq_ok:
                        fam["mapq"][hit] += 1
                for mod, pos in marks_here:
                    sinks[mod].add(pos)
    finally:
        af.close()

    if sinks is not None:
        for mod in mods:
            sinks[mod].flush()
            fam[f"marks_{mod}"] += np.bincount(r_pairs, weights=iv_marks[mod],
                                               minlength=n_pairs)
            # bincount(..., weights=...) returns float64: cast the int counts
            fam[f"nelem_marks_{mod}"] += np.bincount(
                r_pairs, weights=(iv_marks[mod] > 0).astype(np.int64),
                minlength=n_pairs).astype(np.int64)

    for name in SMALL_SETS:
        accs[name].covered += covers[name].finish()

    elapsed = time.time() - t0
    mark_txt = ", ".join(f"{mod} {mod_totals[mod]}" for mod in mods)
    logger.info(f"  [{sample}] {chrom}: {n_reads} reads, {mark_txt} marks, "
                f"{elapsed:.1f}s")
    out: Dict[str, Any] = {"sample": sample, "chrom": chrom, "reads": n_reads,
                           "elapsed": elapsed, "fam_seen": fam_seen,
                           "mods": mods}
    out.update(accs)
    out.update({f"fam_{k}": v for k, v in fam.items()})
    return out


def merge_result(acc: Dict[str, Any], res: Dict[str, Any]) -> None:
    """Add one worker result into the parent accumulators (in place)."""
    mods = acc["mods"]
    for name in SMALL_SETS:
        t = acc[name]
        r = res[name]
        t.aligned += r.aligned
        for mod in mods:
            t.marks[mod] += r.marks[mod]
        t.reads += r.reads
        t.mapq += r.mapq
        t.fibers += r.fibers
        t.covered += r.covered
        t.seen |= r.seen
    acc["fam_seen"] |= res["fam_seen"]
    keys = ["aligned", "reads", "mapq", "nelem"]
    keys += [f"marks_{m}" for m in mods]
    keys += [f"nelem_marks_{m}" for m in mods]
    for k in keys:
        acc[f"fam_{k}"] += res[f"fam_{k}"]


# ---------------------------------------------------------------------------
# admission verdict
# ---------------------------------------------------------------------------

def verdict_for(audited: bool, reads_y: int, reads_a: int, mapq_y: int,
                mapq_a: int, br_y: float, br_a: float, fib_y: int,
                fib_a: int) -> Tuple[str, str]:
    """Four-state admission verdict + a per-criterion detail string.

    Criteria are evaluated on both samples; a criterion passes only when it
    holds in both. Severity order follows accessibility_comparability README
    section 4: no probe / too sparse / no fiber -> not_measurable, MAPQ-only
    failure -> mappable_subset, everything -> comparable.
    """
    if not audited:
        return "not_audited", "not scanned"
    c_reads = reads_y >= MIN_READS and reads_a >= MIN_READS
    c_mapq = mapq_y >= MIN_MAPQ_READS and mapq_a >= MIN_MAPQ_READS
    c_br = br_y >= MIN_BREADTH and br_a >= MIN_BREADTH
    c_fib = fib_y >= MIN_FIBERS and fib_a >= MIN_FIBERS
    detail = (f"reads>={MIN_READS}:{'pass' if c_reads else 'fail'};"
              f"mapq>={MAPQ_MIN}:{'pass' if c_mapq else 'fail'};"
              f"breadth>={MIN_BREADTH}:{'pass' if c_br else 'fail'};"
              f"fiber>{MIN_FIBERS - 1}:{'pass' if c_fib else 'fail'}")
    if not (c_reads and c_br and c_fib):
        return "not_measurable", detail
    if not c_mapq:
        return "mappable_subset", detail
    return "comparable", detail


def pooled_verdict(audited: bool, reads_y: int, reads_a: int, mapq_y: int,
                   mapq_a: int) -> Tuple[str, str]:
    """Admission at the pooled (family) level: reads + MAPQ only.

    Breadth and fiber admission are per-unit geometric criteria and are not
    defined for a set of disjoint segments, so families are judged on the two
    pooled read criteria (documented deviation).
    """
    if not audited:
        return "not_audited", "not scanned"
    c_reads = reads_y >= MIN_READS and reads_a >= MIN_READS
    c_mapq = mapq_y >= MIN_MAPQ_READS and mapq_a >= MIN_MAPQ_READS
    detail = (f"pooled_reads>={MIN_READS}:{'pass' if c_reads else 'fail'};"
              f"pooled_mapq>={MAPQ_MIN}:{'pass' if c_mapq else 'fail'};"
              "breadth:fiber:not applicable at family level")
    if not c_reads:
        return "not_measurable", detail
    if not c_mapq:
        return "mappable_subset", detail
    return "comparable", detail


# ---------------------------------------------------------------------------
# statistics
# ---------------------------------------------------------------------------

def dens(marks: int, aligned: int) -> Optional[float]:
    """marks per aligned Mb; None when the denominator is zero."""
    return marks / aligned * 1e6 if aligned > 0 else None


def fmt_d(v: Optional[float]) -> str:
    return "NA" if v is None else f"{v:.4f}"


def fmt_g(v: Optional[float]) -> str:
    return "NA" if v is None else f"{v:.6g}"


def log2fc(ref: Optional[float], other: Optional[float]) -> Optional[float]:
    """log2(other / reference) = log2(mean_aged / mean_youth); positive = higher in aged."""
    if ref is None or other is None or ref <= 0 or other <= 0:
        return None
    return math.log2(other / ref)


def paired_wilcoxon(y: Sequence[float], a: Sequence[float]) -> Optional[float]:
    """Paired Wilcoxon signed-rank; None when it is not defined (n < 2)."""
    if len(y) < 2:
        return None
    try:
        return float(wilcoxon(list(y), list(a)).pvalue)
    except ValueError:            # all differences are zero
        return 1.0


def rate_ratio_test(m_y: int, e_y: int, m_a: int, e_a: int) -> Optional[float]:
    """Exact Poisson rate-ratio test (conditional binomial on the exposure split).

    H0: equal mark rates; conditioning on the total mark count gives
    marks_y ~ Binomial(total, exposure_y / (exposure_y + exposure_a)).
    """
    total = int(m_y + m_a)
    if total <= 0 or (e_y + e_a) <= 0:
        return None
    p0 = float(e_y) / float(e_y + e_a)
    return float(binomtest(int(m_y), total, p=p0).pvalue)


def _summary_row(**kw: Any) -> List[Any]:
    """Assemble one class_summary row (column order fixed in write_class_summary)."""
    return [
        kw["unit_type"], kw["cls"], kw["metric"], kw["n_total"], kw["n_quant"],
        kw["n_comp"], kw["counts"]["comparable"], kw["counts"]["mappable_subset"],
        kw["counts"]["not_measurable"], kw["counts"]["not_audited"],
        fmt_g(kw["mean_y"]), fmt_g(kw["mean_a"]), fmt_g(kw["lfc"]),
        fmt_g(kw["mean_yc"]), fmt_g(kw["mean_ac"]), fmt_g(kw["lfc_c"]),
        fmt_g(kw["wilcoxon_p"]), kw["dir_q"], kw["dir_qn"], kw["dir_c"],
        kw["dir_cn"], fmt_g(kw["pooled_y"]), fmt_g(kw["pooled_a"]),
        fmt_g(kw["lfc_pooled"]) if kw.get("lfc_pooled") is not None else "NA",
        fmt_g(kw["pooled_p"]), kw["note"],
    ]


CLASS_SUMMARY_HEADER = [
    "unit_type", "class", "metric", "n_units_total", "n_units_quantifiable",
    "n_units_comparable", "v_comparable", "v_mappable_subset",
    "v_not_measurable", "v_not_audited", "mean_youth", "mean_aged", "log2fc",
    "mean_youth_comparable", "mean_aged_comparable", "log2fc_comparable",
    "wilcoxon_p_comparable", "dir_youth_gt_aged", "dir_n",
    "dir_comp_youth_gt_aged", "dir_comp_n", "pooled_youth_per_mb",
    "pooled_aged_per_mb", "pooled_log2fc", "pooled_rate_ratio_p", "note",
]


# ---------------------------------------------------------------------------
# table writers (atomic: temp file + os.replace)
# ---------------------------------------------------------------------------

def atomic_write(path: str, text: str) -> None:
    """Write a full text file atomically in the destination directory."""
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=d, prefix="." + os.path.basename(path) + ".",
                               suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        # mkstemp creates 0600; deliver world-readable tables like the rest
        # of the output tree
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def tsv_text(header: Sequence[Any], rows: Sequence[Sequence[Any]]) -> str:
    """Render a TSV document (unix newlines)."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


def sample_columns(samples: Sequence[str], slug: str) -> List[str]:
    """Per-sample metric columns for one channel, reference sample first."""
    cols: List[str] = []
    for s in samples:
        cols += [f"{s}.n_reads", f"{s}.n_reads_mapq20", f"{s}.n_fibers",
                 f"{s}.breadth", f"{s}.aligned_bp",
                 f"{s}.{slug}_marks", f"{s}.{slug}_per_mb"]
    return cols


# ---------------------------------------------------------------------------
# built-in self test
# ---------------------------------------------------------------------------

def _mm_positions_reference(entry: str, seq: str) -> List[int]:
    """Verbatim copy of telocen_norm.mm_positions (the equivalence target)."""
    m = re.match(r"([ACGTN])([+-])([a-z]+)(\.?)", entry)
    if not m:
        return []
    base = m.group(1)
    nums = entry[m.end():].lstrip(",?")
    try:
        deltas = [int(x) for x in nums.split(",") if x != ""]
    except ValueError:
        return []
    idx = [i for i, c in enumerate(seq) if c.upper() == base]
    out, cur = [], -1
    for d in deltas:
        cur = d if not out else cur + 1 + d
        if 0 <= cur < len(idx):
            out.append(idx[cur])
        else:
            break
    return out


def _mm_channels_reference(mm_tag: str, seq: str) -> Dict[str, List[int]]:
    """Reference per-channel MM split (telocen_norm parser + code split)."""
    out: Dict[str, List[int]] = {"m6A": [], "5mC": [], "5hmC": []}
    for entry in mm_tag.split(";"):
        if len(entry) < 3:
            continue
        base, strand, mod = entry[0], entry[1], entry[2]
        if base in ("C", "G") and strand in ("+", "-") and mod in "mh":
            if not ((base == "C" and strand == "+") or
                    (base == "G" and strand == "-")):
                continue
            kind = "5mC" if mod == "m" else "5hmC"
        elif base == "A" and mod == "a":
            kind = "m6A"
        else:
            continue
        out[kind].extend(_mm_positions_reference(entry, seq))
    return out


def run_selftest() -> None:
    """Equivalence tests that need no BAM: MM parsing, candidate lookup,
    query->reference mapping and the breadth union."""
    rng = random.Random(7)
    failures = 0

    # 1) MM fast path vs the telocen_norm reference implementation
    bases = "ACGTN"
    entries = []
    for _ in range(400):
        b = rng.choice(bases)
        strand = rng.choice("+-")
        mod = rng.choice(["a", "m", "h", "mh", "C"])
        n = rng.randint(0, 40)
        deltas = [rng.randint(0, 60) for _ in range(n)]
        entries.append(f"{b}{strand}{mod},{','.join(map(str, deltas))}")
    entries += ["A+a", "A+a,?", "C+m", "X+a,1,2", "A+a,-1,5", "A+a,1000000",
                "C+m,1,2,3?"]
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    seq_arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    for e in entries:
        got = mm_positions_fast(e, seq_arr).tolist()
        want = _mm_positions_reference(e, seq)
        if got != want:
            failures += 1
            logger.error(f"selftest MM mismatch: {e!r} got={got} want={want}")
    logger.info(f"selftest 1/4 MM parsing: {len(entries)} entries, "
                f"{failures} mismatches")

    # 1b) channel split (m6A / 5mC / 5hmC) and combined == legacy mCpG
    n_bad = 0
    for _ in range(300):
        entries_c = []
        for _ in range(rng.randint(1, 8)):
            b = rng.choice(["A", "C", "G", "T"])
            strand = rng.choice("+-")
            mod = rng.choice(["a", "m", "h", "x"])
            deltas = [rng.randint(0, 30) for _ in range(rng.randint(1, 4))]
            entries_c.append(f"{b}{strand}{mod},{','.join(map(str, deltas))}")
        tag = ";".join(entries_c)
        got = parse_mm_channels(tag, seq_arr)
        want = _mm_channels_reference(tag, seq)
        for k in ("m6A", "5mC", "5hmC"):
            if got[k].tolist() != want[k]:
                n_bad += 1
        legacy = sorted(_mm_channels_reference(tag, seq)["5mC"]
                        + _mm_channels_reference(tag, seq)["5hmC"])
        if sorted(got["5mC"].tolist() + got["5hmC"].tolist()) != legacy:
            n_bad += 1
    if n_bad:
        failures += n_bad
        logger.error(f"selftest 1b channel split: {n_bad} mismatches")
    logger.info(f"selftest 1b channel split: {n_bad} mismatches")

    # 2) candidate lookup vs brute force on nested/overlapping intervals
    n_bad = 0
    for trial in range(300):
        n = rng.randint(1, 40)
        ivs = []
        for _ in range(n):
            s = rng.randint(0, 500)
            ivs.append((s, s + rng.randint(1, 120)))
        ivs.sort()
        st = np.array([i[0] for i in ivs], dtype=np.int64)
        en = np.array([i[1] for i in ivs], dtype=np.int64)
        view = (np.arange(n), st, en, np.maximum.accumulate(en))
        for _ in range(20):
            rs = rng.randint(0, 500)
            re_ = rs + rng.randint(0, 60)
            got = sorted(int(x) for x in candidates(view, rs, re_))
            want = [i for i, (s, e) in enumerate(ivs) if s < re_ and e > rs]
            if got != want:
                n_bad += 1
    if n_bad:
        failures += n_bad
        logger.error(f"selftest 2/4 candidate lookup: {n_bad} mismatches")
    logger.info(f"selftest 2/4 candidate lookup: {n_bad} mismatches")

    # 3) query -> reference mapping vs pysam get_aligned_pairs(matches_only)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1_000_000}]})
    n_bad = 0
    for _ in range(200):
        a = pysam.AlignedSegment(header)
        ops = []
        qlen = 0
        for _ in range(rng.randint(1, 6)):
            op = rng.choice([0, 1, 2, 4, 7, 8])
            l = rng.randint(1, 40)
            ops.append((op, l))
            if op in (0, 1, 4, 7, 8):
                qlen += l
        if qlen == 0:
            continue
        a.query_sequence = "".join(rng.choice("ACGT") for _ in range(qlen))
        a.query_qualities = pysam.qualitystring_to_array("I" * qlen)
        a.cigartuples = ops
        a.reference_id = 0
        a.reference_start = rng.randint(0, 1000)
        a.mapping_quality = 60
        qpos = np.arange(qlen, dtype=np.int64)
        q0, r0, ln = cigar_query_blocks(a.cigartuples, a.reference_start)
        got = sorted(qpos_to_ref(qpos, q0, r0, ln).tolist())
        want = sorted(rp for qp, rp in a.get_aligned_pairs(matches_only=True))
        if got != want:
            n_bad += 1
    if n_bad:
        failures += n_bad
        logger.error(f"selftest 3/4 qpos->ref: {n_bad} mismatches")
    logger.info(f"selftest 3/4 qpos->ref: {n_bad} mismatches")

    # 4) bounded coverage union (CoverAcc) vs brute force
    n_bad = 0
    for _ in range(300):
        n_units = rng.randint(1, 5)
        pieces = []
        for _ in range(rng.randint(0, 200)):
            u = rng.randrange(n_units)
            s = rng.randint(0, 200)
            pieces.append((u, s, s + rng.randint(1, 40)))
        if not pieces:
            continue
        rng.shuffle(pieces)          # exercise the re-merge threshold path
        acc = CoverAcc(n_units, threshold=8)
        for u, s, e in pieces:
            acc.add(u, s, e)
        got = acc.finish()
        want = np.zeros(n_units, dtype=np.int64)
        for u in range(n_units):
            ivs = sorted((s, e) for uu, s, e in pieces if uu == u)
            cov = 0
            end = -1
            for s, e in ivs:
                if s > end:
                    cov += e - s
                    end = e
                elif e > end:
                    cov += e - end
                    end = e
            want[u] = cov
        if not np.array_equal(got, want):
            n_bad += 1
    if n_bad:
        failures += n_bad
        logger.error(f"selftest 4/4 breadth union: {n_bad} mismatches")
    logger.info(f"selftest 4/4 breadth union: {n_bad} mismatches")

    if failures:
        raise SystemExit(f"selftest FAILED ({failures} mismatches)")
    logger.info("selftest PASSED")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main() -> None:
    """Orchestrate: parse -> load -> parallel scan -> tables."""
    global logger, MAPQ_MIN, MIN_READS, MIN_MAPQ_READS, MIN_BREADTH, MIN_FIBERS
    args = parse_cli()
    MAPQ_MIN = args.mapq_min
    MIN_READS = args.min_reads
    MIN_MAPQ_READS = args.min_mapq_reads
    MIN_BREADTH = args.min_breadth
    MIN_FIBERS = args.min_fibers
    if args.log:
        logger = Logger("repeat_quant", log_file=args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if args.selftest:
        run_selftest()
        return
    mods = list(dict.fromkeys(args.mod)) if args.mod else list(DEFAULT_MODS)
    logger.info("mod channels: " + ", ".join(mods))

    bams = parse_json_map(args.bams, "bams")
    groups = parse_groups(args.groups)
    resolve_group_bams(bams, groups)
    labels = list(groups)
    samples = [s for lab in labels for s in groups[lab]]
    ref_label, other_label = labels[0], labels[1]

    fai = load_fai(args.fai)
    lengths = dict(fai)
    chrom_filter = [c for c in args.chroms.split(",") if c] if args.chroms else None

    logger.info("loading telocen regions ...")
    tel = UnitSet("telocen_regions", load_bed_classes(args.regions), lengths)
    logger.info(f"  {tel.n} regions, {len(set(tel.label))} classes")
    logger.info("loading satellite arrays ...")
    sat = UnitSet("sat_arrays", load_bed_classes(args.sat_arrays), lengths)
    logger.info(f"  {sat.n} arrays, {len(set(sat.label))} classes")
    windows = make_windows(fai, args.windows, args.window_size, args.seed,
                           chrom_filter)
    win = UnitSet("random_windows",
                  [(c, s, e, "random_window") for c, s, e in windows],
                  lengths,
                  unit_ids=[f"win_{i + 1:04d}" for i in range(len(windows))])
    logger.info(f"  {win.n} random windows of {args.window_size} bp "
                f"(seed {args.seed})")
    logger.info("loading repeat universe ...")
    rep = RepeatUniverse(args.repeat_universe, fai)
    logger.info(f"  {rep.n_rows} disjoint segments -> {rep.n_pairs} "
                "(class_id, family_id) pools")

    CTX.clear()
    CTX.update({"bams": bams, "tel": tel, "sat": sat, "win": win, "rep": rep,
                "bam_threads": args.bam_threads, "mods": mods})

    accs: Dict[str, Dict[str, Any]] = {}
    for s in samples:
        a: Dict[str, Any] = {"tel": SetAcc(tel.n, mods),
                             "sat": SetAcc(sat.n, mods),
                             "win": SetAcc(win.n, mods),
                             "mods": mods,
                             "fam_seen": np.zeros(rep.n_pairs, dtype=bool)}
        fam_keys = ["aligned", "reads", "mapq", "nelem"]
        fam_keys += [f"marks_{m}" for m in mods]
        fam_keys += [f"nelem_marks_{m}" for m in mods]
        for k in fam_keys:
            a[f"fam_{k}"] = np.zeros(
                rep.n_pairs,
                dtype=np.float64 if k == "aligned" or k.startswith("marks_")
                else np.int64)
        accs[s] = a

    tasks = [(s, c) for s in samples for c, _ in fai
             if chrom_filter is None or c in set(chrom_filter)]
    logger.info(f"{len(tasks)} scan tasks ({len(samples)} samples x "
                f"{len(tasks) // max(len(samples), 1)} contigs), "
                f"{args.threads} workers")

    t_start = time.time()
    done = 0
    # fork start method: workers inherit the loaded unit sets copy-on-write
    # (Python 3.14 defaults to forkserver, which would re-import the module)
    with mp.get_context("fork").Pool(processes=args.threads,
                                     initializer=_init_worker,
                                     initargs=(dict(CTX),)) as pool:
        for res in pool.imap_unordered(run_task, tasks, chunksize=1):
            merge_result(accs[res["sample"]], res)
            done += 1
            logger.info(f"task {done}/{len(tasks)} done "
                        f"({time.time() - t_start:.0f}s elapsed)")
    logger.info(f"scan finished in {time.time() - t_start:.0f}s")

    scanned = {c for _, c in tasks}
    os.makedirs(args.outdir, exist_ok=True)
    write_windows(args, win, accs, samples, ref_label, other_label, scanned,
                  mods)
    for mod in mods:
        tag = "_" + MOD_TAGS[mod]
        slug = MOD_SLUGS[mod]
        write_unit_table(
            os.path.join(args.outdir, f"telocen_regions_quant{tag}.tsv"),
            tel, "tel", accs, samples, scanned, mod, slug)
        write_unit_table(
            os.path.join(args.outdir, f"sat_arrays_quant{tag}.tsv"),
            sat, "sat", accs, samples, scanned, mod, slug)
        write_family_table(
            os.path.join(args.outdir, f"te_family_quant{tag}.tsv"),
            rep, accs, samples, ref_label, other_label, mod, slug)
        write_class_summary(
            os.path.join(args.outdir, f"class_summary{tag}.tsv"),
            tel, sat, win, rep, accs, samples,
            ref_label, other_label, scanned, mod, slug)
    logger.info(f"wrote tables to {args.outdir}")
    logger.close()


def build_verdicts(units: Sequence[Dict[str, Any]], accs: Dict[str, Any],
                   samples: Sequence[str], set_name: str,
                   pooled: bool = False) -> List[Tuple[str, str]]:
    """Admission verdict for every unit (both samples)."""
    out = []
    s_ref, s_alt = samples[0], samples[1]
    for u in units:
        i = u["idx"]
        vals = []
        for s in (s_ref, s_alt):
            a = accs[s][set_name]
            length = u["end"] - u["start"]
            br = (float(a.covered[i]) / length) if length > 0 else 0.0
            vals.append((int(a.reads[i]), int(a.mapq[i]), br, int(a.fibers[i])))
        if pooled:
            out.append(pooled_verdict(u["audited"], vals[0][0], vals[1][0],
                                      vals[0][1], vals[1][1]))
        else:
            out.append(verdict_for(u["audited"], vals[0][0], vals[1][0],
                                   vals[0][1], vals[1][1], vals[0][2],
                                   vals[1][2], vals[0][3], vals[1][3]))
    return out


def unit_dicts(us: UnitSet, scanned: set) -> List[Dict[str, Any]]:
    """Unit records in file order with ids, coordinates and audit flag.

    ``audited`` is False for units on contigs that this run did not scan
    (restricted --chroms smoke runs), which maps them to not_audited.
    """
    out = []
    for i in range(us.n):
        c, s, e = us.chrom[i], int(us.starts[i]), int(us.ends[i])
        out.append({"idx": i, "unit_id": us.unit_id[i], "class": us.label[i],
                    "chrom": c, "start": s, "end": e,
                    "audited": c in scanned})
    return out


def write_unit_table(path: str, us: UnitSet, set_name: str,
                     accs: Dict[str, Any], samples: Sequence[str],
                     scanned: set, mod: str, slug: str) -> None:
    """Wide per-unit table for one modification channel."""
    units = unit_dicts(us, scanned)
    verdicts = build_verdicts(units, accs, samples, set_name)
    header = ["unit_id", "class", "chrom", "start", "end", "length"] + \
        sample_columns(samples, slug) + ["verdict", "admission_detail"]
    rows = []
    for u, (vd, detail) in zip(units, verdicts):
        row: List[Any] = [u["unit_id"], u["class"], u["chrom"], u["start"],
                          u["end"], u["end"] - u["start"]]
        for s in samples:
            a = accs[s][set_name]
            i = u["idx"]
            aln = int(a.aligned[i])
            length = u["end"] - u["start"]
            br = float(a.covered[i]) / length if length > 0 else 0.0
            marks = int(a.marks[mod][i])
            row += [int(a.reads[i]), int(a.mapq[i]), int(a.fibers[i]),
                    f"{br:.4f}", aln, marks,
                    fmt_d(dens(marks, aln))]
        row += [vd, detail]
        rows.append(row)
    atomic_write(path, tsv_text(header, rows))
    logger.info(f"wrote {os.path.basename(path)} ({len(rows)} units)")


def write_windows(args: argparse.Namespace, win: UnitSet, accs: Dict[str, Any],
                  samples: Sequence[str], ref_label: str, other_label: str,
                  scanned: set, mods: Sequence[str]) -> None:
    """random_windows.bed (coordinates) + one metrics tsv per mod."""
    bed = "".join(f"{win.chrom[i]}\t{int(win.starts[i])}\t{int(win.ends[i])}\t"
                  f"{win.unit_id[i]}\n" for i in range(win.n))
    atomic_write(os.path.join(args.outdir, "random_windows.bed"), bed)
    for mod in mods:
        write_unit_table(
            os.path.join(args.outdir,
                         f"random_windows_{MOD_TAGS[mod]}.tsv"),
            win, "win", accs, samples, scanned, mod, MOD_SLUGS[mod])
    logger.info(f"wrote random_windows.bed ({win.n} coordinates) "
                f"[{ref_label} vs {other_label}]")


def write_family_table(path: str, rep: RepeatUniverse, accs: Dict[str, Any],
                       samples: Sequence[str], ref_label: str,
                       other_label: str, mod: str, slug: str) -> None:
    """te_family_quant{tag}.tsv: pooled per-(class_id, family_id) values."""
    header = ["class_id", "family_id", "n_elements",
              f"n_elements_{slug}_{samples[0]}",
              f"n_elements_{slug}_{samples[1]}"]
    for s in samples:
        header += [f"{s}.aligned_bp", f"{s}.{slug}_marks",
                   f"{s}.n_reads", f"{s}.n_reads_mapq20",
                   f"{s}.{slug}_per_mb"]
    header += [f"log2fc_{slug}", f"rate_ratio_{slug}",
               f"rate_ratio_p_{slug}", "verdict", "admission_detail"]

    a0, a1 = accs[samples[0]], accs[samples[1]]
    rows = []
    for p in range(rep.n_pairs):
        cls, fam = rep.pairs[p]
        nelem = int(a0["fam_nelem"][p])
        row: List[Any] = [
            cls, fam, nelem,
            int(a0[f"fam_nelem_marks_{mod}"][p]),
            int(a1[f"fam_nelem_marks_{mod}"][p])]
        aln = []
        marks = []
        for a in (a0, a1):
            al = int(a["fam_aligned"][p])
            mk = int(round(a[f"fam_marks_{mod}"][p]))
            aln.append(al)
            marks.append(mk)
            row += [al, mk, int(a["fam_reads"][p]), int(a["fam_mapq"][p]),
                    fmt_d(dens(mk, al))]
        audited = bool(a0["fam_seen"][p] and a1["fam_seen"][p])
        vd, detail = pooled_verdict(audited, int(a0["fam_reads"][p]),
                                    int(a1["fam_reads"][p]),
                                    int(a0["fam_mapq"][p]), int(a1["fam_mapq"][p]))
        dm = [dens(marks[0], aln[0]), dens(marks[1], aln[1])]
        rr = (dm[1] / dm[0]) if dm[0] and dm[1] else None
        row += [fmt_g(log2fc(dm[0], dm[1])), fmt_g(rr),
                fmt_g(rate_ratio_test(marks[0], aln[0], marks[1], aln[1])),
                vd, detail]
        rows.append(row)
    atomic_write(path, tsv_text(header, rows))
    logger.info(f"wrote {os.path.basename(path)} ({len(rows)} families)")


def write_class_summary(path: str, tel: UnitSet, sat: UnitSet, win: UnitSet,
                        rep: RepeatUniverse, accs: Dict[str, Any],
                        samples: Sequence[str], ref_label: str,
                        other_label: str, scanned: set, mod: str,
                        slug: str) -> None:
    """class_summary{tag}.tsv: per class x metric group means, log2FC, tests."""
    rows: List[List[Any]] = []
    s_ref, s_alt = samples[0], samples[1]
    metric = f"{slug}_per_mb"

    def big_rows(unit_type: str, us: UnitSet, set_name: str) -> None:
        units = unit_dicts(us, scanned)
        verdicts = [v for v, _ in build_verdicts(units, accs, samples, set_name)]
        classes = []
        for c in us.label:
            if c not in classes:
                classes.append(c)
        d_ref = [dens(int(accs[s_ref][set_name].marks[mod][i]),
                      int(accs[s_ref][set_name].aligned[i]))
                 for i in range(us.n)]
        d_alt = [dens(int(accs[s_alt][set_name].marks[mod][i]),
                      int(accs[s_alt][set_name].aligned[i]))
                 for i in range(us.n)]
        for cls in classes:
            idx = [i for i in range(us.n) if us.label[i] == cls]
            quant = [i for i in idx
                     if d_ref[i] is not None and d_alt[i] is not None]
            comp = [i for i in idx if verdicts[i] == "comparable"
                    and d_ref[i] is not None and d_alt[i] is not None]
            my = float(np.mean([d_ref[i] for i in quant])) if quant else None
            ma = float(np.mean([d_alt[i] for i in quant])) if quant else None
            myc = float(np.mean([d_ref[i] for i in comp])) if comp else None
            mac = float(np.mean([d_alt[i] for i in comp])) if comp else None
            p_ref = [int(accs[s_ref][set_name].marks[mod][i]) for i in quant]
            p_alt = [int(accs[s_alt][set_name].marks[mod][i]) for i in quant]
            e_ref = [int(accs[s_ref][set_name].aligned[i]) for i in quant]
            e_alt = [int(accs[s_alt][set_name].aligned[i]) for i in quant]
            pooled_y = (sum(p_ref) / sum(e_ref) * 1e6) if sum(e_ref) else None
            pooled_a = (sum(p_alt) / sum(e_alt) * 1e6) if sum(e_alt) else None
            counts = {v: sum(1 for i in idx if verdicts[i] == v)
                      for v in VERDICTS}
            rows.append(_summary_row(
                unit_type=unit_type, cls=cls, metric=metric,
                n_total=len(idx), n_quant=len(quant), n_comp=len(comp),
                counts=counts, mean_y=my, mean_a=ma, lfc=log2fc(my, ma),
                mean_yc=myc, mean_ac=mac, lfc_c=log2fc(myc, mac),
                wilcoxon_p=paired_wilcoxon([d_ref[i] for i in comp],
                                           [d_alt[i] for i in comp]),
                dir_q=sum(1 for i in quant if d_ref[i] > d_alt[i]),
                dir_qn=len(quant),
                dir_c=sum(1 for i in comp if d_ref[i] > d_alt[i]),
                dir_cn=len(comp), pooled_y=pooled_y, pooled_a=pooled_a,
                lfc_pooled=log2fc(pooled_y, pooled_a), pooled_p=None,
                note="unit_mean; wilcoxon over comparable units"))

    def family_rows() -> None:
        a0, a1 = accs[s_ref], accs[s_alt]
        te_classes: List[str] = []
        for c in rep.pair_class:
            if c not in te_classes:
                te_classes.append(c)
        d_ref = [dens(int(round(a0[f"fam_marks_{mod}"][p])),
                      int(a0["fam_aligned"][p])) for p in range(rep.n_pairs)]
        d_alt = [dens(int(round(a1[f"fam_marks_{mod}"][p])),
                      int(a1["fam_aligned"][p])) for p in range(rep.n_pairs)]
        verdicts = []
        for p in range(rep.n_pairs):
            audited = bool(a0["fam_seen"][p] and a1["fam_seen"][p])
            verdicts.append(pooled_verdict(
                audited, int(a0["fam_reads"][p]), int(a1["fam_reads"][p]),
                int(a0["fam_mapq"][p]), int(a1["fam_mapq"][p]))[0])
        for cls in te_classes:
            idx = [p for p in range(rep.n_pairs) if rep.pair_class[p] == cls]
            quant = [p for p in idx
                     if d_ref[p] is not None and d_alt[p] is not None]
            comp = [p for p in idx if verdicts[p] == "comparable"
                    and d_ref[p] is not None and d_alt[p] is not None]
            e_ref = sum(int(a0["fam_aligned"][p]) for p in quant)
            e_alt = sum(int(a1["fam_aligned"][p]) for p in quant)
            m_ref = sum(int(round(a0[f"fam_marks_{mod}"][p])) for p in quant)
            m_alt = sum(int(round(a1[f"fam_marks_{mod}"][p])) for p in quant)
            pooled_y = m_ref / e_ref * 1e6 if e_ref else None
            pooled_a = m_alt / e_alt * 1e6 if e_alt else None
            my = float(np.mean([d_ref[p] for p in quant])) if quant else None
            ma = float(np.mean([d_alt[p] for p in quant])) if quant else None
            myc = float(np.mean([d_ref[p] for p in comp])) if comp else None
            mac = float(np.mean([d_alt[p] for p in comp])) if comp else None
            counts = {v: sum(1 for i in idx if verdicts[i] == v)
                      for v in VERDICTS}
            rows.append(_summary_row(
                unit_type="te_class", cls=cls, metric=metric,
                n_total=len(idx), n_quant=len(quant), n_comp=len(comp),
                counts=counts, mean_y=pooled_y, mean_a=pooled_a,
                lfc=log2fc(pooled_y, pooled_a), mean_yc=myc, mean_ac=mac,
                lfc_c=log2fc(myc, mac), wilcoxon_p=None,
                dir_q=sum(1 for p in quant if d_ref[p] > d_alt[p]),
                dir_qn=len(quant),
                dir_c=sum(1 for p in comp if d_ref[p] > d_alt[p]),
                dir_cn=len(comp), pooled_y=pooled_y, pooled_a=pooled_a,
                lfc_pooled=log2fc(pooled_y, pooled_a),
                pooled_p=rate_ratio_test(m_ref, e_ref, m_alt, e_alt),
                note="pooled_rate_ratio over families "
                     "(exposure = aligned bp); mean_* = pooled"))

    big_rows("telocen_region", tel, "tel")
    big_rows("sat_array", sat, "sat")
    big_rows("random_window", win, "win")
    family_rows()
    atomic_write(path, tsv_text(CLASS_SUMMARY_HEADER, rows))
    logger.info(f"wrote {os.path.basename(path)} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
