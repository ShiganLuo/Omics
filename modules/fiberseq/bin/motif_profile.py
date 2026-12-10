#!/usr/bin/env python3
"""Aggregate m6A / accessibility / nucleosome profiles around motif sites.

For every motif occurrence (BED), computes per-position signals across the
window (default +/-250 bp): fiber coverage, m6A fraction, MSP accessibility
fraction, nucleosome occupancy, and a per-site footprint score
(flank maxima minus motif-center signal, GC-robust by flank normalization).

Implementation note (vectorized):
    The legacy implementation re-scanned all fiber records overlapping each
    site window separately for every site (~130 ms/site => weeks on full
    motif catalogs). This version streams each element BED exactly once per
    chromosome into per-base coverage arrays, then each site window is a
    numpy slice:

    * m6a / accessibility / nucleosome arrays: plain +1/-1 difference
      arrays. Exact, because `ft extract` BED12 stores one row per fiber
      whose blocks are disjoint, so per-base distinct-fiber coverage equals
      the summed block coverage (the per-window fiber merge of the legacy
      block_signal(uniq_fibers=True) is a no-op for disjoint blocks).
    * fiber coverage (nuc+msp union): per-fiber interval merge across BOTH
      files per chromosome (a fiber carrying both a nucleosome and an MSP
      over the same base must count once), matching the legacy
      coverage_signal() semantics exactly.

    Site order, min_fibers filtering, arithmetic, and rounding are
    unchanged, so outputs are identical to the legacy implementation for
    the same (chromosome-grouped) inputs.

Usage:
    python motif_profile.py --motif-sites ctcf_sites.bed \
        --m6a sample.m6a.bed.gz --msp sample.msp.bed.gz --nuc sample.nuc.bed.gz \
        -o results/sample/motif --sample sample -f 250 [--motif-filter CTCF@,MYC@]
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
import time
from array import array
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import (  # noqa: E402
    PlotFormat,
    VALID_FORMATS,
    setup_logger,
    stream_bed_records,
    write_tsv,
)
from _fiberprofile_core import ChromBlockStream, IdMapper  # noqa: E402


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("MotifProfile", log_file=str(log_file))
    else:
        lg = setup_logger("MotifProfile")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()

SITE_INCR = 100_000


def footprint_score(m6a_frac: np.ndarray, flank: int, motif_half: int) -> float:
    """Flank-max minus center-sum score over the motif window (paper [1] style).

    score = max(left flank) + max(right flank) - sum(center motif window)
    using the per-position m6A fraction signal.
    """
    n = len(m6a_frac)
    center = n // 2
    left = m6a_frac[: center - motif_half]
    right = m6a_frac[center + motif_half:]
    center_sig = m6a_frac[center - motif_half: center + motif_half]
    if len(left) == 0 or len(right) == 0:
        return 0.0
    return float(np.max(left) + np.max(right) - np.sum(center_sig))


def _load_sites_grouped(path: str, motif_filter: Optional[set]) -> Dict[str, List[Tuple[int, int, str]]]:
    """Stream the sites BED into {chrom: [(start, end, name), ...]} in file order."""
    by_chrom: Dict[str, List[Tuple[int, int, str]]] = {}
    n_all = 0
    for r in stream_bed_records(path):
        n_all += 1
        if motif_filter and r.name.split("@", 1)[0] not in motif_filter:
            continue
        by_chrom.setdefault(r.chrom, []).append((r.start, r.end, r.name))
    if motif_filter:
        kept = sum(len(v) for v in by_chrom.values())
        logger.info(f"motif-filter kept {kept}/{n_all} sites")
    return by_chrom


def _prepare_element_streams(paths: Dict[str, str]
                             ) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, set],
                                        Dict[str, IdMapper], Dict[str, str]]:
    """Create the per-file chromosome block streams and the shared fiber mapper.

    Parameters
    ----------
    paths : dict
        Element BED path per file key (``m6a`` / ``msp`` / ``nuc``).

    Returns
    -------
    tuple
        ``(rec_iters, pending, passed, mappers, mapper_of)`` stream state.
    """
    rec_iters = {p: iter(ChromBlockStream(path)) for p, path in paths.items()}
    pending = {p: next(rec_iters[p], None) for p in paths}
    passed: Dict[str, set] = {p: set() for p in paths}
    mappers = {"all": IdMapper()}
    mapper_of = {"m6a": "all", "msp": "all", "nuc": "all"}
    return rec_iters, pending, passed, mappers, mapper_of


def _open_scores_tsv(args: argparse.Namespace) -> Tuple[Any, Path, Path]:
    """Create the output directory and open the per-site scores TSV.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments (``outdir``, ``sample``).

    Returns
    -------
    tuple
        ``(scores_fh, scores_path, scores_tmp)``: the open handle, the final
        TSV path, and the temporary path the rows are written to.
    """
    args.outdir.mkdir(parents=True, exist_ok=True)
    scores_path = args.outdir / f"{args.sample}.motif_footprint_scores.tsv"
    scores_tmp = Path(f"{scores_path}.tmp")
    scores_tmp.unlink(missing_ok=True)
    scores_fh = scores_tmp.open("w", encoding="utf-8")
    scores_fh.write("\t".join(
        ["chrom", "start", "end", "motif", "footprint_score", "mean_m6a_frac"]) + "\n")
    return scores_fh, scores_path, scores_tmp


def _pull_file_chrom_blocks(
    p: str, chrom: str, size: int,
    paths: Dict[str, str], rec_iters: Dict[str, Any],
    pending: Dict[str, Any], passed: Dict[str, set],
    mappers: Dict[str, IdMapper], mapper_of: Dict[str, str],
    file_parts: Dict[str, List[Tuple[np.ndarray, np.ndarray, np.ndarray]]],
) -> int:
    """Pull one file's *chrom* blocks from its stream, clipping them to *size*.

    Batches of chromosomes skipped on the way to *chrom* are still
    registered with the shared IdMapper so parser fiber ids stay
    contiguous; only their blocks are discarded.

    Parameters
    ----------
    p, chrom, size : str, str, int
        Element file key, chromosome and window size the blocks are clipped to.
    paths, rec_iters, pending, passed, mappers, mapper_of
        Stream state from ``_prepare_element_streams`` (mutated in place).
    file_parts : dict
        Per-file block lists; the pulled block is appended in place.

    Returns
    -------
    int
        Number of fiber records kept for this file.
    """
    n_rec = 0
    item = pending[p]
    while item is not None and item[0] != chrom:
        passed[p].add(item[0])
        mappers[mapper_of[p]].extend(p, item[4])
        item = next(rec_iters[p], None)
    pending[p] = item
    if chrom in passed[p]:
        raise ValueError(
            f"{paths[p]}: chromosome {chrom} records were already passed; "
            f"site BED and element BED chromosome orders diverge "
            f"(run `sort -k1,1` on every input)")
    if item is None:
        return n_rec
    _chrom, b_fid, b_start, b_end, new_pairs = item
    mp_key = mapper_of[p]
    mappers[mp_key].extend(p, new_pairs)
    fid_arr = mappers[mp_key].arr(p)[b_fid]
    clip = np.minimum(b_end, size)
    keep = (b_start < clip) & (b_end > b_start)
    n_rec += int(keep.sum())
    file_parts[p].append((fid_arr[keep], b_start[keep], clip[keep]))
    pending[p] = next(rec_iters[p], None)
    return n_rec


def _collect_chrom_blocks(chrom: str, size: int, paths: Dict[str, str],
                          rec_iters: Dict[str, Any], pending: Dict[str, Any],
                          passed: Dict[str, set], mappers: Dict[str, IdMapper],
                          mapper_of: Dict[str, str],
                          ) -> Tuple[Dict[str, List[Tuple[np.ndarray, np.ndarray, np.ndarray]]], int]:
    """Pull the element blocks of one chromosome from every stream.

    Blocks are clipped to *size*; stream state (``pending`` / ``passed`` /
    ``mappers``) is advanced in place.

    Parameters
    ----------
    chrom : str
        Chromosome to collect.
    size : int
        Window size the blocks are clipped to.
    paths, rec_iters, pending, passed, mappers, mapper_of
        Stream state from ``_prepare_element_streams`` (mutated in place).

    Returns
    -------
    tuple
        ``(file_parts, n_rec)``: kept blocks per file and the number of
        fiber records kept.
    """
    file_parts = {"m6a": [], "msp": [], "nuc": []}

    n_rec = 0
    for p in ("m6a", "msp", "nuc"):
        n_rec += _pull_file_chrom_blocks(
            p, chrom, size, paths, rec_iters, pending, passed, mappers,
            mapper_of, file_parts)

    return file_parts, n_rec


# per-fiber union merge for EVERY file (legacy block_signal
# uniq_fibers=True), then +1/-1 difference arrays -- identical to the
# legacy coverage_signal()/block_signal() semantics.
def _compute_merged_diff(parts: List[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                         size: int) -> np.ndarray:
    """Union-merge the per-fiber blocks into a +1/-1 difference array.

    Parameters
    ----------
    parts : list of (fiber ids, starts, ends) block arrays.
    size : int
        Window size; the returned array has ``size + 1`` entries.

    Returns
    -------
    np.ndarray
        Difference array ready for ``np.cumsum``.
    """
    n_blocks = sum(f.size for f, _s, _e in parts)
    d = np.zeros(size + 1, dtype=np.int64)
    if not n_blocks:
        return d
    fid_a = np.concatenate([f for f, _s, _e in parts])
    st_a = np.concatenate([s for _f, s, _e in parts])
    en_a = np.concatenate([e for _f, _s, e in parts])
    order = np.lexsort((st_a, fid_a))
    fid_s = fid_a[order]
    st_s = st_a[order]
    en_s = en_a[order]
    first = np.empty(n_blocks, dtype=bool)
    first[0] = True
    np.not_equal(fid_s[1:], fid_s[:-1], out=first[1:])
    base = fid_s * (int(en_s.max()) + 1)
    seg_max = np.maximum.accumulate(en_s + base) - base
    prev_max = np.empty(n_blocks, dtype=np.int64)
    prev_max[0] = np.iinfo(np.int64).min
    prev_max[1:] = seg_max[:-1]
    starts = first | (st_s > prev_max)
    seg_idx = np.flatnonzero(starts)
    seg_starts = st_s[seg_idx]
    seg_ends = np.empty(seg_idx.shape[0], dtype=np.int64)
    seg_ends[:-1] = seg_max[seg_idx[1:] - 1]
    seg_ends[-1] = seg_max[-1]
    d = (np.bincount(seg_starts, minlength=size + 1)
         - np.bincount(seg_ends, minlength=size + 1)).astype(np.int64)
    return d


def _accumulate_site_scores(
    idx_sites: List[Tuple[int, int, str]],
    chrom: str,
    cov_m6a: np.ndarray,
    cov_msp: np.ndarray,
    cov_nuc: np.ndarray,
    cov_un: np.ndarray,
    size: int,
    flank: int,
    width: int,
    args: argparse.Namespace,
    scores_fh: Any,
    sum_cov: np.ndarray,
    sum_m6a: np.ndarray,
    sum_acc: np.ndarray,
    sum_occ: np.ndarray,
    used: int,
    next_report: int,
    t0: float,
    n_sites: int,
) -> Tuple[int, int]:
    """Score every site window of one chromosome and update the aggregates.

    Parameters
    ----------
    idx_sites, chrom : sites of the chromosome (file order) and their chromosome.
    cov_m6a, cov_msp, cov_nuc, cov_un : cumulative per-base coverage arrays.
    size, flank, width : window geometry (extent, half-window, full width).
    args : parsed CLI arguments (``min_fibers`` filter).
    scores_fh : open per-site scores TSV handle.
    sum_cov, sum_m6a, sum_acc, sum_occ : running accumulators (updated in place).
    used, next_report : running site counter and next progress-report threshold.
    t0, n_sites : run start time and total site count (progress log).

    Returns
    -------
    tuple
        ``(used, next_report)`` after this chromosome.
    """
    for s, e, name in idx_sites:
        used, next_report = _score_site_window(
            s, e, name, chrom, cov_m6a, cov_msp, cov_nuc, cov_un, size,
            flank, width, args, scores_fh, sum_cov, sum_m6a, sum_acc,
            sum_occ, used, next_report, t0, n_sites)
    return used, next_report


def _slice_site_window(
    cov_m6a: np.ndarray, cov_msp: np.ndarray,
    cov_nuc: np.ndarray, cov_un: np.ndarray,
    s: int, e: int, size: int, flank: int, width: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Slice or zero-pad the four coverage signals over one site window.

    Parameters
    ----------
    cov_m6a, cov_msp, cov_nuc, cov_un : cumulative per-base coverage arrays.
    s, e : site coordinates; the window centers on their midpoint.
    size, flank, width : window geometry (extent, half-window, full width).

    Returns
    -------
    tuple
        Windowed ``(m6a, msp, nuc, union)`` signal arrays of length ``width``.
    """
    center = (s + e) // 2
    ws, we = center - flank, center + flank
    pad_l = max(0, -ws)
    pad_r = max(0, we - size)
    lo = max(0, ws)
    hi = min(size, we)
    if hi - lo == width:
        w_m6a = cov_m6a[lo:hi]
        w_msp = cov_msp[lo:hi]
        w_nuc = cov_nuc[lo:hi]
        w_un = cov_un[lo:hi]
    else:
        w_m6a = np.pad(cov_m6a[lo:hi], (pad_l, pad_r))
        w_msp = np.pad(cov_msp[lo:hi], (pad_l, pad_r))
        w_nuc = np.pad(cov_nuc[lo:hi], (pad_l, pad_r))
        w_un = np.pad(cov_un[lo:hi], (pad_l, pad_r))
    return w_m6a, w_msp, w_nuc, w_un


def _write_site_scores_row(
    scores_fh: Any, chrom: str, s: int, e: int, name: str,
    cov: np.ndarray, m6a_sig: np.ndarray, flank: int,
) -> None:
    """Write one per-site footprint-scores TSV row.

    Parameters
    ----------
    scores_fh : open per-site scores TSV handle.
    chrom, s, e, name : site coordinates and motif name (row identity).
    cov, m6a_sig : windowed union coverage and m6A signal (float arrays).
    flank : half-window width used by the footprint score.

    Returns
    -------
    None
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        m6a_frac = np.where(cov > 0, m6a_sig / np.maximum(cov, 1), 0.0)
    half = max(1, (e - s) // 2)
    scores_fh.write(
        f"{chrom}\t{s}\t{e}\t{name}\t"
        f"{round(footprint_score(m6a_frac, flank, half), 6)}\t"
        f"{round(float(np.mean(m6a_frac)), 6)}\n")


def _report_site_progress(
    used: int, next_report: int, n_sites: int, t0: float,
) -> int:
    """Log site profiling progress at the current report threshold.

    Parameters
    ----------
    used : sites profiled so far.
    next_report : threshold triggering the progress report.
    n_sites : total site count.
    t0 : run start time in seconds.

    Returns
    -------
    int
        The next progress-report threshold.
    """
    if used >= next_report:
        el = time.time() - t0
        rate = used / el
        eta = (n_sites - used) / rate if rate else 0.0
        logger.info(
            f"profiled {used}/{n_sites} sites ({used / n_sites * 100:.0f}%), "
            f"{el:.0f}s elapsed, {rate:.0f} sites/s, ETA {eta / 60:.0f} min")
        next_report += SITE_INCR
    return next_report


def _score_site_window(
    s: int, e: int, name: str, chrom: str,
    cov_m6a: np.ndarray, cov_msp: np.ndarray,
    cov_nuc: np.ndarray, cov_un: np.ndarray,
    size: int, flank: int, width: int,
    args: argparse.Namespace, scores_fh: Any,
    sum_cov: np.ndarray, sum_m6a: np.ndarray,
    sum_acc: np.ndarray, sum_occ: np.ndarray,
    used: int, next_report: int,
    t0: float, n_sites: int,
) -> Tuple[int, int]:
    """Score one site window, write its row and update the aggregates.

    Parameters
    ----------
    s, e, name : site coordinates and motif name.
    chrom : chromosome the site belongs to (scores row).
    cov_m6a, cov_msp, cov_nuc, cov_un : cumulative per-base coverage arrays.
    size, flank, width : window geometry (extent, half-window, full width).
    args : parsed CLI arguments (``min_fibers`` filter).
    scores_fh : open per-site scores TSV handle.
    sum_cov, sum_m6a, sum_acc, sum_occ : running accumulators (updated in place).
    used, next_report : running site counter and next progress-report threshold.
    t0, n_sites : run start time and total site count (progress log).

    Returns
    -------
    tuple
        ``(used, next_report)`` after this site (unchanged when the site
        fails the ``min_fibers`` filter).
    """
    w_m6a, w_msp, w_nuc, w_un = _slice_site_window(
        cov_m6a, cov_msp, cov_nuc, cov_un, s, e, size, flank, width)
    cov = w_un.astype(np.float64)
    m6a_sig = w_m6a.astype(np.float64)
    acc = w_msp.astype(np.float64)
    occ = w_nuc.astype(np.float64)
    if cov.max() < args.min_fibers:
        return used, next_report
    used += 1
    sum_cov += cov
    sum_m6a += m6a_sig
    sum_acc += acc
    sum_occ += occ
    _write_site_scores_row(scores_fh, chrom, s, e, name, cov, m6a_sig, flank)
    next_report = _report_site_progress(used, next_report, n_sites, t0)
    return used, next_report


def _compute_window_extent(idx_sites: List[Tuple[int, int, str]], flank: int) -> int:
    """Compute the smallest window extent covering every site of a chromosome.

    Parameters
    ----------
    idx_sites : list of (start, end, name)
        Sites of the chromosome in file order.
    flank : int
        Window half-size around the motif center.

    Returns
    -------
    int
        Largest ``center + flank`` over the sites (0 for no sites).
    """
    size = 0
    for s, e, _n in idx_sites:
        we = ((s + e) // 2) + flank
        if we > size:
            size = we
    return size


def _compute_coverage_arrays(
    file_parts: Dict[str, List[Tuple[np.ndarray, np.ndarray, np.ndarray]]],
    size: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Cumulate the per-file blocks into the four per-base coverage arrays.

    Parameters
    ----------
    file_parts : dict
        Kept blocks per element file from ``_collect_chrom_blocks``.
    size : int
        Window size; every array has ``size`` entries.

    Returns
    -------
    tuple
        ``(cov_m6a, cov_msp, cov_nuc, cov_un)`` cumulative coverage arrays.
    """
    un_parts = file_parts["msp"] + file_parts["nuc"]
    cov_m6a = np.cumsum(_compute_merged_diff(file_parts["m6a"], size)[:size])
    cov_msp = np.cumsum(_compute_merged_diff(file_parts["msp"], size)[:size])
    cov_nuc = np.cumsum(_compute_merged_diff(file_parts["nuc"], size)[:size])
    cov_un = np.cumsum(_compute_merged_diff(un_parts, size)[:size])
    return cov_m6a, cov_msp, cov_nuc, cov_un


def _profile_chrom(
    chrom: str, idx_sites: List[Tuple[int, int, str]],
    flank: int, width: int, args: argparse.Namespace,
    paths: Dict[str, str], rec_iters: Dict[str, Any],
    pending: Dict[str, Any], passed: Dict[str, set],
    mappers: Dict[str, IdMapper], mapper_of: Dict[str, str],
    sum_cov: np.ndarray, sum_m6a: np.ndarray,
    sum_acc: np.ndarray, sum_occ: np.ndarray,
    used: int, next_report: int, scores_fh: Any,
    t0: float, n_sites: int,
) -> Tuple[int, int]:
    """Profile all sites of one chromosome end to end.

    Parameters
    ----------
    chrom, idx_sites : chromosome name and its sites (file order).
    flank, width : window half-size and full width.
    args : parsed CLI arguments.
    paths, rec_iters, pending, passed, mappers, mapper_of : element stream
        state from ``_prepare_element_streams`` (mutated in place).
    sum_cov, sum_m6a, sum_acc, sum_occ : running accumulators (updated in place).
    used, next_report : running site counter and progress-report threshold.
    scores_fh : open per-site scores TSV handle.
    t0, n_sites : run start time and total site count (progress log).

    Returns
    -------
    tuple
        ``(used, next_report)`` after this chromosome.
    """
    size = _compute_window_extent(idx_sites, flank)
    file_parts, n_rec = _collect_chrom_blocks(
        chrom, size, paths, rec_iters, pending, passed, mappers, mapper_of)

    cov_m6a, cov_msp, cov_nuc, cov_un = _compute_coverage_arrays(file_parts, size)
    del file_parts

    used, next_report = _accumulate_site_scores(
        idx_sites, chrom, cov_m6a, cov_msp, cov_nuc, cov_un, size, flank,
        width, args, scores_fh, sum_cov, sum_m6a, sum_acc, sum_occ, used,
        next_report, t0, n_sites)
    logger.info(f"chrom {chrom}: {len(idx_sites)} sites, {n_rec} fiber records, "
                f"{time.time() - t0:.0f}s elapsed")
    return used, next_report


def _compute_profile_fractions(sum_cov: np.ndarray, sum_m6a: np.ndarray,
                               sum_acc: np.ndarray, sum_occ: np.ndarray,
                               flank: int,
                               ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute the mean per-position fractions and the relative position axis.

    Parameters
    ----------
    sum_cov, sum_m6a, sum_acc, sum_occ : np.ndarray
        Aggregated coverage / m6A / accessibility / nucleosome sums.
    flank : int
        Window half-size (defines the position axis).

    Returns
    -------
    tuple
        ``(rel, m6a_frac, acc_frac, occ_frac)``.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        m6a_frac = np.where(sum_cov > 0, sum_m6a / np.maximum(sum_cov, 1), np.nan)
        acc_frac = np.where(sum_cov > 0, sum_acc / np.maximum(sum_cov, 1), np.nan)
        occ_frac = np.where(sum_cov > 0, sum_occ / np.maximum(sum_cov, 1), np.nan)

    rel = np.arange(-flank, flank)
    return rel, m6a_frac, acc_frac, occ_frac


def _write_profile_table(args: argparse.Namespace, rel: np.ndarray,
                         sum_cov: np.ndarray, m6a_frac: np.ndarray,
                         acc_frac: np.ndarray, occ_frac: np.ndarray,
                         width: int) -> Path:
    """Write the aggregate motif profile TSV.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments (``outdir``, ``sample``).
    rel, sum_cov, m6a_frac, acc_frac, occ_frac : np.ndarray
        Position axis, fiber coverage and the three fraction signals.
    width : int
        Number of positions (window width).

    Returns
    -------
    pathlib.Path
        Path of the written profile TSV.
    """
    rows = [
        [int(rel[i]), int(sum_cov[i]), round(float(m6a_frac[i]), 6),
         round(float(acc_frac[i]), 6), round(float(occ_frac[i]), 6)]
        for i in range(width)
    ]
    profile_tsv = args.outdir / f"{args.sample}.motif_profile.tsv"
    write_tsv(str(profile_tsv),
              ["position", "fiber_coverage", "m6a_frac", "accessibility_frac",
               "nuc_occupancy_frac"], rows)
    return profile_tsv


def _parse_motif_filter(raw: Optional[str]) -> Optional[set]:
    """Parse the comma-separated ``--motif-filter`` value into a motif set.

    Parameters
    ----------
    raw : str or None
        Raw ``--motif-filter`` CLI value.

    Returns
    -------
    set or None
        Motif names to keep, or None when no filter was given.
    """
    motif_filter = None
    if raw:
        motif_filter = {k.strip() for k in raw.split(",") if k.strip()}
    return motif_filter


def _validate_site_counts(n_sites: int, motif_filter: Optional[set]) -> bool:
    """Check the loaded site count and warn about an unfiltered huge catalog.

    Parameters
    ----------
    n_sites : int
        Number of motif sites loaded.
    motif_filter : set or None
        Parsed motif filter (None means no filter was given).

    Returns
    -------
    bool
        False when there are no sites to profile.
    """
    if n_sites == 0:
        logger.error("no motif sites to profile; no outputs written")
        return False
    if n_sites > 1_000_000 and not motif_filter:
        logger.warning(
            f"{n_sites} sites and no --motif-filter: the per-site scores table "
            f"will be huge; consider --motif-filter"
        )
    return True


def _init_accumulators(width: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray,
                                            np.ndarray, int, int]:
    """Create the running profile accumulators and the site counters.

    Parameters
    ----------
    width : int
        Window width (number of positions).

    Returns
    -------
    tuple
        ``(sum_cov, sum_m6a, sum_acc, sum_occ, used, next_report)``.
    """
    sum_cov = np.zeros(width, dtype=np.float64)
    sum_m6a = np.zeros(width, dtype=np.float64)
    sum_acc = np.zeros(width, dtype=np.float64)
    sum_occ = np.zeros(width, dtype=np.float64)
    used = 0
    next_report = SITE_INCR
    return sum_cov, sum_m6a, sum_acc, sum_occ, used, next_report


def _finalize_scores(scores_fh: Any, scores_tmp: Path, scores_path: Path,
                     used: int, n_sites: int, args: argparse.Namespace) -> bool:
    """Publish the per-site scores TSV and check the min_fibers outcome.

    Parameters
    ----------
    scores_fh : file object
        Open temporary scores TSV handle.
    scores_tmp, scores_path : pathlib.Path
        Temporary and final TSV paths.
    used, n_sites : int
        Scored site counter and total site count.
    args : argparse.Namespace
        Parsed CLI arguments (``min_fibers``).

    Returns
    -------
    bool
        False when no site passed the min_fibers filter.
    """
    scores_fh.close()
    os.replace(scores_tmp, scores_path)
    logger.info(f"Used {used}/{n_sites} sites (min_fibers={args.min_fibers})")
    if used == 0:
        logger.error("No motif site passed min_fibers filter; no outputs written")
        return False
    return True


def _emit_profile_outputs(args: argparse.Namespace, sum_cov: np.ndarray,
                          sum_m6a: np.ndarray, sum_acc: np.ndarray,
                          sum_occ: np.ndarray, flank: int, width: int,
                          scores_path: Path, t0: float) -> None:
    """Write the aggregate profile TSV, save the figure and log completion.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments.
    sum_cov, sum_m6a, sum_acc, sum_occ : np.ndarray
        Running accumulators over all scored sites.
    flank, width : int
        Window half-size and full width.
    scores_path : pathlib.Path
        Published per-site scores TSV path (completion log).
    t0 : float
        Run start time (completion log).
    """
    rel, m6a_frac, acc_frac, occ_frac = _compute_profile_fractions(
        sum_cov, sum_m6a, sum_acc, sum_occ, flank)
    profile_tsv = _write_profile_table(
        args, rel, sum_cov, m6a_frac, acc_frac, occ_frac, width)
    _plot(args, rel, m6a_frac, acc_frac, occ_frac,
          image_formats=args.formats if args.formats else ["pdf"],
          dpi=args.dpi)
    logger.info(f"Wrote {profile_tsv}, {scores_path} and profile figure "
                f"(total {time.time() - t0:.0f}s)")


def run(args: argparse.Namespace) -> int:
    t0 = time.time()
    motif_filter = _parse_motif_filter(args.motif_filter)
    by_chrom = _load_sites_grouped(str(args.motif_sites), motif_filter)
    n_sites = sum(len(v) for v in by_chrom.values())
    logger.info(f"Loaded {n_sites} motif sites")

    flank = args.flank
    width = 2 * flank
    if not _validate_site_counts(n_sites, motif_filter):
        return 1

    paths = {"m6a": str(args.m6a), "msp": str(args.msp), "nuc": str(args.nuc)}
    rec_iters, pending, passed, mappers, mapper_of = _prepare_element_streams(paths)
    sum_cov, sum_m6a, sum_acc, sum_occ, used, next_report = _init_accumulators(width)
    scores_fh, scores_path, scores_tmp = _open_scores_tsv(args)

    for chrom, idx_sites in by_chrom.items():
        used, next_report = _profile_chrom(
            chrom, idx_sites, flank, width, args, paths, rec_iters, pending,
            passed, mappers, mapper_of, sum_cov, sum_m6a, sum_acc, sum_occ,
            used, next_report, scores_fh, t0, n_sites)

    if not _finalize_scores(scores_fh, scores_tmp, scores_path, used, n_sites, args):
        return 1

    _emit_profile_outputs(args, sum_cov, sum_m6a, sum_acc, sum_occ,
                          flank, width, scores_path, t0)
    return 0


def _plot(args, rel, m6a_frac, acc_frac, occ_frac,
          image_formats: Optional[List[PlotFormat]] = None,
          dpi: int = 300) -> None:
    """Save the motif-centered aggregate profile figure.

    image_formats : List[str], optional
        Save formats. Default ``["pdf"]``.
    """
    image_formats = _validate_image_formats(image_formats)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = _create_profile_axes(plt)
    _draw_profile_lines(ax, rel, m6a_frac, acc_frac, occ_frac)
    _annotate_profile_panel(ax, args)
    _save_profile_figure(fig, args, image_formats, dpi)
    plt.close(fig)


def _validate_image_formats(image_formats: Optional[List[PlotFormat]]) -> List[PlotFormat]:
    """Return the validated image-format list, defaulting to ``["pdf"]``.

    Parameters
    ----------
    image_formats : list of str or None
        Requested formats; None selects the default.

    Returns
    -------
    list of str
        Formats checked against ``VALID_FORMATS``.
    """
    if image_formats is None:
        image_formats = ["pdf"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")
    return image_formats


def _create_profile_axes(plt: Any) -> Tuple[Any, Any]:
    """Create the figure and axes of the profile layout.

    Parameters
    ----------
    plt : module
        The imported ``matplotlib.pyplot`` module.

    Returns
    -------
    tuple
        ``(fig, ax)`` from ``plt.subplots(figsize=(7, 4.5))``.
    """
    fig, ax = plt.subplots(figsize=(7, 4.5))
    return fig, ax


def _draw_profile_lines(ax: Any, rel: np.ndarray, m6a_frac: np.ndarray,
                        acc_frac: np.ndarray, occ_frac: np.ndarray) -> None:
    """Draw the three aggregate profile traces on *ax*.

    Parameters
    ----------
    ax : matplotlib axes
        Axes to draw on.
    rel : np.ndarray
        Positions relative to the motif center.
    m6a_frac, acc_frac, occ_frac : np.ndarray
        Per-position m6A / accessibility / nucleosome fractions.
    """
    ax.plot(rel, m6a_frac, label="m6A fraction", color="#c0392b")
    ax.plot(rel, acc_frac, label="accessibility (MSP)", color="#2980b9")
    ax.plot(rel, occ_frac, label="nucleosome occupancy", color="#27ae60")


def _annotate_profile_panel(ax: Any, args: argparse.Namespace) -> None:
    """Add the motif-center marker, labels, title and legend to *ax*.

    Parameters
    ----------
    ax : matplotlib axes
        Axes to annotate.
    args : argparse.Namespace
        Parsed CLI arguments; ``sample`` provides the panel title.
    """
    ax.axvline(0, ls="--", lw=0.8, color="grey")
    ax.set_xlabel("position relative to motif center (bp)")
    ax.set_ylabel("fraction of fibers")
    ax.set_title(f"{args.sample} motif-centered profile")
    ax.legend(frameon=False, fontsize=8)


def _save_profile_figure(fig: Any, args: argparse.Namespace,
                         image_formats: Sequence[str], dpi: int) -> None:
    """Write the figure in every requested format.

    Parameters
    ----------
    fig : matplotlib figure
        Figure to save.
    args : argparse.Namespace
        Parsed CLI arguments; ``outdir``/``sample`` build the output path.
    image_formats : list of str
        Formats to write.
    dpi : int
        Resolution for raster formats.
    """
    out_base = args.outdir / f"{args.sample}.motif_profile"
    for fmt in image_formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Saved {out_path}")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="motif_profile.py",
        description="Aggregate m6A/accessibility/nucleosome profiles around motif sites.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-m", "--motif-sites", type=Path, required=True,
                   help="motif occurrence BED")
    p.add_argument("-a", "--m6a", type=Path, required=True, help="m6A BED12 (.bed.gz)")
    p.add_argument("-s", "--msp", type=Path, required=True, help="MSP BED12 (.bed.gz)")
    p.add_argument("-u", "--nuc", type=Path, required=True, help="nucleosome BED12 (.bed.gz)")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="output directory")
    p.add_argument("--sample", type=str, default="sample", help="sample name prefix")
    p.add_argument("-f", "--flank", type=int, default=250,
                   help="window half-size around motif center (bp)")
    p.add_argument("-i", "--min-fibers", type=int, default=10,
                   help="minimum fiber coverage per site to include")
    p.add_argument("--motif-filter", type=str, default=None,
                   help="comma-separated motif names to keep (part before '@')")
    p.add_argument("--format", action="append", dest="formats",
                   metavar="FMT",
                   help="Image format (png/pdf/svg/...). Repeatable. "
                        "Default: pdf.")
    p.add_argument("--dpi", type=int, default=300,
                   help="figure dpi (raster formats only)")
    p.add_argument("-l", "--log", type=Path, default=None,
                   help="log file path (default: log to stdout)")
    p.add_argument("-n", "--dry-run", action="store_true", help="only log the plan")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    logger = _get_logger(args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for f in (args.motif_sites, args.m6a, args.msp, args.nuc):
        if not f.exists():
            logger.error(f"input not found: {f}")
            return 1
    if args.dry_run:
        logger.info(f"[DRY-RUN] would profile {args.motif_sites} -> {args.outdir}")
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
