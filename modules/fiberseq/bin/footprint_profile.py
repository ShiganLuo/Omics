#!/usr/bin/env python3
"""TF footprinting on single fibers around motif sites.

Classifies every fiber over a motif site into three categories [1]:
  (i)   MSP covering the motif with an m6A-free footprint in the motif core,
  (ii)  MSP covering the motif without a footprint,
  (iii) nucleosome occupying the motif.
Then aggregates m6A fraction profiles per category and compares per-site
footprint scores between categories with a Kolmogorov-Smirnov test.

Implementation note (vectorized):
    The legacy implementation re-scanned all fiber records overlapping each
    site window separately for every site (hundreds of ms/site => weeks on
    full motif catalogs). This version streams each element BED exactly once
    per chromosome into per-fiber MERGED span lists (a fiber's disjoint
    BED12 blocks are union-merged per file, plus the msp+nuc cross-file
    union), position-sorted. Each site then

    * classifies fibers with searchsorted slices + ``np.isin`` (no per-fiber
      Python loop) -- a merged span overlaps the core iff some raw block of
      that fiber does (the union is contiguous), so classification is exact;
    * derives per-category window signals by clipping merged spans of
      category fibers into a window difference array -- exactly the legacy
      block_signal(uniq_fibers=True) / coverage_signal() semantics
      (positions before the contig start carry zero coverage, as in the
      legacy block clipping).

    Site order, arithmetic and rounding are unchanged, so outputs are
    identical to the legacy run for the same chromosome-grouped inputs.

Usage:
    python footprint_profile.py -m ctcf_sites.bed -a sample.m6a.bed.gz \
        -s sample.msp.bed.gz -u sample.nuc.bed.gz -o out/ --sample s1 \
        [--motif-filter CTCF@,MYC@]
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

CATEGORIES = ("msp_footprint", "msp_no_footprint", "nucleosome")
SITE_INCR = 100_000


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("FootprintProfile", log_file=str(log_file))
    else:
        lg = setup_logger("FootprintProfile")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()


def footprint_score(m6a_frac: np.ndarray, motif_half: int) -> float:
    """Flank-max minus center-sum score over the motif window."""
    n = len(m6a_frac)
    center = n // 2
    left = m6a_frac[: center - motif_half]
    right = m6a_frac[center + motif_half:]
    center_sig = m6a_frac[center - motif_half: center + motif_half]
    if len(left) == 0 or len(right) == 0:
        return 0.0
    return float(np.max(left) + np.max(right) - np.sum(center_sig))


def _merged_spans(fid: array, start: array, end: array,
                  ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Union-merge blocks per fiber; return (fid, start, end) sorted by start.

    Same semantics as FiberlibUtil.block_signal's per-fiber span merge,
    vectorized via a segmented running-max.
    """
    n = len(fid)
    if n == 0:
        e_f = np.empty(0, dtype=np.int64)
        return e_f, e_f.copy(), e_f.copy()
    fid_a = np.frombuffer(fid, dtype=np.int64)
    st_a = np.frombuffer(start, dtype=np.int64)
    en_a = np.frombuffer(end, dtype=np.int64)
    order = np.lexsort((st_a, fid_a))
    f = fid_a[order]
    s = st_a[order]
    e = en_a[order]
    first = np.empty(n, dtype=bool)
    first[0] = True
    np.not_equal(f[1:], f[:-1], out=first[1:])
    base = f * (int(e.max()) + 1)
    run_max = np.maximum.accumulate(e + base) - base
    prev_max = np.empty(n, dtype=np.int64)
    prev_max[0] = np.iinfo(np.int64).min
    prev_max[1:] = run_max[:-1]
    starts = first | (s > prev_max)
    idx = np.flatnonzero(starts)
    m_start = s[idx]
    m_end = np.empty(idx.shape[0], dtype=np.int64)
    m_end[:-1] = run_max[idx[1:] - 1]
    m_end[-1] = run_max[-1]
    m_fid = f[idx]
    pos = np.argsort(m_start, kind="stable")
    return m_fid[pos], m_start[pos], m_end[pos]


class _SpanSet:
    """Position-sorted per-fiber merged spans of one element set."""

    __slots__ = ("fid", "start", "end", "max_span")

    def __init__(self, fid: np.ndarray, start: np.ndarray, end: np.ndarray):
        self.fid = fid
        self.start = start
        self.end = end
        self.max_span = int(np.max(end - start)) if len(end) else 1

    def window(self, ws: int, we: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Merged spans overlapping [ws, we), clipped to the window (rel. coords)."""
        lo = np.searchsorted(self.start, ws - self.max_span, side="left")
        hi = np.searchsorted(self.start, we, side="right")
        s = self.start[lo:hi]
        e = self.end[lo:hi]
        f = self.fid[lo:hi]
        keep = (s < we) & (e > ws)
        s = np.clip(s[keep], ws, we) - ws
        e = np.clip(e[keep], ws, we) - ws
        return f[keep], s, e


def _coverage_window(spans: _SpanSet, keep_fids: Optional[np.ndarray],
                     ws: int, we: int) -> np.ndarray:
    """Per-base distinct-fiber coverage over [ws, we) from merged spans.

    keep_fids: sorted fiber ids to restrict to (None = all). Positions
    outside the contig carry zero coverage, matching legacy block clipping.
    """
    width = we - ws
    diff = np.zeros(width + 1, dtype=np.int64)
    f, s, e = spans.window(ws, we)
    if keep_fids is not None and len(f):
        pos = np.searchsorted(keep_fids, f)
        pos[pos == len(keep_fids)] = 0
        m = keep_fids[pos] == f
        f, s, e = f[m], s[m], e[m]
    if len(s):
        diff += np.bincount(s, minlength=width + 1)
        diff -= np.bincount(e, minlength=width + 1)
    return np.cumsum(diff[:width])


def _overlapping_fids(spans: _SpanSet, cs: int, ce: int) -> np.ndarray:
    """Sorted unique fiber ids with any merged span overlapping [cs, ce)."""
    lo = np.searchsorted(spans.start, cs - spans.max_span, side="left")
    hi = np.searchsorted(spans.start, ce, side="right")
    s = spans.start[lo:hi]
    e = spans.end[lo:hi]
    f = spans.fid[lo:hi]
    hit = f[(s < ce) & (e > cs)]
    return np.unique(hit)


def _load_sites_grouped(path: str, motif_filter: Optional[set]) -> Dict[str, List[Tuple[int, int, str]]]:
    """Stream the sites BED into {chrom: [(start, end, name), ...]} (file order)."""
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


def _skip_to_chrom(p: str, chrom: str, paths: Dict[str, str],
                   rec_iters: Dict[str, Any], pending: Dict[str, Any],
                   passed: Dict[str, set], mappers: Dict[str, IdMapper],
                   mapper_of: Dict[str, str]) -> Any:
    """Advance one element stream past records of other chromosomes.

    Params: p (element key), chrom (target chromosome), paths / rec_iters /
    pending / passed (shared streaming state, mutated in place), mappers /
    mapper_of (fiber id mapping; skipped batches are registered with the
    shared IdMapper so parser fiber ids stay contiguous, only their blocks
    are discarded). Returns the pending record once it sits on ``chrom`` or
    the stream ends. Raises ValueError when ``chrom`` records were already
    passed.
    """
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
    return item


def _clip_chrom_blocks(p: str, item: Any, size: int,
                       mappers: Dict[str, IdMapper], mapper_of: Dict[str, str],
                       rec_iters: Dict[str, Any], pending: Dict[str, Any]
                       ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Clip the pending stream record to ``size`` and advance the stream.

    Params: p (element key), item (pending record, may be None), size
    (window limit), mappers / mapper_of (fiber id mapping), rec_iters /
    pending (shared streaming state, mutated in place). Returns the
    (fid, start, end) block arrays, all empty when item is None.
    """
    if item is None:
        return (np.empty(0, dtype=np.int64),) * 3
    _chrom, b_fid, b_start, b_end, new_pairs = item
    mp_key = mapper_of[p]
    mappers[mp_key].extend(p, new_pairs)
    fid_arr = mappers[mp_key].arr(p)[b_fid]
    clip = np.minimum(b_end, size)
    keep = (b_start < clip) & (b_end > b_start)
    pending[p] = next(rec_iters[p], None)
    return fid_arr[keep], b_start[keep], clip[keep]


def _prepare_chrom_spans(chrom: str, idx_sites: List[Tuple[int, int, str]],
                         flank: int, paths: Dict[str, str],
                         rec_iters: Dict[str, Any], pending: Dict[str, Any],
                         passed: Dict[str, set], mappers: Dict[str, IdMapper],
                         mapper_of: Dict[str, str]
                         ) -> Tuple[_SpanSet, _SpanSet, _SpanSet, _SpanSet]:
    """Advance every element stream to ``chrom`` and build its merged spans.

    Params: chrom (target chromosome), idx_sites (that chromosome's sites),
    flank (profile half-window), paths / rec_iters / pending / passed /
    mappers / mapper_of (shared streaming state, mutated in place).
    Returns the m6a, msp, nuc and msp+nuc union ``_SpanSet``s.
    """
    size = 0
    for s, e, _n in idx_sites:
        we = ((s + e) // 2) + flank
        if we > size:
            size = we

    raw: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for p in paths:
        item = _skip_to_chrom(p, chrom, paths, rec_iters, pending, passed,
                              mappers, mapper_of)
        raw[p] = _clip_chrom_blocks(p, item, size, mappers, mapper_of,
                                    rec_iters, pending)

    S_m6a = _SpanSet(*_merged_spans(*raw["m6a"]))
    S_msp = _SpanSet(*_merged_spans(*raw["msp"]))
    S_nuc = _SpanSet(*_merged_spans(*raw["nuc"]))
    S_un = _SpanSet(*_merged_spans(
        np.concatenate([S_msp.fid, S_nuc.fid]),
        np.concatenate([S_msp.start, S_nuc.start]),
        np.concatenate([S_msp.end, S_nuc.end])))
    del raw
    return S_m6a, S_msp, S_nuc, S_un


def _classify_site(s: int, e: int, S_msp: _SpanSet, S_nuc: _SpanSet,
                   S_m6a: _SpanSet, flank: int
                   ) -> Tuple[int, int, np.ndarray, np.ndarray, np.ndarray]:
    """Classify a site's overlapping fibers into the three categories.

    Params: s / e (site coordinates), S_msp / S_nuc / S_m6a (element span
    sets), flank (profile half-window). Returns (ws, we, fp_fids, nf_fids,
    nuc_cat): the profile window and the three category fiber id arrays.
    """
    core_s, core_e = s, e
    center = (s + e) // 2
    ws, we = center - flank, center + flank

    msp_fids = _overlapping_fids(S_msp, core_s, core_e)
    nuc_fids = _overlapping_fids(S_nuc, core_s, core_e)
    m6a_fids = _overlapping_fids(S_m6a, core_s, core_e)

    if len(msp_fids) and len(m6a_fids):
        in_m6a = np.isin(msp_fids, m6a_fids, assume_unique=True)
        fp_fids = msp_fids[~in_m6a]
        nf_fids = msp_fids[in_m6a]
    else:
        fp_fids = msp_fids
        nf_fids = msp_fids[:0]
    if len(nuc_fids) and len(msp_fids):
        nuc_cat = nuc_fids[~np.isin(nuc_fids, msp_fids, assume_unique=True)]
    else:
        nuc_cat = nuc_fids

    return ws, we, fp_fids, nf_fids, nuc_cat


def _aggregate_site(ws: int, we: int, fp_fids: np.ndarray,
                    nf_fids: np.ndarray, nuc_cat: np.ndarray,
                    S_un: _SpanSet, S_m6a: _SpanSet,
                    agg: Dict[str, Dict[str, np.ndarray]],
                    score_sets: Dict[str, array], s: int, e: int) -> None:
    """Accumulate a site's per-category window signals and footprint scores.

    Params: ws / we (profile window), fp_fids / nf_fids / nuc_cat (the
    category fiber ids), S_un / S_m6a (span sets), agg / score_sets
    (accumulators), s / e (site coordinates for the motif half-width).
    Returns None.
    """
    for cat, keep in (("msp_footprint", fp_fids),
                      ("msp_no_footprint", nf_fids),
                      ("nucleosome", nuc_cat)):
        if not keep.size:
            continue
        cov = _coverage_window(S_un, keep, ws, we).astype(np.float64)
        m6a_sig = _coverage_window(S_m6a, keep, ws, we).astype(np.float64)
        agg[cat]["cov"] += cov
        agg[cat]["m6a"] += m6a_sig
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(cov > 0, m6a_sig / np.maximum(cov, 1), 0.0)
        score_sets[cat].append(
            footprint_score(frac, max(1, (e - s) // 2)))


def _process_site(chrom: str, s: int, e: int, name: str,
                  S_msp: _SpanSet, S_nuc: _SpanSet, S_m6a: _SpanSet,
                  S_un: _SpanSet, flank: int, cats_fh: Any,
                  agg: Dict[str, Dict[str, np.ndarray]],
                  score_sets: Dict[str, array], t0: float,
                  n_sites: int, done: int, next_report: int) -> Tuple[int, int]:
    """Classify one site's fibers, write its category row and aggregate it.

    Params: chrom / s / e / name (site identity), S_msp / S_nuc / S_m6a /
    S_un (span sets), flank (profile half-window), cats_fh (category row
    sink), agg / score_sets (accumulators), t0 / n_sites / done /
    next_report (progress reporting). Returns the updated (done,
    next_report) counters.
    """
    ws, we, fp_fids, nf_fids, nuc_cat = _classify_site(
        s, e, S_msp, S_nuc, S_m6a, flank)
    cats_fh.write(f"{chrom}\t{s}\t{e}\t{name}\t"
                  f"{len(fp_fids)}\t{len(nf_fids)}\t{len(nuc_cat)}\n")
    done += 1
    if done >= next_report:
        el = time.time() - t0
        rate = done / el
        logger.info(
            f"processed {done}/{n_sites} sites ({done / n_sites * 100:.0f}%), "
            f"{el:.0f}s elapsed, {rate:.0f} sites/s, "
            f"ETA {(n_sites - done) / rate / 60:.0f} min")
        next_report += SITE_INCR
    _aggregate_site(ws, we, fp_fids, nf_fids, nuc_cat, S_un, S_m6a,
                    agg, score_sets, s, e)
    return done, next_report


def _process_sites(chrom: str, idx_sites: List[Tuple[int, int, str]],
                   S_msp: _SpanSet, S_nuc: _SpanSet, S_m6a: _SpanSet,
                   S_un: _SpanSet, flank: int, cats_fh: Any,
                   agg: Dict[str, Dict[str, np.ndarray]],
                   score_sets: Dict[str, array], t0: float, n_sites: int,
                   done: int, next_report: int) -> Tuple[int, int]:
    """Classify the fibers of every site on one chromosome and aggregate them.

    Writes one category-count row per site to ``cats_fh``, accumulates the
    window coverage / m6A signals into ``agg`` and the per-site footprint
    scores into ``score_sets``, and logs progress every SITE_INCR sites.
    Params: chrom, idx_sites, the four span sets, flank, the output and
    aggregation containers, t0 / n_sites / done / next_report for progress
    reporting. Returns the updated (done, next_report) counters.
    """
    for s, e, name in idx_sites:
        done, next_report = _process_site(
            chrom, s, e, name, S_msp, S_nuc, S_m6a, S_un, flank, cats_fh,
            agg, score_sets, t0, n_sites, done, next_report)
    return done, next_report


def _write_profiles(args: argparse.Namespace, rel: np.ndarray,
                    agg: Dict[str, Dict[str, np.ndarray]], width: int) -> None:
    """Write the per-position m6A-fraction profile table.

    Params: args (CLI namespace: outdir, sample), rel (relative positions),
    agg (per-category cov / m6a accumulators), width (profile width in bp).
    Returns None; writes <outdir>/<sample>.footprint_profiles.tsv.
    """
    rows = []
    for i in range(width):
        row = [int(rel[i])]
        for c in CATEGORIES:
            cov = agg[c]["cov"][i]
            frac = agg[c]["m6a"][i] / cov if cov > 0 else "NA"
            row.append(round(float(frac), 6) if frac != "NA" else "NA")
        rows.append(row)
    write_tsv(str(args.outdir / f"{args.sample}.footprint_profiles.tsv"),
              ["position"] + [f"m6a_frac_{c}" for c in CATEGORIES], rows)


def _write_scores(args: argparse.Namespace, score_sets: Dict[str, array],
                  ks_2samp: Any) -> None:
    """Write the pairwise KS comparison of the per-site footprint scores.

    Params: args (CLI namespace: outdir, sample), score_sets (per-category
    score arrays), ks_2samp (the scipy.stats.ks_2samp callable). Returns
    None; writes <outdir>/<sample>.footprint_scores.tsv.
    """
    score_rows = []
    pairs = [("msp_footprint", "msp_no_footprint"),
             ("msp_footprint", "nucleosome")]
    for c1, c2 in pairs:
        a = np.asarray(score_sets[c1], dtype=np.float64)
        b = np.asarray(score_sets[c2], dtype=np.float64)
        if a.size and b.size:
            stat, p = ks_2samp(a, b)
            score_rows.append([c1, c2, int(a.size), int(b.size),
                               round(float(stat), 6), float(p)])
        else:
            score_rows.append([c1, c2, int(a.size), int(b.size), "NA", "NA"])
    write_tsv(str(args.outdir / f"{args.sample}.footprint_scores.tsv"),
              ["group1", "group2", "n1", "n2", "ks_stat", "ks_pvalue"], score_rows)


def _load_sites(args: argparse.Namespace
                ) -> Tuple[Dict[str, List[Tuple[int, int, str]]], int]:
    """Parse --motif-filter and load the motif sites grouped by chromosome.

    Params: args (CLI namespace: motif_sites, motif_filter). Returns
    (by_chrom, n_sites); logs the loaded site count and warns when a huge
    catalog runs without --motif-filter.
    """
    motif_filter = None
    if args.motif_filter:
        motif_filter = {k.strip() for k in args.motif_filter.split(",") if k.strip()}
    by_chrom = _load_sites_grouped(str(args.motif_sites), motif_filter)
    n_sites = sum(len(v) for v in by_chrom.values())
    logger.info(f"Loaded {n_sites} motif sites")
    if n_sites > 1_000_000 and not motif_filter:
        logger.warning(
            f"{n_sites} sites and no --motif-filter: outputs will be huge; "
            f"consider --motif-filter")
    return by_chrom, n_sites


def _build_element_streams(args: argparse.Namespace
                           ) -> Tuple[Dict[str, str], Dict[str, Any],
                                      Dict[str, Any], Dict[str, set],
                                      Dict[str, IdMapper], Dict[str, str]]:
    """Open the three element block streams and their shared bookkeeping.

    Params: args (CLI namespace: m6a, msp, nuc). Returns (paths, rec_iters,
    pending, passed, mappers, mapper_of) for the chromosome sweep.
    """
    paths = {"m6a": str(args.m6a), "msp": str(args.msp), "nuc": str(args.nuc)}
    rec_iters = {p: iter(ChromBlockStream(path)) for p, path in paths.items()}
    pending = {p: next(rec_iters[p], None) for p in paths}
    passed: Dict[str, set] = {p: set() for p in paths}
    mappers = {"all": IdMapper()}
    mapper_of = {"m6a": "all", "msp": "all", "nuc": "all"}
    return paths, rec_iters, pending, passed, mappers, mapper_of


def _open_categories_file(args: argparse.Namespace
                          ) -> Tuple[Any, Path, Path]:
    """Create the output directory and open the categories TSV with a header.

    Params: args (CLI namespace: outdir, sample). Returns (cats_fh,
    cats_path, cats_tmp): the open handle, its final path and the
    temporary path it is written to.
    """
    args.outdir.mkdir(parents=True, exist_ok=True)
    cats_path = args.outdir / f"{args.sample}.footprint_categories.tsv"
    cats_tmp = Path(f"{cats_path}.tmp")
    cats_tmp.unlink(missing_ok=True)
    cats_fh = cats_tmp.open("w", encoding="utf-8")
    cats_fh.write("\t".join(["chrom", "start", "end", "motif", *CATEGORIES]) + "\n")
    return cats_fh, cats_path, cats_tmp


def _init_aggregators(width: int
                      ) -> Tuple[Dict[str, Dict[str, np.ndarray]],
                                 Dict[str, array]]:
    """Create the per-category coverage / m6A accumulators and score sets.

    Params: width (profile width in bp). Returns (agg, score_sets).
    """
    agg = {c: {"cov": np.zeros(width), "m6a": np.zeros(width)} for c in CATEGORIES}
    score_sets: Dict[str, array] = {c: array("d") for c in CATEGORIES}
    return agg, score_sets


def _finalize_outputs(args: argparse.Namespace, cats_fh: Any,
                      cats_path: Path, cats_tmp: Path,
                      agg: Dict[str, Dict[str, np.ndarray]],
                      score_sets: Dict[str, array], flank: int,
                      width: int, ks_2samp: Any, t0: float) -> int:
    """Close the categories TSV and write the profile tables and figure.

    Params: args (CLI namespace: outdir, sample, formats, dpi), cats_fh /
    cats_path / cats_tmp (categories file state), agg / score_sets
    (accumulators), flank / width (profile window), ks_2samp (the scipy
    callable), t0 (run start time). Returns 0, or 1 when no fiber was
    classified at any site.
    """
    cats_fh.close()
    os.replace(cats_tmp, cats_path)

    if sum(len(v) for v in score_sets.values()) == 0:
        logger.error("no fiber classified at any site; no outputs")
        return 1

    rel = np.arange(-flank, flank)
    _write_profiles(args, rel, agg, width)
    _write_scores(args, score_sets, ks_2samp)

    _plot(args, rel, agg,
          image_formats=args.formats if args.formats else ["pdf"],
          dpi=args.dpi)
    logger.info(f"Wrote footprint tables and plot to {args.outdir} "
                f"(total {time.time() - t0:.0f}s)")
    return 0


def run(args: argparse.Namespace) -> int:
    from scipy.stats import ks_2samp

    t0 = time.time()
    by_chrom, n_sites = _load_sites(args)
    if n_sites == 0:
        logger.error("no motif sites; no outputs")
        return 1
    flank = args.flank
    width = 2 * flank
    paths, rec_iters, pending, passed, mappers, mapper_of = _build_element_streams(args)
    cats_fh, cats_path, cats_tmp = _open_categories_file(args)
    agg, score_sets = _init_aggregators(width)

    next_report = SITE_INCR
    done = 0

    for chrom, idx_sites in by_chrom.items():
        S_m6a, S_msp, S_nuc, S_un = _prepare_chrom_spans(
            chrom, idx_sites, flank, paths, rec_iters, pending, passed,
            mappers, mapper_of)
        done, next_report = _process_sites(
            chrom, idx_sites, S_msp, S_nuc, S_m6a, S_un, flank, cats_fh,
            agg, score_sets, t0, n_sites, done, next_report)
        logger.info(f"chrom {chrom}: {len(idx_sites)} sites, "
                    f"{len(S_un.start)} union spans, {time.time() - t0:.0f}s elapsed")
    return _finalize_outputs(
        args, cats_fh, cats_path, cats_tmp, agg, score_sets, flank,
        width, ks_2samp, t0)


def _plot(args, rel, agg,
          image_formats: Optional[List[PlotFormat]] = None,
          dpi: int = 300) -> None:
    """Save the TF footprint m6A-fraction profile figure.

    image_formats : List[str], optional
        Save formats. Default ``["pdf"]``.
    """
    if image_formats is None:
        image_formats = ["pdf"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = _layout_profile_figure()
    _draw_profile_panel(ax, rel, agg)
    _annotate_profile_axes(ax, args)
    fig.tight_layout()
    _save_profile_figure(fig, args, image_formats, dpi)
    plt.close(fig)


def _layout_profile_figure() -> Tuple[Any, Any]:
    """Create the figure and axes of the footprint profile panel.

    Returns the (fig, ax) pair of the 7 x 4.5 inch single-panel subplot.
    """
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4.5))
    return fig, ax


def _draw_profile_panel(ax: Any, rel: np.ndarray,
                        agg: Dict[str, Dict[str, np.ndarray]]) -> None:
    """Draw the per-category m6A-fraction curves and the motif-center line.

    Params: ax (target axes), rel (relative positions), agg (per-category
    cov / m6a accumulators). Returns None.
    """
    colors = {"msp_footprint": "#c0392b", "msp_no_footprint": "#2980b9",
              "nucleosome": "#27ae60"}
    for c in CATEGORIES:
        cov = agg[c]["cov"]
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(cov > 0, agg[c]["m6a"] / np.maximum(cov, 1), np.nan)
        ax.plot(rel, frac, label=c, color=colors[c])
    ax.axvline(0, ls="--", lw=0.8, color="grey")


def _annotate_profile_axes(ax: Any, args: argparse.Namespace) -> None:
    """Set the axis labels, title and legend on the profile axes.

    Params: ax (target axes), args (CLI namespace, supplies the sample
    name). Returns None.
    """
    ax.set_xlabel("position relative to motif center (bp)")
    ax.set_ylabel("m6A fraction of fibers")
    ax.set_title(f"{args.sample} TF footprint")
    ax.legend(frameon=False, fontsize=8)


def _save_profile_figure(fig: Any, args: argparse.Namespace,
                         image_formats: List[PlotFormat], dpi: int) -> None:
    """Save the profile figure once per requested image format.

    Params: fig (figure to save), args (CLI namespace: outdir, sample),
    image_formats (formats to write), dpi (raster dpi). Returns None;
    logs each saved path.
    """
    out_base = args.outdir / f"{args.sample}.footprint_profile"
    for fmt in image_formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Saved {out_path}")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="footprint_profile.py",
        description="Single-fiber TF footprinting around motif sites.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-m", "--motif-sites", type=Path, required=True, help="motif site BED")
    p.add_argument("-a", "--m6a", type=Path, required=True, help="m6A BED12 (.bed.gz)")
    p.add_argument("-s", "--msp", type=Path, required=True, help="MSP BED12 (.bed.gz)")
    p.add_argument("-u", "--nuc", type=Path, required=True, help="nucleosome BED12 (.bed.gz)")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="output directory")
    p.add_argument("--sample", type=str, default="sample", help="sample name prefix")
    p.add_argument("-f", "--flank", type=int, default=1000,
                   help="profile half-window around motif center (bp)")
    p.add_argument("--motif-filter", type=str, default=None,
                   help="comma-separated motif names to keep (part before '@')")
    p.add_argument("--format", action="append", dest="formats",
                   metavar="FMT",
                   help="Image format (png/pdf/svg/...). Repeatable. "
                        "Default: pdf.")
    p.add_argument("--dpi", type=int, default=300,
                   help="figure dpi (raster formats only)")
    p.add_argument("-l", "--log", type=Path, default=None, help="log file")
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
        logger.info(f"[DRY-RUN] would profile footprints -> {args.outdir}")
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
