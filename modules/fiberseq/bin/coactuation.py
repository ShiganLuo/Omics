#!/usr/bin/env python3
"""Co-actuation analysis: pairs of regulatory elements active on the same fiber.

For every pair of regions within --max-distance, counts fibers covering both
regions and how many carry a FIRE element at each (or both). Tests enrichment
of co-actuation with Fisher's exact test and compares the observed co-actuated
fiber proportion against the independence expectation (paper [1]).

Usage:
    python coactuation.py -p sample.fire_peaks.bed --fire sample.fire.bed.gz \
        --msp sample.msp.bed.gz --nuc sample.nuc.bed.gz -o out/ --sample s1
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import (  # noqa: E402
    BedRecord,
    ChromSweep,
    bh_fdr,
    read_bed,
    safe_div,
    setup_logger,
    write_tsv,
)


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("Coactuation", log_file=str(log_file))
    else:
        lg = setup_logger("Coactuation")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()


def run(args: argparse.Namespace) -> int:
    peaks = read_bed(str(args.peaks))
    logger.info(f"peaks={len(peaks)} (streaming fire/msp/nuc per region)")

    pairs = enumerate_pairs(peaks, args.max_distance, args.max_pairs)
    logger.info(f"Testing {len(pairs)} region pairs (max_distance={args.max_distance})")

    region_ov = collect_region_overlaps(args.fire, args.msp, args.nuc, peaks)
    rows, pvals, obs_diffs = test_region_pairs(
        peaks, pairs, region_ov, args.min_fibers)

    if not rows:
        logger.error("no region pair passed min_fibers; no outputs")
        return 1
    qvals = bh_fdr(pvals)
    for row, q in zip(rows, qvals):
        row.append(round(q, 6))
        row.append("yes" if q < args.alpha else "no")

    out = write_pair_table(args.outdir, args.sample, rows)
    summary, n_sig = write_summary_table(
        args.outdir, args.sample, rows, obs_diffs)
    logger.info(f"Wrote {out} and {summary} ({n_sig} significant pairs)")
    return 0


def enumerate_pairs(
    peaks: List[BedRecord], max_distance: int, max_pairs: int
) -> List[Tuple[int, int]]:
    """Collect peak index pairs on the same chromosome within the gap limit.

    Parameters
    ----------
    peaks : list of BedRecord
        Peaks in file order; pairs are scanned as (i, j) with i < j.
    max_distance : int
        Maximum gap (bp) allowed between the two regions.
    max_pairs : int
        Stop once this many pairs have been collected.

    Returns
    -------
    list of (int, int)
        Peak index pairs, capped at max_pairs.
    """
    pairs = []
    for i, p1 in enumerate(peaks):
        for j in range(i + 1, len(peaks)):
            p2 = peaks[j]
            if p2.chrom != p1.chrom:
                continue
            gap = max(p2.start - p1.end, p1.start - p2.end, 0)
            if gap > max_distance:
                continue
            pairs.append((i, j))
            if len(pairs) >= max_pairs:
                break
        if len(pairs) >= max_pairs:
            break
    return pairs


def collect_region_overlaps(
    fire: Path, msp: Path, nuc: Path, peaks: List[BedRecord]
) -> List:
    """Stream per-peak fire/msp/nuc element overlaps with ChromSweep.

    Parameters
    ----------
    fire, msp, nuc : Path
        Per-fiber element BED paths (optionally gzipped), chromosome-grouped
        and sorted by start within each chromosome.
    peaks : list of BedRecord
        Peak anchors, already read from the peaks BED.

    Returns
    -------
    list
        Per-peak (fire, msp, nuc) overlapping-record triples, index-aligned
        with peaks; peaks the sweep never visits stay None.
    """
    sweep = ChromSweep(
        [str(fire), str(msp), str(nuc)],
        [(p.chrom, p.start, p.end) for p in peaks],
    )
    region_ov: List = [None] * len(peaks)
    for k, (chrom, s, e), ov in sweep.advance():
        region_ov[k] = (ov[0], ov[1], ov[2])
    return region_ov


def _collect_shared_fibers(ov1: Sequence, ov2: Sequence,
                           min_fibers: int
                           ) -> Optional[Tuple[Set[str], Set[str], Set[str]]]:
    """Collect the fibers shared by both regions and their FIRE sets.

    Parameters
    ----------
    ov1, ov2 : sequence
        Per-peak (fire, msp, nuc) overlap triples of the paired regions.
    min_fibers : int
        Pairs with fewer fibers covering both regions are skipped.

    Returns
    -------
    (set, set, set) or None
        Both-covering fibers and the FIRE fibers of each region, or None
        when both-covering fibers fall below min_fibers.
    """
    f_ov1, m_ov1, n_ov1 = ov1
    f_ov2, m_ov2, n_ov2 = ov2
    cov1 = {r.name for r in n_ov1} | {r.name for r in m_ov1}
    cov2 = {r.name for r in n_ov2} | {r.name for r in m_ov2}
    both_cov = cov1 & cov2
    if len(both_cov) < min_fibers:
        return None
    f1 = {r.name for r in f_ov1} & both_cov
    f2 = {r.name for r in f_ov2} & both_cov
    return both_cov, f1, f2


def _test_one_pair(p1: BedRecord, p2: BedRecord, both_cov: Set[str],
                   f1: Set[str], f2: Set[str], fisher_exact: Any) -> Tuple[List, float, float]:
    """Run the 2x2 Fisher test and actual/expected comparison for one pair.
    Parameters
    ----------
    p1, p2 : paired peaks; both_cov, f1, f2 : shared covering fibers and
        per-region FIRE fibers; fisher_exact : the greater-sided test.
    Returns
    -------
    (list, float, float) : output row, one-sided p-value, actual - expected.
    """
    b = len(f1 & f2)
    a1_only = len(f1) - b
    a2_only = len(f2) - b
    n = len(both_cov) - b - a1_only - a2_only
    table = [[b, a1_only], [a2_only, n]]
    try:
        _, p = fisher_exact(table, alternative="greater")
    except ValueError:
        p = 1.0
    actual = safe_div(b, len(both_cov))
    expected = safe_div(len(f1), len(both_cov)) * safe_div(len(f2), len(both_cov))
    row = [
        p1.chrom, f"{p1.start}-{p1.end}", p1.name,
        f"{p2.start}-{p2.end}", p2.name,
        len(both_cov), len(f1), len(f2), b, a1_only, a2_only, n,
        round(actual, 6), round(expected, 6), round(actual - expected, 6),
        p,
    ]
    return row, p, actual - expected


def test_region_pairs(
    peaks: List[BedRecord],
    pairs: Sequence[Tuple[int, int]],
    region_ov: Sequence,
    min_fibers: int,
) -> Tuple[List, List[float], List[float]]:
    """Run the per-pair 2x2 Fisher test and actual/expected comparison.

    Parameters
    ----------
    peaks : list of BedRecord
        Peaks the pair indices refer to.
    pairs : sequence of (int, int)
        Peak index pairs from enumerate_pairs.
    region_ov : sequence
        Per-peak overlap triples from collect_region_overlaps.
    min_fibers : int
        Pairs with fewer fibers covering both regions are skipped.

    Returns
    -------
    rows : list
        One output row per tested pair, before the q-value columns.
    pvals : list of float
        One-sided Fisher p-value per tested pair.
    obs_diffs : list of float
        actual_frac - expected_frac per tested pair.
    """
    from scipy.stats import fisher_exact

    rows = []
    pvals = []
    obs_diffs = []
    for i1, i2 in pairs:
        p1, p2 = peaks[i1], peaks[i2]
        shared = _collect_shared_fibers(region_ov[i1], region_ov[i2], min_fibers)
        if shared is None:
            continue
        both_cov, f1, f2 = shared
        row, p, obs_diff = _test_one_pair(p1, p2, both_cov, f1, f2, fisher_exact)
        obs_diffs.append(obs_diff)
        pvals.append(p)
        rows.append(row)
    return rows, pvals, obs_diffs


def write_pair_table(outdir: Path, sample: str, rows: List) -> Path:
    """Write the per-pair co-actuation TSV.

    Parameters
    ----------
    outdir : Path
        Output directory, created if missing.
    sample : str
        Sample name prefix for the file name.
    rows : list
        Tested pair rows, including the q-value and significance columns.

    Returns
    -------
    Path
        Path of the written pair TSV.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{sample}.coactuation.tsv"
    write_tsv(str(out),
              ["chrom", "site1", "name1", "site2", "name2", "n_covering_fibers",
               "n_fire_site1", "n_fire_site2", "n_both", "n_site1_only",
               "n_site2_only", "n_neither", "actual_frac", "expected_frac",
               "diff", "p_value", "q_value", "significant"], rows)
    return out


def write_summary_table(
    outdir: Path, sample: str, rows: List, obs_diffs: Sequence[float]
) -> Tuple[Path, int]:
    """Write the pair-count and mean-difference summary TSV.

    Parameters
    ----------
    outdir : Path
        Output directory, created if missing.
    sample : str
        Sample name prefix for the file name.
    rows : list
        Tested pair rows, significance flagged at column index 17.
    obs_diffs : sequence of float
        actual_frac - expected_frac per tested pair.

    Returns
    -------
    (Path, int)
        Path of the summary TSV and the number of significant pairs.
    """
    n_sig = sum(1 for r in rows if r[17] == "yes")
    mean_diff = sum(obs_diffs) / len(obs_diffs)
    summary = outdir / f"{sample}.coactuation_summary.tsv"
    write_tsv(str(summary),
              ["metric", "value"],
              [["pairs_tested", len(rows)], ["significant_pairs", n_sig],
               ["mean_actual_minus_expected", round(mean_diff, 6)]])
    return summary, n_sig


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="coactuation.py",
        description="Same-fiber co-actuation analysis of region pairs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-p", "--peaks", type=Path, required=True, help="regions/peaks BED")
    p.add_argument("-f", "--fire", type=Path, required=True,
                   help="per-fiber FIRE BED (from `ft fire --extract`)")
    p.add_argument("-s", "--msp", type=Path, required=True, help="MSP BED12 (.bed.gz)")
    p.add_argument("-u", "--nuc", type=Path, required=True, help="nucleosome BED12 (.bed.gz)")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="output directory")
    p.add_argument("--sample", type=str, default="sample", help="sample name prefix")
    p.add_argument("-d", "--max-distance", type=int, default=50000,
                   help="max gap between paired regions (bp)")
    p.add_argument("-i", "--min-fibers", type=int, default=10,
                   help="min fibers covering both regions")
    p.add_argument("-m", "--max-pairs", type=int, default=200000,
                   help="cap on tested pairs")
    p.add_argument("-a", "--alpha", type=float, default=0.05, help="FDR threshold")
    p.add_argument("-l", "--log", type=Path, default=None, help="log file")
    p.add_argument("-n", "--dry-run", action="store_true", help="only log the plan")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    logger = _get_logger(args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for f in (args.peaks, args.fire, args.msp, args.nuc):
        if not f.exists():
            logger.error(f"input not found: {f}")
            return 1
    if args.dry_run:
        logger.info(f"[DRY-RUN] would test co-actuation pairs -> {args.outdir}")
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
