#!/usr/bin/env python3
"""Centromere/repeat-region focused Fiber-seq and methylation profiles.

For each region class in a region BED (name column, e.g. CDR_core,
alphaSat_HOR, flank_10kb), computes:
  - chromatin accessibility: fraction of region covered by MSPs >= --msp-min-len
    (the >50 bp MSP proportion metric of Nat Genet 2025 [3]), pooled and
    per-fiber mean,
  - mCpG fraction from a modkit pileup bedGraph (recommended, ONT path [3])
    or methylated-CpG mark density from ft extract cpg.bed.gz,
  - rolling binned profiles across region +/- flank for accessibility and
    methylation (e.g. CDR core vs flanking boundaries).

The element BEDs (msp/nuc/cpg) are streamed against the region anchors
(ChromSweep), so peak memory is bounded by the largest region neighborhood
instead of the whole file.

Usage:
    python censat_profile.py --regions censat.bed --msp sample.msp.bed.gz \
        --nuc sample.nuc.bed.gz --pileup sample.modkit.bedGraph \
        -o results/censat --sample sample
"""
from __future__ import annotations

import argparse
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, TYPE_CHECKING

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import (  # noqa: E402
    BedRecord,
    ChromSweep,
    PlotFormat,
    VALID_FORMATS,
    block_signal,
    read_bed,
    safe_div,
    setup_logger,
    write_tsv,
)


if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("CenSatProfile", log_file=str(log_file))
    else:
        lg = setup_logger("CenSatProfile")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()


def iter_bedgraph(path: str) -> "defaultdict[str, List[Tuple[int, int, float]]]":
    """Read a bedGraph grouped per chromosome (expects sorted input)."""
    out: "defaultdict[str, List[Tuple[int, int, float]]]" = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]].append((int(f[1]), int(f[2]), float(f[3])))
    for chrom in out:
        out[chrom].sort()
    return out


def bedgraph_mean(track, chrom: str, start: int, end: int) -> float:
    vals = [v for s, e, v in track.get(chrom, []) if s < end and e > start]
    return float(np.mean(vals)) if vals else float("nan")


def compute_covered_fraction(spans: List[Tuple[int, int]], length: int) -> float:
    """Fraction of *length* covered by the union of *spans*.

    Parameters
    ----------
    spans : list of (int, int)
        Unsorted interval spans of a single fiber; they may overlap.
    length : int
        Region length used as the denominator.

    Returns
    -------
    float
        Union-covered bases divided by *length*.
    """
    spans = sorted(spans)
    cs, ce = spans[0]
    covered = 0
    for s, e in spans[1:]:
        if s <= ce:
            ce = max(ce, e)
        else:
            covered += ce - cs
            cs, ce = s, e
    covered += ce - cs
    return covered / length


def msp_coverage_fraction(msp_ov, chrom: str, core_s: int, core_e: int,
                          msp_min_len: int) -> Tuple[float, float]:
    """(pooled coverage fraction by long MSPs, per-fiber mean coverage fraction).

    Clipping is done against the REGION core itself (not the sweep window):
    a fiber counts through any long MSP block overlapping the core, exactly
    like the whole-file implementation. Per-fiber coverage is computed as an
    interval union (no per-fiber mask arrays), so memory stays O(core) even
    for megabase-scale regions.
    """
    length = max(1, core_e - core_s)
    cover = np.zeros(length, dtype=bool)
    fiber_spans: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for r in msp_ov:
        if r.chrom != chrom:
            continue
        for bs, be in r.blocks:
            if be - bs < msp_min_len:
                continue
            s = bs if bs > core_s else core_s
            e = be if be < core_e else core_e
            if s < e:
                cover[s - core_s:e - core_s] = True
                fiber_spans[r.name].append((s, e))

    pooled = float(np.mean(cover))
    fiber_means = ([compute_covered_fraction(v, length) for v in fiber_spans.values()]
                   if fiber_spans else [0.0])
    return pooled, float(np.mean(fiber_means))


def prepare_region_stream(
    args: argparse.Namespace,
) -> Tuple[List[BedRecord], ChromSweep,
          Optional["defaultdict[str, List[Tuple[int, int, float]]]"], bool]:
    """Load the region BED and build the streaming element sweep.

    Reads the region anchors, assembles the msp/nuc/(cpg) ChromSweep paths
    and loads the optional modkit pileup track.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments (regions, msp, nuc, pileup, cpg, flank).

    Returns
    -------
    tuple
        (regions, sweep, pileup, use_cpg): the region records, the element
        sweep, the bedGraph pileup dict or None, and whether CpG marks
        provide the methylation signal.
    """
    regions = read_bed(str(args.regions))
    paths = [str(args.msp), str(args.nuc)]
    use_cpg = args.pileup is None and args.cpg is not None
    if use_cpg:
        paths.append(str(args.cpg))
    sweep = ChromSweep(
        paths,
        [(r.chrom, max(0, r.start - args.flank), r.end + args.flank)
         for r in regions],
    )
    pileup = iter_bedgraph(str(args.pileup)) if args.pileup else None
    logger.info(f"regions={len(regions)} (streaming msp/nuc/cpg per region) "
                f"pileup={'yes' if pileup else 'no'} cpg={'yes' if use_cpg else 'no'}")
    return regions, sweep, pileup, use_cpg


def compute_region_class_row_values(
    r: BedRecord, ov: List[List[BedRecord]],
    pileup: Optional["defaultdict[str, List[Tuple[int, int, float]]]"],
    use_cpg: bool, args: argparse.Namespace,
) -> Tuple[List, str, int, int, float, float]:
    """Compute the class-summary row values of one region.

    Parameters
    ----------
    r : BedRecord
        Region record; its name column is the region class.
    ov : list of list of BedRecord
        Sweep overlaps per path (msp, nuc, cpg).
    pileup : defaultdict or None
        Per-chromosome bedGraph track when --pileup was given.
    use_cpg : bool
        True when CpG marks (not a pileup) supply the methylation signal.
    args : argparse.Namespace
        Parsed CLI arguments (msp_min_len).

    Returns
    -------
    tuple
        (row, region class, core start, core end, pooled fraction, mCpG value).
    """
    cls = r.name
    pooled, fiber_mean = msp_coverage_fraction(
        ov[0], r.chrom, r.start, r.end, args.msp_min_len)
    core_s, core_e = r.start, r.end
    msp_cov = len({x.name for x in ov[0]
                   if x.start < core_e and x.end > core_s})
    nuc_cov = len({x.name for x in ov[1]
                   if x.start < core_e and x.end > core_s})
    if pileup is not None:
        mcpg = bedgraph_mean(pileup, r.chrom, core_s, core_e)
    elif use_cpg:
        marks = 0
        for x in ov[2]:
            for bs, be in x.blocks:
                if bs < core_e and be > core_s:
                    marks += 1
        mcpg = safe_div(marks, max(1, core_e - core_s)) * 1000.0
    else:
        mcpg = float("nan")
    row = [
        r.chrom, core_s, core_e, cls,
        round(pooled, 6), round(fiber_mean, 6), msp_cov, nuc_cov,
        round(mcpg, 6) if mcpg == mcpg else "NA",
    ]
    return row, cls, core_s, core_e, pooled, mcpg


def compute_region_class_row(
    r: BedRecord,
    ov: List[List[BedRecord]],
    pileup: Optional["defaultdict[str, List[Tuple[int, int, float]]]"],
    use_cpg: bool,
    args: argparse.Namespace,
    class_rows: List[List],
    class_acc: Dict[str, List[float]],
    class_mcpg: Dict[str, List[float]],
) -> Tuple[str, int, int]:
    """Compute one region's class-summary row and accumulate the class means.

    Parameters
    ----------
    r : BedRecord
        Region record; its name column is the region class.
    ov : list of list of BedRecord
        Sweep overlaps per path (msp, nuc, cpg).
    pileup : defaultdict or None
        Per-chromosome bedGraph track when --pileup was given.
    use_cpg : bool
        True when CpG marks (not a pileup) supply the methylation signal.
    args : argparse.Namespace
        Parsed CLI arguments (msp_min_len).
    class_rows : list
        Region row list, appended in place.
    class_acc, class_mcpg : dict
        Per-class accumulator dicts, updated in place.

    Returns
    -------
    tuple
        (region class, core start, core end) consumed by the profile stage.
    """
    row, cls, core_s, core_e, pooled, mcpg = compute_region_class_row_values(
        r, ov, pileup, use_cpg, args)
    class_rows.append(row)
    class_acc[cls].append(pooled)
    if mcpg == mcpg:
        class_mcpg[cls].append(mcpg)
    return cls, core_s, core_e


def compute_profile_bin_row(
    b: int, r: BedRecord, cls: str,
    core_s: int, core_e: int, ws: int, we: int,
    acc_sig: np.ndarray, meth_sig: Optional[np.ndarray],
    pileup: Optional["defaultdict[str, List[Tuple[int, int, float]]]"],
    args: argparse.Namespace,
) -> List:
    """Compute the accessibility/methylation profile row of one bin.

    Parameters
    ----------
    b : int
        Zero-based bin index inside the flanked window.
    r : BedRecord
        Region record (chromosome used for the pileup lookup).
    cls : str
        Region class label.
    core_s, core_e : int
        Region core coordinates.
    ws, we : int
        Flanked profile window start/end.
    acc_sig : numpy.ndarray
        Per-base MSP accessibility signal over the window.
    meth_sig : numpy.ndarray or None
        Per-base CpG mark signal over the window, or None.
    pileup : defaultdict or None
        Per-chromosome bedGraph track when --pileup was given.
    args : argparse.Namespace
        Parsed CLI arguments (bin).

    Returns
    -------
    list
        Profile row (class, start, end, position, accessibility, mCpG).
    """
    s0, e0 = b * args.bin, min((b + 1) * args.bin, we - ws)
    acc_bin = float(np.mean(acc_sig[s0:e0])) if e0 > s0 else float("nan")
    pos = ws + (s0 + e0) // 2 - (core_s + core_e) // 2
    if pileup is not None:
        meth_bin = bedgraph_mean(pileup, r.chrom, ws + s0, ws + e0)
    elif meth_sig is not None:
        meth_bin = float(np.sum(meth_sig[s0:e0])) / max(1, e0 - s0) * 1000.0
    else:
        meth_bin = float("nan")
    return [cls, core_s, core_e, pos, round(acc_bin, 6),
            round(meth_bin, 6) if meth_bin == meth_bin else "NA"]


def compute_region_profile_rows(
    r: BedRecord,
    cls: str,
    core_s: int,
    core_e: int,
    ov: List[List[BedRecord]],
    pileup: Optional["defaultdict[str, List[Tuple[int, int, float]]]"],
    use_cpg: bool,
    args: argparse.Namespace,
    prof_rows: List[List],
) -> None:
    """Append the binned accessibility/methylation profile rows of one region.

    Parameters
    ----------
    r : BedRecord
        Region record; start/end define the flanked profile window.
    cls : str
        Region class label.
    core_s, core_e : int
        Region core coordinates.
    ov : list of list of BedRecord
        Sweep overlaps per path (msp, nuc, cpg).
    pileup : defaultdict or None
        Per-chromosome bedGraph track when --pileup was given.
    use_cpg : bool
        True when CpG marks supply the methylation signal.
    args : argparse.Namespace
        Parsed CLI arguments (flank, bin).
    prof_rows : list
        Profile row list, appended in place.

    Returns
    -------
    None
    """
    ws, we = r.start - args.flank, r.end + args.flank
    acc_sig = block_signal(ov[0], r.chrom, ws, we, uniq_fibers=True)
    meth_sig = (block_signal(ov[2], r.chrom, ws, we, uniq_fibers=False)
                if use_cpg else None)
    nbins = max(1, (we - ws) // args.bin)
    for b in range(nbins):
        prof_rows.append(compute_profile_bin_row(
            b, r, cls, core_s, core_e, ws, we,
            acc_sig, meth_sig, pileup, args))


def write_profile_tables(
    args: argparse.Namespace,
    class_rows: List[List],
    class_acc: Dict[str, List[float]],
    class_mcpg: Dict[str, List[float]],
    prof_rows: List[List],
) -> None:
    """Write the region, class-summary and profile TSV tables.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments (outdir, sample).
    class_rows, prof_rows : list
        Row lists produced by the compute stage.
    class_acc, class_mcpg : dict
        Per-class accumulator dicts feeding the summary table.

    Returns
    -------
    None
    """
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / f"{args.sample}.censat_regions.tsv"),
              ["chrom", "start", "end", "region_class", "msp_pooled_frac",
               "msp_fiber_mean_frac", "n_msp_fibers", "n_nuc_fibers", "mcpg"],
              class_rows)

    summary_rows = []
    for cls in sorted(class_acc):
        acc = class_acc[cls]
        mc = class_mcpg.get(cls, [])
        summary_rows.append([
            cls, len(acc), round(float(np.mean(acc)), 6),
            round(float(np.mean(mc)), 6) if mc else "NA",
        ])
    write_tsv(str(args.outdir / f"{args.sample}.censat_class_summary.tsv"),
              ["region_class", "n_regions", "mean_msp_frac", "mean_mcpg"],
              summary_rows)

    write_tsv(str(args.outdir / f"{args.sample}.censat_profile.tsv"),
              ["region_class", "region_start", "region_end", "position",
               "accessibility", "mcpg"], prof_rows)


def run(args: argparse.Namespace) -> int:
    regions, sweep, pileup, use_cpg = prepare_region_stream(args)
    class_rows = []
    prof_rows = []
    class_acc: Dict[str, List[float]] = defaultdict(list)
    class_mcpg: Dict[str, List[float]] = defaultdict(list)
    for k, (chrom, ws, we), ov in sweep.advance():
        r = regions[k]
        cls, core_s, core_e = compute_region_class_row(
            r, ov, pileup, use_cpg, args, class_rows, class_acc, class_mcpg)
        compute_region_profile_rows(
            r, cls, core_s, core_e, ov, pileup, use_cpg, args, prof_rows)
    if not class_rows:
        logger.error("no regions analyzed")
        return 1
    write_profile_tables(args, class_rows, class_acc, class_mcpg, prof_rows)
    _plot(args, prof_rows,
          image_formats=args.formats if args.formats else ["pdf"],
          dpi=args.dpi)
    logger.info(f"Wrote censat tables and plot to {args.outdir}")
    return 0


def validate_image_formats(
    image_formats: Optional[List[PlotFormat]],
) -> List[PlotFormat]:
    """Validate the requested image formats, defaulting to ``["pdf"]``.

    Parameters
    ----------
    image_formats : list of str or None
        Requested formats; None falls back to ``["pdf"]``.

    Returns
    -------
    list of str
        The validated format list.

    Raises
    ------
    ValueError
        If a requested format is not a supported image format.
    """
    if image_formats is None:
        image_formats = ["pdf"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")
    return image_formats


def layout_profile_figure() -> Tuple[Figure, Axes]:
    """Import matplotlib with the Agg backend and create the profile axes.

    Returns
    -------
    tuple
        (figure, axes) of the single accessibility profile panel.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4.5))
    return fig, ax


def draw_profile_curves(ax: Axes, prof_rows: List[List]) -> None:
    """Draw the mean accessibility curve of every region class.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes of the profile panel.
    prof_rows : list
        Precomputed profile rows (class, start, end, position, acc, mcpg).

    Returns
    -------
    None
    """
    by_class: Dict[str, Dict[int, List[float]]] = defaultdict(lambda: defaultdict(list))
    for cls, _, _, pos, acc, _ in prof_rows:
        by_class[cls][pos].append(acc)
    for cls, posmap in by_class.items():
        xs = sorted(posmap)
        ys = [float(np.nanmean(posmap[x])) for x in xs]
        ax.plot(xs, ys, label=cls)


def annotate_profile_axes(ax: Axes, args: argparse.Namespace) -> None:
    """Add the region-center reference line, axis labels, title and legend.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Drawn axes to annotate.
    args : argparse.Namespace
        Parsed CLI arguments (sample name for the title).

    Returns
    -------
    None
    """
    ax.axvline(0, ls="--", lw=0.8, color="grey")
    ax.set_xlabel("position relative to region center (bp)")
    ax.set_ylabel("accessibility (MSP fiber fraction)")
    ax.set_title(f"{args.sample} region-class accessibility profile")
    ax.legend(frameon=False, fontsize=7)


def save_profile_figure(
    fig: Figure,
    args: argparse.Namespace,
    image_formats: List[PlotFormat],
    dpi: int,
) -> None:
    """Tighten the layout, save the figure in every format and close it.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to save.
    args : argparse.Namespace
        Parsed CLI arguments (outdir and sample form the file basename).
    image_formats : list of str
        Validated output formats.
    dpi : int
        Resolution for raster formats.

    Returns
    -------
    None
    """
    import matplotlib.pyplot as plt
    fig.tight_layout()
    out_base = args.outdir / f"{args.sample}.censat_profile"
    for fmt in image_formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Saved {out_path}")
    plt.close(fig)


def _plot(args, prof_rows,
          image_formats: Optional[List[PlotFormat]] = None,
          dpi: int = 300) -> None:
    """Save the region-class accessibility profile figure.

    image_formats : List[str], optional
        Save formats. Default ``["pdf"]``.
    """
    image_formats = validate_image_formats(image_formats)
    fig, ax = layout_profile_figure()
    draw_profile_curves(ax, prof_rows)
    annotate_profile_axes(ax, args)
    save_profile_figure(fig, args, image_formats, dpi)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="censat_profile.py",
        description="Centromere/repeat-region accessibility and methylation profiles.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-r", "--regions", type=Path, required=True,
                   help="region BED (name column = region class)")
    p.add_argument("-s", "--msp", type=Path, required=True, help="MSP BED12 (.bed.gz)")
    p.add_argument("-u", "--nuc", type=Path, required=True, help="nucleosome BED12 (.bed.gz)")
    p.add_argument("-p", "--pileup", type=Path, default=None,
                   help="modkit pileup bedGraph (mCpG/CpG per position)")
    p.add_argument("-c", "--cpg", type=Path, default=None,
                   help="methylated CpG marks BED12 (.bed.gz) if no pileup")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="output directory")
    p.add_argument("--sample", type=str, default="sample", help="sample name prefix")
    p.add_argument("-m", "--msp-min-len", type=int, default=50,
                   help="min MSP length to count as accessible [3]")
    p.add_argument("-f", "--flank", type=int, default=10000,
                   help="profile flank around region (bp)")
    p.add_argument("-b", "--bin", type=int, default=500, help="profile bin size (bp)")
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
    for f in filter(None, [args.regions, args.msp, args.nuc, args.pileup, args.cpg]):
        if not Path(f).exists():
            logger.error(f"input not found: {f}")
            return 1
    if args.pileup is None and args.cpg is None:
        logger.warning("no --pileup/--cpg given; methylation columns will be NA")
    if args.dry_run:
        logger.info(f"[DRY-RUN] would profile {args.regions} -> {args.outdir}")
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
