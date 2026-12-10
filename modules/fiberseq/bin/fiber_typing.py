#!/usr/bin/env python3
"""Single-molecule nucleosome fiber typing: autocorrelogram + Leiden clustering.

Implements the fiber-type analysis of Zhang et al. 2026 (bioRxiv
10.64898/2026.06.02.729033, LASSI/spacing) and Ostrowski et al. 2025
(Cell 10.1016/j.cell.2024.10.039, RASAM): for each fiber the
nucleosome-occupancy autocorrelogram over its leading window is computed,
fibers are embedded (PCA -> kNN correlation graph -> Leiden), and each
cluster is summarized by its mean autocorrelogram, a nucleosome repeat
length (NRL) estimate and a regular/irregular (IR) flag.

Input is the fibertools nucleosome BED12 channel (one row per fiber, one
block per nucleosome call). First and last BED12 blocks are fibertools
sentinels and are dropped uniformly.

Usage:
    python fiber_typing.py --nuc sample.nuc.bed.gz --outdir out/ \
        --sample s1 --window 1000 --max-lag 300 --resolution 0.4
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import (  # noqa: E402
    PlotFormat,
    VALID_FORMATS,
    iter_bed12_blocks,
    setup_logger,
    write_tsv,
)


def fiber_autocorr(blocks: Sequence[Tuple[int, int]], window: int,
                   max_lag: int) -> Optional[np.ndarray]:
    """Nucleosome-occupancy autocorrelogram over the fiber's leading window.

    Returns ACF values at lags 1..max_lag (normalized by lag-0), or None when
    the fiber has fewer than 3 usable nucleosomes inside the window.
    """
    w_start = min(b[0] for b in blocks)
    w_end = w_start + window
    occ = np.zeros(window, dtype=np.int8)
    n_nuc = 0
    for bs, be in blocks:
        s = max(bs, w_start) - w_start
        e = min(be, w_end) - w_start
        if e > s:
            occ[s:e] = 1
            n_nuc += 1
    if n_nuc < 3:
        return None
    full = np.correlate(occ.astype(np.float64), occ.astype(np.float64), "full")
    acf = full[len(full) // 2:]  # lags 0..window-1
    if acf[0] <= 0:
        return None
    return (acf / acf[0])[1:max_lag + 1]


def collect_acfs(nuc_path: str, window: int, max_lag: int,
                 min_nuc: int) -> Tuple[np.ndarray, List[str], List[int]]:
    """Per-fiber ACF feature matrix over all fibers in the BED12 channel."""
    feats: List[np.ndarray] = []
    names: List[str] = []
    nucs: List[int] = []
    for r in iter_bed12_blocks(nuc_path):
        blocks = [b for b in r.blocks if b[1] - b[0] >= 20]
        if len(blocks) < min_nuc:
            continue
        acf = fiber_autocorr(blocks, window, max_lag)
        if acf is None:
            continue
        feats.append(acf)
        names.append(r.name)
        nucs.append(len(blocks))
    if not feats:
        return np.zeros((0, max_lag)), [], []
    return np.vstack(feats), names, nucs


def leiden_types(X: np.ndarray, resolution: float, seed: int,
                 n_neighbors: int, n_pcs: int) -> List[str]:
    """PCA -> correlation kNN graph -> Leiden labels (scanpy)."""
    import scanpy as sc
    import anndata as ad
    np.random.seed(seed)
    adata = ad.AnnData(X.astype(np.float32))
    n_comp = int(min(n_pcs, X.shape[1], max(1, X.shape[0] - 1)))
    sc.pp.pca(adata, n_comps=n_comp, svd_solver="arpack", random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=int(min(n_neighbors, X.shape[0] - 1)),
                    metric="correlation", random_state=seed)
    try:
        sc.tl.leiden(adata, resolution=resolution, random_state=seed,
                     flavor="leidenalg", directed=False)
    except TypeError:
        sc.tl.leiden(adata, resolution=resolution, random_state=seed)
    return [str(x) for x in adata.obs["leiden"]]


def filter_small_clusters(labels: List[str], max_removed_frac: float
                          ) -> Tuple[List[str], List[str]]:
    """Drop the least-abundant clusters whose cumulative share is <= the cap.

    Zhang et al./Ostrowski et al. remove clusters that collectively sum to
    the lowest 10% of the dataset; fibers in dropped clusters are excluded.
    """
    counts: Dict[str, int] = {}
    for lab in labels:
        counts[lab] = counts.get(lab, 0) + 1
    total = len(labels)
    kept = set(counts)
    cum = 0.0
    for lab, c in sorted(counts.items(), key=lambda kv: kv[1]):
        if cum + c / total <= max_removed_frac:
            cum += c / total
            kept.discard(lab)
        else:
            break
    return [lab for lab in labels if lab in kept], sorted(kept)


def type_nrl(mean_acf: np.ndarray, lags: np.ndarray, min_nrl: int,
             max_nrl: int, ir_prominence: float) -> Tuple[int, float, bool]:
    """NRL estimate + prominence-based regular/irregular flag for one type."""
    band = (lags >= min_nrl) & (lags <= max_nrl)
    if not np.any(band):
        return 0, 0.0, True
    idx = np.where(band)[0]
    sub = mean_acf[idx]
    peak_i = int(idx[int(np.argmax(sub))])
    base_band = lags >= max(1, min_nrl // 2)
    base = float(np.median(mean_acf[base_band]))
    prominence = float(np.max(sub) - base)
    return int(lags[peak_i]), prominence, prominence < ir_prominence


def run(args: argparse.Namespace, logger) -> int:
    X, names, nucs = collect_acfs(str(args.nuc), args.window, args.max_lag,
                                  args.min_nuc)
    if not check_min_fibers(X, args, logger):
        return 1
    clustered = cluster_fibers(X, args, logger)
    if clustered is None:
        return 1
    labels_all, kept = clustered
    lags, rows_assign, rows_summary, profiles = build_typing_tables(
        X, names, nucs, labels_all, kept, args)
    write_typing_tables(args, lags, rows_assign, rows_summary, profiles,
                        kept)
    _plot_types(args, lags, profiles, rows_summary, logger,
                args.format, args.dpi)
    logger.info(f"wrote fiber typing tables + figure for {args.sample}")
    return 0


def check_min_fibers(X: np.ndarray, args: argparse.Namespace,
                     logger: logging.Logger) -> bool:
    """Check that enough fibers survived ACF collection, then log the count.

    params: X: per-fiber ACF feature matrix.
            args: parsed CLI arguments (min_nuc, min_fibers, max_lag).
            logger: logger reporting the abort reason or the fiber count.
    returns: True when typing may proceed, False when below min_fibers.
    """
    if X.shape[0] < args.min_fibers:
        logger.error(
            f"only {X.shape[0]} fibers with >= {args.min_nuc} nucleosomes "
            f"passed (min_fibers={args.min_fibers}); nothing to type")
        return False
    logger.info(f"fibers={X.shape[0]} max_lag={args.max_lag}")
    return True


def cluster_fibers(X: np.ndarray, args: argparse.Namespace,
                   logger: logging.Logger
                   ) -> Optional[Tuple[List[str], List[str]]]:
    """Leiden-label the fibers and drop the low-abundance clusters.

    params: X: per-fiber ACF feature matrix.
            args: parsed CLI arguments (resolution, seed, n_neighbors,
                  n_pcs, max_removed_frac).
            logger: logger reporting the kept clusters or the abort reason.
    returns: (all fiber labels, kept cluster ids), or None when every cluster
             was removed by the low-abundance filter.
    """
    labels_all = leiden_types(X, args.resolution, args.seed, args.n_neighbors,
                              args.n_pcs)
    labels, kept = filter_small_clusters(labels_all, args.max_removed_frac)
    if not kept:
        logger.error("all clusters removed by the low-abundance filter")
        return None
    logger.info(f"types kept after filter: {kept}")
    return labels_all, kept


def build_typing_tables(X: np.ndarray, names: List[str], nucs: List[int],
                        labels_all: List[str], kept: List[str],
                        args: argparse.Namespace
                        ) -> Tuple[np.ndarray, List[list], List[list],
                                   Dict[str, List[float]]]:
    """Build the fiber assignment rows, per-type profiles and summary rows.

    params: X: per-fiber ACF feature matrix.
            names: fiber names aligned with the rows of X.
            nucs: nucleosome counts aligned with the rows of X.
            labels_all: Leiden label per fiber.
            kept: cluster ids that survived the low-abundance filter.
            args: parsed CLI arguments (sample, max_lag, min_nrl, max_nrl,
                  ir_prominence).
    returns: (lags, assignment rows, summary rows, mean ACF profiles).
    """
    lags = np.arange(1, args.max_lag + 1)
    keep_idx = [i for i, lab in enumerate(labels_all) if lab in set(kept)]
    rows_assign = [[args.sample, names[i], nucs[i], labels_all[i]]
                   for i in keep_idx]
    Xk = X[keep_idx]
    labels_k = [labels_all[i] for i in keep_idx]
    lab_arr = np.array(labels_k)
    profiles: Dict[str, List[float]] = {}
    for lab in kept:
        profiles[lab] = Xk[lab_arr == lab].mean(axis=0).tolist()

    rows_summary = summarize_types(profiles, lab_arr, labels_k, kept, lags,
                                   args)
    return lags, rows_assign, rows_summary, profiles


def summarize_types(profiles: Dict[str, List[float]], lab_arr: np.ndarray,
                    labels_k: List[str], kept: List[str], lags: np.ndarray,
                    args: argparse.Namespace) -> List[list]:
    """Summarize each kept type: fiber count, fraction, NRL and IR flag.

    params: profiles: per-type mean ACF values keyed by type id.
            lab_arr: kept fiber labels aligned with labels_k.
            labels_k: kept fiber labels in fiber order.
            kept: cluster ids in output order.
            lags: ACF lag values searched for the NRL peak.
            args: parsed CLI arguments (sample, min_nrl, max_nrl,
                  ir_prominence).
    returns: one summary row per kept fiber type.
    """
    rows_summary = []
    for lab in kept:
        mask = lab_arr == lab
        nrl, prom, ir = type_nrl(
            np.array(profiles[lab]), lags, args.min_nrl, args.max_nrl,
            args.ir_prominence)
        rows_summary.append([args.sample, lab, int(mask.sum()),
                             round(float(mask.sum()) / len(labels_k), 6),
                             nrl, round(prom, 6), "IR" if ir else "regular"])
    return rows_summary


def write_typing_tables(args: argparse.Namespace, lags: np.ndarray,
                        rows_assign: List[list], rows_summary: List[list],
                        profiles: Dict[str, List[float]],
                        kept: List[str]) -> None:
    """Write the fiber assignment, type summary and profile TSV tables.

    params: args: parsed CLI arguments (outdir, sample).
            lags: ACF lag values written to the profile table.
            rows_assign: one row per typed fiber.
            rows_summary: one row per kept fiber type.
            profiles: per-type mean ACF values keyed by type id.
            kept: cluster ids in output order.
    returns: None.
    """
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / f"{args.sample}.fiber_types.tsv"),
              ["sample", "fiber", "n_nucleosomes", "fiber_type"],
              rows_assign)
    write_tsv(str(args.outdir / f"{args.sample}.fiber_type_summary.tsv"),
              ["sample", "fiber_type", "n_fibers", "fraction", "nrl_est",
               "acf_peak_prominence", "regularity"],
              rows_summary)
    prof_rows = [[int(lag)] + [round(profiles[lab][i], 6) for lab in kept]
                 for i, lag in enumerate(lags)]
    write_tsv(str(args.outdir / f"{args.sample}.fiber_type_profiles.tsv"),
              ["lag"] + [f"type_{lab}" for lab in kept], prof_rows)


def _plot_types(args: argparse.Namespace, lags: np.ndarray,
                profiles: Dict[str, List[float]],
                rows_summary: Sequence[Sequence], logger,
                image_formats: Optional[List[PlotFormat]] = None,
                dpi: int = 300) -> None:
    """Mean-ACF curves per type + per-sample proportion bar.

    image_formats : List[str], optional
        Save formats (repeatable --format). No figure is drawn when empty
        or None.
    """
    if not image_formats:
        return
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labs = sorted(profiles)
    fig, axes, colors = _layout_types_figure(plt, labs)
    _draw_types_acf(args, axes[0], lags, profiles, rows_summary, labs, colors)
    _draw_types_fraction(axes[1], labs, colors, rows_summary)
    _annotate_types_axes(axes, labs)
    fig.tight_layout()
    _save_types_figure(fig, args, image_formats, dpi, logger)
    plt.close(fig)


def _layout_types_figure(plt: Any, labs: List[str]
                         ) -> Tuple[Any, Any, np.ndarray]:
    """Create the two-panel fiber typing figure and its tab10 colors.

    params: plt: matplotlib.pyplot module with the Agg backend active.
            labs: sorted type ids fixing the palette size.
    returns: (fig, axes, colors) figure, its two axes and the color palette.
    """
    fig, axes = plt.subplots(1, 2, figsize=(10, 4),
                             gridspec_kw={"width_ratios": [3, 1]})
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(labs), 2)))
    return fig, axes, colors


def _draw_types_acf(args: argparse.Namespace, ax: Any, lags: np.ndarray,
                    profiles: Dict[str, List[float]],
                    rows_summary: Sequence[Sequence], labs: List[str],
                    colors: np.ndarray) -> None:
    """Draw the mean-ACF curve and the NRL marker of every fiber type.

    params: args: parsed CLI arguments (max_lag bounds the NRL marker).
            ax: left panel axes.
            lags: ACF lag values on the x axis.
            profiles: per-type mean ACF values keyed by type id.
            rows_summary: per-type summary rows supplying the NRL estimate.
            labs: sorted type ids to draw.
            colors: tab10 palette aligned with labs.
    returns: None.
    """
    for lab, col in zip(labs, colors[:len(labs)]):
        ax.plot(lags, profiles[lab], color=col, lw=1.0, label=f"type {lab}")
        nrl = next((r[4] for r in rows_summary if r[1] == lab), None)
        if nrl and 1 <= nrl <= args.max_lag:
            ax.axvline(nrl, color=col, lw=0.5, alpha=0.5)


def _draw_types_fraction(ax: Any, labs: List[str], colors: np.ndarray,
                         rows_summary: Sequence[Sequence]) -> None:
    """Draw the per-type fiber fraction bars on the right panel.

    params: ax: right panel axes.
            labs: sorted type ids defining the bar positions.
            colors: tab10 palette aligned with labs.
            rows_summary: per-type summary rows supplying the fractions.
    returns: None.
    """
    fracs = [r[3] for r in rows_summary]
    ax.bar(range(len(labs)), fracs, color=colors[:len(labs)])


def _annotate_types_axes(axes: Any, labs: List[str]) -> None:
    """Set the axis labels, legend and type ticks of both panels.

    params: axes: the two panel axes.
            labs: sorted type ids used as tick labels.
    returns: None.
    """
    axes[0].set_xlabel("lag (bp)")
    axes[0].set_ylabel("mean autocorrelation")
    axes[0].legend(fontsize=6, frameon=False)
    axes[1].set_xticks(range(len(labs)))
    axes[1].set_xticklabels(labs, fontsize=7)
    axes[1].set_ylabel("fiber fraction")


def _save_types_figure(fig: Any, args: argparse.Namespace,
                       image_formats: List[PlotFormat], dpi: int,
                       logger: logging.Logger) -> None:
    """Save the fiber typing figure in every requested image format.

    params: fig: matplotlib figure to save.
            args: parsed CLI arguments (outdir, sample name the file stem).
            image_formats: image formats to write.
            dpi: figure dpi passed to savefig.
            logger: logger reporting each written figure path.
    returns: None.
    """
    for fmt in image_formats:
        out = args.outdir / f"{args.sample}.fiber_types.{fmt}"
        fig.savefig(out, dpi=dpi)
        logger.info(f"wrote {out}")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="fiber_typing.py",
        description="Single-molecule nucleosome fiber typing "
                    "(autocorrelogram + Leiden).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-n", "--nuc", type=Path, required=True,
                   help="nucleosome BED12 channel (.bed.gz)")
    p.add_argument("-o", "--outdir", type=Path, required=True,
                   help="output directory")
    p.add_argument("--sample", type=str, default="sample",
                   help="sample name prefix")
    p.add_argument("-w", "--window", type=int, default=1000,
                   help="leading fiber window for the ACF (bp)")
    p.add_argument("-L", "--max-lag", type=int, default=300,
                   help="maximum ACF lag kept (bp)")
    p.add_argument("-m", "--min-nuc", type=int, default=6,
                   help="minimum nucleosomes inside the window")
    p.add_argument("-f", "--min-fibers", type=int, default=200,
                   help="minimum typed fibers to run")
    p.add_argument("-r", "--resolution", type=float, default=0.4,
                   help="Leiden resolution (paper: 0.4 RASAM)")
    p.add_argument("--n-neighbors", type=int, default=15,
                   help="kNN graph neighbors (correlation metric)")
    p.add_argument("--n-pcs", type=int, default=20, help="PCA components")
    p.add_argument("--max-removed-frac", type=float, default=0.10,
                   help="cumulative low-abundance cluster removal cap")
    p.add_argument("--min-nrl", type=int, default=140,
                   help="NRL search band lower bound (bp)")
    p.add_argument("--max-nrl", type=int, default=240,
                   help="NRL search band upper bound (bp)")
    p.add_argument("--ir-prominence", type=float, default=0.05,
                   help="ACF peak prominence below this flags IR")
    p.add_argument("--seed", type=int, default=0, help="random seed")
    p.add_argument("--format", action="append", default=None,
                   help="figure format, repeatable (png/pdf/svg/...)")
    p.add_argument("--dpi", type=int, default=300, help="raster dpi")
    p.add_argument("-l", "--log", type=Path, default=None, help="log file")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("FiberTyping",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if not Path(args.nuc).exists():
        logger.error(f"input not found: {args.nuc}")
        return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
