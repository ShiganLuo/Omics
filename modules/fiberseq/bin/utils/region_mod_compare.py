#!/usr/bin/env python3
"""Group comparison of per-region Fiber-seq modification metrics.

Joins per-sample region quant tables (quant_matrix.py) and per-region
accessibility/mCpG tables (censat_profile.py) across two sample groups, and
writes per-region and per-region-class difference tables plus deliverable
figures:

  region_diff.tsv    per region: both groups' values, diff (g2-g1), log2fc
  class_diff.tsv     per class x metric: mean/sd per group, diff, log2fc,
                     paired Wilcoxon p over regions (region-level consistency,
                     NOT biological replication)
  fig_class_metrics  grouped bars per class with per-region points
  fig_region_scatter g1 vs g2 per region, colored by class
  fig_profiles_*     class-averaged accessibility / mCpG profiles per group

Usage:
    python region_mod_compare.py --meta meta.tsv \
        --quant S1=path/S1.region_quant.tsv --quant S2=path/S2.region_quant.tsv \
        --regions-tsv S1=path/S1.censat_regions.tsv ... \
        --profile-tsv S1=path/S1.censat_profile.tsv ... \
        --g1 youth --g2 aged -o compare/
"""
from __future__ import annotations

import argparse
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent.parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import PlotFormat, VALID_FORMATS, setup_logger  # noqa: E402


METRICS = [
    ("m6a_per_fiber", "m6A per fiber"),
    ("percent_accessible", "accessibility (MSP fiber fraction)"),
    ("nuc_occupancy", "nucleosome occupancy (fiber fraction)"),
    ("fire_frac", "FIRE fiber fraction"),
    ("mcpg", "mCpG marks per kb"),
    ("msp_pooled_frac", "MSP pooled coverage fraction"),
]
EPS = 1e-6
GROUP_COLORS = {"g1": "#4C72B0", "g2": "#DD8452"}


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("RegionModCompare", log_file=str(log_file))
    else:
        lg = setup_logger("RegionModCompare")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()


def read_tsv(path: Path) -> Tuple[List[str], List[List[str]]]:
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    return header, rows


def to_float(s: str) -> float:
    try:
        return float(s)
    except ValueError:
        return float("nan")


def parse_pairs(specs: Sequence[str]) -> Dict[str, Path]:
    out: Dict[str, Path] = {}
    for spec in specs:
        sample, _, path = spec.partition("=")
        out[sample] = Path(path)
    return out


def load_meta(path: Path) -> Dict[str, str]:
    meta: Dict[str, str] = {}
    header, rows = read_tsv(path)
    isample = header.index("sample_id")
    igroup = header.index("group")
    for r in rows:
        meta[r[isample]] = r[igroup]
    return meta


def region_key(f: Sequence[str]) -> Tuple[str, str, str, str]:
    return f[0], f[1], f[2], f[3]


def load_quant(path: Path) -> Dict[Tuple, Dict[str, float]]:
    header, rows = read_tsv(path)
    out = {}
    for r in rows:
        out[region_key(r)] = {
            "m6a_per_fiber": to_float(r[header.index("m6a_per_fiber")]),
            "percent_accessible": to_float(r[header.index("percent_accessible")]),
            "nuc_occupancy": to_float(r[header.index("nuc_occupancy")]),
            "fire_frac": to_float(r[header.index("fire_frac")]),
        }
    return out


def load_censat_regions(path: Path) -> Dict[Tuple, Dict[str, float]]:
    header, rows = read_tsv(path)
    out = {}
    for r in rows:
        out[region_key(r)] = {
            "mcpg": to_float(r[header.index("mcpg")]),
            "msp_pooled_frac": to_float(r[header.index("msp_pooled_frac")]),
        }
    return out


def load_profiles(path: Path
                  ) -> Dict[str, Dict[int, List[Tuple[float, float]]]]:
    """class -> position -> [(accessibility, mcpg), ...] per region bin."""
    header, rows = read_tsv(path)
    out: Dict[str, Dict[int, List[Tuple[float, float]]]] = defaultdict(
        lambda: defaultdict(list))
    for r in rows:
        out[r[0]][int(r[3])].append((to_float(r[4]), to_float(r[5])))
    return out


def wilcoxon_paired(vals1: "np.ndarray", vals2: "np.ndarray") -> float:
    from scipy.stats import wilcoxon
    diffs = np.array(vals2) - np.array(vals1)
    diffs = diffs[np.isfinite(diffs)]
    if len(diffs) < 2 or np.all(diffs == 0):
        return float("nan")
    try:
        return float(wilcoxon(diffs).pvalue)
    except ValueError:
        return float("nan")


def collect_region_keys(quant: Dict[str, Dict], censat: Dict[str, Dict]
                        ) -> List[Tuple]:
    """Collect the unique region keys of all quant and censat tables.

    Params:
        quant, censat : per-sample region key to metric mapping tables.
    Returns:
        Region keys in first-seen order, sorted by chromosome, start, end and
        region class.
    """
    keys: List[Tuple] = []
    seen = set()
    for table in list(quant.values()) + list(censat.values()):
        for k in table:
            if k not in seen:
                seen.add(k)
                keys.append(k)
    keys.sort(key=lambda k: (k[0], int(k[1]), int(k[2]), k[3]))
    return keys


def group_value(tables: Dict[str, Dict], samples_by_group: Dict[str, List[str]],
                group: str, k: Tuple, metric: str) -> float:
    """Mean of one metric over the group samples that hold the region.

    Params:
        tables : per-sample region key to metric mapping.
        samples_by_group : group label to sample id list.
        group : group label.
        k : region key.
        metric : metric column name.
    Returns:
        Group mean over finite values, or NaN when no sample has the region.
    """
    vals = [tables[s][k][metric] for s in samples_by_group[group]
            if s in tables and k in tables[s]]
    vals = [v for v in vals if np.isfinite(v)]
    return float(np.mean(vals)) if vals else float("nan")


def compute_region_rows(keys: List[Tuple], quant: Dict[str, Dict],
                        censat: Dict[str, Dict], g1: str, g2: str,
                        samples_by_group: Dict[str, List[str]]
                        ) -> Tuple[List, Dict[Tuple[str, str], Dict[str, List]]]:
    """Aggregate per-region group values, diffs and log2fc for every metric.

    Params:
        keys : sorted region keys.
        quant, censat : per-sample metric tables.
        g1, g2 : group labels.
        samples_by_group : group label to sample id list.
    Returns:
        (region_rows, per_class_metric): per-region row lists and the group
        value lists per (region class, metric) used by class_diff.tsv and the
        figures.
    """
    region_rows = []
    per_class_metric: Dict[Tuple[str, str], Dict[str, List]] = defaultdict(
        lambda: {"g1": [], "g2": []})
    for k in keys:
        chrom, start, end, cls = k
        row = [chrom, start, end, cls]
        for metric, _ in METRICS:
            fam = quant if metric in ("m6a_per_fiber", "percent_accessible",
                                      "nuc_occupancy", "fire_frac") else censat
            v1 = group_value(fam, samples_by_group, g1, k, metric)
            v2 = group_value(fam, samples_by_group, g2, k, metric)
            row += [v1, v2, v2 - v1,
                    float(np.log2((v2 + EPS) / (v1 + EPS)))
                    if np.isfinite(v1) and np.isfinite(v2) else float("nan")]
            per_class_metric[(cls, metric)]["g1"].append(v1)
            per_class_metric[(cls, metric)]["g2"].append(v2)
        region_rows.append(row)
    return region_rows, per_class_metric


def write_region_diff(region_rows: List, g1: str, g2: str,
                      outdir: Path) -> None:
    """Write region_diff.tsv with per-region group values, diff and log2fc.

    Params:
        region_rows : per-region row lists.
        g1, g2 : group labels.
        outdir : output directory.
    Returns:
        None.
    """
    header = ["chrom", "start", "end", "region_class"]
    for metric, _ in METRICS:
        header += [f"{metric}_{g1}", f"{metric}_{g2}",
                   f"{metric}_diff", f"{metric}_log2fc"]
    out1 = outdir / "region_diff.tsv"
    with open(out1, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in region_rows:
            fh.write("\t".join(
                x if isinstance(x, str) else f"{x:.6g}" for x in row) + "\n")
    logger.info(f"Wrote {out1} ({len(region_rows)} regions)")


def compute_class_rows(keys: List[Tuple], per_class_metric: Dict) -> List:
    """Aggregate per class x metric means, sds and paired Wilcoxon p.

    Params:
        keys : sorted region keys.
        per_class_metric : group value lists per (region class, metric).
    Returns:
        class x metric row lists for class_diff.tsv.
    """
    classes = sorted({k[3] for k in keys})
    class_rows = []
    for cls in classes:
        for metric, _ in METRICS:
            a = np.array(per_class_metric[(cls, metric)]["g1"], dtype=float)
            b = np.array(per_class_metric[(cls, metric)]["g2"], dtype=float)
            m1, m2 = np.nanmean(a), np.nanmean(b)
            s1 = np.nanstd(a, ddof=1) if len(a) > 1 else float("nan")
            s2 = np.nanstd(b, ddof=1) if len(b) > 1 else float("nan")
            p = wilcoxon_paired(a, b)
            class_rows.append([
                cls, metric, int(np.isfinite(a).sum()),
                m1, s1, m2, s2, m2 - m1,
                float(np.log2((m2 + EPS) / (m1 + EPS)))
                if np.isfinite(m1) and np.isfinite(m2) else float("nan"),
                p,
            ])
    return class_rows


def write_class_diff(class_rows: List, g1: str, g2: str,
                     outdir: Path) -> None:
    """Write class_diff.tsv with per class x metric group statistics.

    Params:
        class_rows : class x metric row lists.
        g1, g2 : group labels.
        outdir : output directory.
    Returns:
        None.
    """
    out2 = outdir / "class_diff.tsv"
    with open(out2, "w") as fh:
        fh.write("\t".join([
            "region_class", "metric", "n_regions",
            f"mean_{g1}", f"sd_{g1}", f"mean_{g2}", f"sd_{g2}",
            "diff", "log2fc", "wilcoxon_p_paired_regions"]) + "\n")
        for row in class_rows:
            fh.write("\t".join(
                x if isinstance(x, str) else f"{x:.6g}" for x in row) + "\n")
    logger.info(f"Wrote {out2} ({len(class_rows)} class x metric rows)")


def build_tables(g1: str, g2: str,
                 samples_by_group: Dict[str, List[str]],
                 quant: Dict[str, Dict], censat: Dict[str, Dict],
                 outdir: Path) -> Tuple[List, List[Tuple], Dict]:
    """Write region_diff.tsv + class_diff.tsv; return class rows for figures."""
    keys = collect_region_keys(quant, censat)
    region_rows, per_class_metric = compute_region_rows(
        keys, quant, censat, g1, g2, samples_by_group)
    write_region_diff(region_rows, g1, g2, outdir)
    class_rows = compute_class_rows(keys, per_class_metric)
    write_class_diff(class_rows, g1, g2, outdir)
    return class_rows, keys, per_class_metric


def savefig(fig, outbase: Path,
            image_formats: Optional[List[PlotFormat]] = None,
            dpi: int = 300) -> None:
    """Save one figure under each requested format.

    image_formats : List[str], optional
        Save formats. Default ``["png", "svg"]``.
    dpi : int
        Figure dpi for raster formats.
    """
    if image_formats is None:
        image_formats = ["png", "svg"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")
    for fmt in image_formats:
        out_path = outbase.with_suffix(f".{fmt}")
        fig.savefig(out_path, dpi=dpi, facecolor="white",
                    bbox_inches="tight", pad_inches=0.3)
        logger.info(f"Saved {out_path}")


def layout_class_metrics(plt: Any, classes: List[str]) -> Tuple[Any, Any]:
    """Create the 2 x 3 subplot grid for the per-class metric bars.

    Params:
        plt : matplotlib pyplot module.
        classes : ordered region class labels.
    Returns:
        (fig, axes) figure and its 2 x 3 axes array.
    """
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    return fig, axes


def draw_class_metric_panel(ax: Any, per_class_metric: Dict, metric: str,
                            classes: List[str], x: np.ndarray, g1: str,
                            g2: str) -> None:
    """Draw one grouped bar panel with jittered per-region points.

    Params:
        ax : target axes.
        per_class_metric : group value lists per (region class, metric).
        metric : metric column name.
        classes : ordered region class labels.
        x : bar x positions.
        g1, g2 : group labels used as bar legend labels.
    Returns:
        None.
    """
    a = [per_class_metric[(c, metric)]["g1"] for c in classes]
    b = [per_class_metric[(c, metric)]["g2"] for c in classes]
    m1 = [np.nanmean(v) if v else np.nan for v in a]
    m2 = [np.nanmean(v) if v else np.nan for v in b]
    w = 0.36
    ax.bar(x - w / 2, m1, w, color=GROUP_COLORS["g1"],
           edgecolor="black", linewidth=0.6, label=g1)
    ax.bar(x + w / 2, m2, w, color=GROUP_COLORS["g2"],
           edgecolor="black", linewidth=0.6, label=g2)
    rng = np.random.default_rng(0)
    for xi, vals, off in ((x - w / 2, a, -w / 2), (x + w / 2, b, w / 2)):
        for xi_, v in zip(xi, vals):
            arr = np.array(v, dtype=float)
            arr = arr[np.isfinite(arr)]
            if len(arr):
                jitter = rng.uniform(-w / 4, w / 4, len(arr))
                ax.plot(np.full(len(arr), xi_) + jitter, arr, ".",
                        color="black", alpha=0.35, markersize=3,
                        zorder=3)


def annotate_class_metrics(fig: Any, axes: Any, classes: List[str],
                           x: np.ndarray, g1: str, g2: str) -> None:
    """Add tick labels, axis labels, spines, legend, title and tight layout.

    Params:
        fig : figure to annotate.
        axes : 2 x 3 axes array.
        classes : ordered region class labels.
        x : bar x positions.
        g1, g2 : group labels for the figure title.
    Returns:
        None.
    """
    for ax, (metric, label) in zip(axes.flat, METRICS):
        ax.set_xticks(x)
        ax.set_xticklabels(classes, rotation=30, ha="right", fontsize=8)
        ax.set_ylabel(label, fontsize=9)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        if metric == METRICS[0][0]:
            ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Telomere/centromere region modifications by class\n"
                 f"({g1} vs {g2})", fontsize=12, y=1.02)
    fig.tight_layout()


def fig_class_metrics(per_class_metric: Dict, keys: List[Tuple], g1: str,
                      g2: str, outdir: Path,
                      image_formats: Optional[List[PlotFormat]] = None,
                      dpi: int = 300) -> None:
    """Render the per-class metric bar figure.

    Params:
        per_class_metric : group value lists per (region class, metric).
        keys : sorted region keys.
        g1, g2 : group labels.
        outdir : output directory.
        image_formats : save formats, default png and svg.
        dpi : figure dpi for raster formats.
    Returns:
        None.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    classes = sorted({k[3] for k in keys})
    x = np.arange(len(classes))
    fig, axes = layout_class_metrics(plt, classes)
    for ax, (metric, _) in zip(axes.flat, METRICS):
        draw_class_metric_panel(ax, per_class_metric, metric, classes, x,
                                g1, g2)
    annotate_class_metrics(fig, axes, classes, x, g1, g2)
    savefig(fig, outdir / "fig_class_metrics", image_formats=image_formats,
            dpi=dpi)
    plt.close(fig)


def compute_scatter_points(quant: Dict, censat: Dict,
                           samples_by_group: Dict[str, List[str]],
                           keys: List[Tuple], classes: List[str], g1: str,
                           g2: str
                           ) -> Dict[Tuple[str, str], Tuple[List, List]]:
    """Collect per class x metric g1 vs g2 point pairs for the scatter figure.

    Params:
        quant, censat : per-sample metric tables.
        samples_by_group : group label to sample id list.
        keys : sorted region keys.
        classes : ordered region class labels.
        g1, g2 : group labels.
    Returns:
        Mapping (metric, region class) to (g1 values, g2 values).
    """
    points: Dict[Tuple[str, str], Tuple[List, List]] = {}
    for metric, _ in METRICS:
        fam = quant if metric in ("m6a_per_fiber", "percent_accessible",
                                  "nuc_occupancy", "fire_frac") else censat

        def gval(k: Tuple, g: str) -> float:
            vals = [fam[s][k][metric] for s in samples_by_group[g]
                    if s in fam and k in fam[s]]
            return np.nanmean(vals) if vals else np.nan

        for cls in classes:
            xs, ys = [], []
            for k in keys:
                if k[3] != cls:
                    continue
                v1, v2 = gval(k, g1), gval(k, g2)
                if np.isfinite(v1) and np.isfinite(v2):
                    xs.append(v1)
                    ys.append(v2)
            points[(metric, cls)] = (xs, ys)
    return points


def layout_region_scatter(plt: Any, classes: List[str]
                          ) -> Tuple[Any, Any, Dict[str, Any]]:
    """Create the 2 x 3 scatter grid and the tab10 class color mapping.

    Params:
        plt : matplotlib pyplot module.
        classes : ordered region class labels.
    Returns:
        (fig, axes, colors) figure, its 2 x 3 axes array and the region class
        to color mapping.
    """
    cmap = plt.get_cmap("tab10")
    colors = {c: cmap(i % 10) for i, c in enumerate(classes)}
    fig, axes = plt.subplots(2, 3, figsize=(13, 8.5))
    return fig, axes, colors


def draw_scatter_panel(ax: Any, points: Dict, metric: str,
                       classes: List[str], colors: Dict[str, Any]) -> None:
    """Draw one g1 vs g2 scatter panel with an equal-limits diagonal.

    Params:
        ax : target axes.
        points : (metric, region class) to (g1 values, g2 values) mapping.
        metric : metric column name.
        classes : ordered region class labels.
        colors : region class to color mapping.
    Returns:
        None.
    """
    for cls in classes:
        xs, ys = points[(metric, cls)]
        if xs:
            ax.plot(xs, ys, ".", color=colors[cls], label=cls, markersize=5,
                    alpha=0.8)
    lims = [np.nanmin(ax.get_xlim() + ax.get_ylim()),
            np.nanmax(ax.get_xlim() + ax.get_ylim())]
    if np.all(np.isfinite(lims)):
        ax.plot(lims, lims, "--", color="grey", linewidth=0.8)
        ax.set_xlim(lims)
        ax.set_ylim(lims)


def annotate_region_scatter(fig: Any, axes: Any, g1: str, g2: str) -> None:
    """Add axis labels, spines, legend, title and tight layout.

    Params:
        fig : figure to annotate.
        axes : 2 x 3 axes array.
        g1, g2 : group labels for axis labels and title.
    Returns:
        None.
    """
    for ax, (metric, label) in zip(axes.flat, METRICS):
        ax.set_xlabel(f"{g1}: {label}", fontsize=8)
        ax.set_ylabel(f"{g2}: {label}", fontsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        if metric == METRICS[0][0]:
            ax.legend(frameon=False, fontsize=7, markerscale=2)
    fig.suptitle(f"Per-region {g1} vs {g2} concordance by class", fontsize=12,
                 y=1.01)
    fig.tight_layout()


def fig_region_scatter(quant: Dict, censat: Dict, samples_by_group: Dict,
                       keys: List[Tuple], g1: str, g2: str, outdir: Path,
                       image_formats: Optional[List[PlotFormat]] = None,
                       dpi: int = 300) -> None:
    """Render the per-region g1 vs g2 concordance figure.

    Params:
        quant, censat : per-sample metric tables.
        samples_by_group : group label to sample id list.
        keys : sorted region keys.
        g1, g2 : group labels.
        outdir : output directory.
        image_formats : save formats, default png and svg.
        dpi : figure dpi for raster formats.
    Returns:
        None.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    classes = sorted({k[3] for k in keys})
    points = compute_scatter_points(quant, censat, samples_by_group, keys,
                                    classes, g1, g2)
    fig, axes, colors = layout_region_scatter(plt, classes)
    for ax, (metric, _) in zip(axes.flat, METRICS):
        draw_scatter_panel(ax, points, metric, classes, colors)
    annotate_region_scatter(fig, axes, g1, g2)
    savefig(fig, outdir / "fig_region_scatter", image_formats=image_formats,
            dpi=dpi)
    plt.close(fig)


def compute_profile_curves(profiles: Dict[str, Dict],
                           samples_by_group: Dict[str, List[str]],
                           classes: List[str], g1: str, g2: str,
                           metric_idx: int
                           ) -> Dict[Tuple[str, str], Tuple[List, List]]:
    """Average per-bin profile values per region class and group.

    Params:
        profiles : sample to class to position to (accessibility, mCpG)
        value list mapping.
        samples_by_group : group label to sample id list.
        classes : ordered region class labels.
        g1, g2 : group labels.
        metric_idx : 0 for accessibility, 1 for mCpG.
    Returns:
        Mapping (region class, group) to (positions, mean values).
    """
    curves: Dict[Tuple[str, str], Tuple[List, List]] = {}
    for cls in classes:
        for g in (g1, g2):
            agg: Dict[int, List[float]] = defaultdict(list)
            for s in samples_by_group[g]:
                posmap = profiles.get(s, {}).get(cls, {})
                for pos, vals in posmap.items():
                    v = float(np.nanmean([x[metric_idx] for x in vals]))
                    if np.isfinite(v):
                        agg[pos].append(v)
            xs: List = []
            ys: List = []
            if agg:
                xs = sorted(agg)
                ys = [float(np.mean(agg[p])) for p in xs]
            curves[(cls, g)] = (xs, ys)
    return curves


def layout_profile_figure(plt: Any, classes: List[str]) -> Tuple[Any, Any]:
    """Create the profile grid sized to the number of region classes.

    Params:
        plt : matplotlib pyplot module.
        classes : ordered region class labels.
    Returns:
        (fig, axes) figure and its non-squeezed 2-row axes array.
    """
    fig, axes = plt.subplots(2, int(np.ceil(len(classes) / 2)),
                             figsize=(14, 7), squeeze=False)
    return fig, axes


def draw_profile_panel(ax: Any, curves: Dict, cls: str, g1: str,
                       g2: str) -> None:
    """Draw both groups' averaged profile curves for one region class.

    Params:
        ax : target axes.
        curves : (region class, group) to (positions, mean values) mapping.
        cls : region class label.
        g1, g2 : group labels.
    Returns:
        None.
    """
    for g in (g1, g2):
        xs, ys = curves[(cls, g)]
        if xs:
            ax.plot(xs, ys,
                    color=GROUP_COLORS["g1" if g == g1 else "g2"],
                    label=g)


def annotate_profile_figure(fig: Any, axes: Any, classes: List[str],
                            metric_name: str, g1: str, g2: str) -> None:
    """Add reference lines, panel titles, labels, legend and figure title.

    Params:
        fig : figure to annotate.
        axes : 2-row axes array.
        classes : ordered region class labels.
        metric_name : y-axis metric label.
        g1, g2 : group labels for the figure title.
    Returns:
        None.
    """
    for ax, cls in zip(axes.flat, classes):
        ax.axvline(0, ls="--", lw=0.7, color="grey")
        ax.set_title(cls, fontsize=9)
        ax.set_xlabel("position vs region center (bp)", fontsize=8)
        ax.set_ylabel(metric_name, fontsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    for ax in axes.flat[len(classes):]:
        ax.axis("off")
    axes.flat[0].legend(frameon=False, fontsize=8)
    fig.suptitle(f"Region-class {metric_name} profiles\n({g1} vs {g2})",
                 fontsize=12, y=1.02)
    fig.tight_layout()


def fig_profiles(profiles: Dict[str, Dict], samples_by_group: Dict, keys,
                 g1: str, g2: str, outdir: Path,
                 image_formats: Optional[List[PlotFormat]] = None,
                 dpi: int = 300) -> None:
    """Render the class-averaged accessibility and mCpG profile figures.

    Params:
        profiles : sample to class to position to value list mapping.
        samples_by_group : group label to sample id list.
        keys : sorted region keys.
        g1, g2 : group labels.
        outdir : output directory.
        image_formats : save formats, default png and svg.
        dpi : figure dpi for raster formats.
    Returns:
        None.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    classes = sorted({k[3] for k in keys})
    for metric_idx, metric_name, fname in (
            (0, "MSP fiber coverage (unique fibers per base)",
             "fig_profiles_accessibility"),
            (1, "mCpG marks per kb", "fig_profiles_mcpg")):
        curves = compute_profile_curves(profiles, samples_by_group, classes,
                                        g1, g2, metric_idx)
        fig, axes = layout_profile_figure(plt, classes)
        for ax, cls in zip(axes.flat, classes):
            draw_profile_panel(ax, curves, cls, g1, g2)
        annotate_profile_figure(fig, axes, classes, metric_name, g1, g2)
        savefig(fig, outdir / fname, image_formats=image_formats, dpi=dpi)
        plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="region_mod_compare.py",
        description="Two-group comparison of region modification metrics.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--meta", type=Path, required=True)
    p.add_argument("--quant", action="append", default=[],
                   help="sample_id=region_quant.tsv (repeatable)")
    p.add_argument("--regions-tsv", action="append", default=[],
                   help="sample_id=censat_regions.tsv (repeatable)")
    p.add_argument("--profile-tsv", action="append", default=[],
                   help="sample_id=censat_profile.tsv (repeatable)")
    p.add_argument("--g1", required=True, help="first group label")
    p.add_argument("--g2", required=True, help="second group label")
    p.add_argument("-f", "--format", action="append", dest="formats",
                   metavar="FMT",
                   help="Image format (png/pdf/svg/...). Repeatable. "
                        "Default: png,svg.")
    p.add_argument("--dpi", type=int, default=300,
                   help="figure dpi (raster formats only)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def prepare_sample_groups(args: argparse.Namespace
                          ) -> Optional[Dict[str, List[str]]]:
    """Map the quant and region table samples to their meta groups.

    Params:
        args : parsed CLI arguments.
    Returns:
        Group label to sample id list, or None when a group has no samples
        (the error is logged).
    """
    meta = load_meta(args.meta)
    samples_by_group = {args.g1: [], args.g2: []}
    for s in list(parse_pairs(args.quant)) + list(parse_pairs(args.regions_tsv)):
        g = meta.get(s)
        if g in samples_by_group and s not in samples_by_group[g]:
            samples_by_group[g].append(s)
    for g, ss in samples_by_group.items():
        if not ss:
            logger.error(f"no samples for group '{g}' in meta")
            return None
    logger.info(f"groups: {samples_by_group}")
    return samples_by_group


def load_metric_tables(args: argparse.Namespace) -> Tuple[Dict, Dict, Dict]:
    """Load the per-sample quant, censat region and profile tables.

    Params:
        args : parsed CLI arguments.
    Returns:
        (quant, censat, profiles) mappings keyed by sample id.
    """
    quant = {s: load_quant(p) for s, p in parse_pairs(args.quant).items()}
    censat = {s: load_censat_regions(p)
              for s, p in parse_pairs(args.regions_tsv).items()}
    profiles = {s: load_profiles(p)
                for s, p in parse_pairs(args.profile_tsv).items()}
    return quant, censat, profiles


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    logger = _get_logger(args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")

    samples_by_group = prepare_sample_groups(args)
    if samples_by_group is None:
        return 1
    quant, censat, profiles = load_metric_tables(args)

    args.outdir.mkdir(parents=True, exist_ok=True)
    image_formats = args.formats if args.formats else ["png", "svg"]
    _, keys, per_class_metric = build_tables(
        args.g1, args.g2, samples_by_group, quant, censat, args.outdir)
    fig_class_metrics(per_class_metric, keys, args.g1, args.g2, args.outdir,
                      image_formats=image_formats, dpi=args.dpi)
    fig_region_scatter(quant, censat, samples_by_group, keys, args.g1,
                       args.g2, args.outdir, image_formats=image_formats,
                       dpi=args.dpi)
    if profiles:
        fig_profiles(profiles, samples_by_group, keys, args.g1, args.g2,
                     args.outdir, image_formats=image_formats, dpi=args.dpi)
    logger.info(f"All comparison outputs written to {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
