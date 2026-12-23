#!/usr/bin/env python3
"""Renewing-compartment fraction and baseline proliferation-load figure.

Panel A counts, for every tissue and sample, the fraction of cells in a
configured renewing compartment (a transcriptomic proxy, not a functional
measurement of cell division).  Panel B shows the baseline proliferation load
(mean log2(CPM + 1) of a configured gene set) of every cell type in a
configured reference group, marking cell types that belong to the renewing
compartment.

Inputs are the scanpy auto-annotation h5ad objects
({indir}/{tissue}/{tissue}_{counter}_auto.h5ad).  Cell counts and labels come
from obs (sample_id, cell_type, total_counts); gene counts for panel B are
reconstructed from raw.X (log1p(normalize_total(target_sum=1e4))) with
obs total_counts, recovering the exact integer counts of the gene-set genes
without loading the full expression matrix.

Outputs (written under --out-dir):
  <basename>.<fmt>                  two-panel figure, one file per format
  renewing_compartment_fraction.tsv panel A source values
  baseline_proliferation.tsv        panel B source values

setup_logger() is copied verbatim from src/download/LogUtil.py and the
VALID_FORMATS table follows the module self-containment rule
(modules/modules.md 脚本撰写规范 #0).

Usage:
  python renewal_baseline.py \
      -i RESULT/common/5_combine_h5ad -c scTE -t Intestine Lung Muscle \
      -g replication_stress_mouse.gmt \
      -r '{"Intestine": ["Lgr5 stem cell", "Transit amplifying cell"], "Lung": ["Proliferating cell"], "Muscle": []}' \
      -G '{"WT": ["WT_Intestine", "WT_Lung", "WT_Muscle"], "CKO": ["CKO_Intestine"]}' \
      -b WT -o RESULT/stability
"""

from typing import Dict, List, Optional, Sequence, TextIO, Tuple
import argparse
import json
import logging
import math
import os
import sys

import h5py
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

PlotFormat = str
VALID_FORMATS: Tuple[str, ...] = (
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg", "pgf",
    "raw", "rgba",
)

DEFAULT_GROUP_COLORS = ("#4C4C4C", "#C0392B", "#2E7D32", "#B8860B",
                        "#2E5EAA", "#7B1FA2", "#00695C", "#EF6C00")
DEFAULT_PROLIFERATION_COLOR = "#2E5EAA"
NORM_TARGET_SUM = 1e4


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    Parameters
    ----------
    logger_name : str
        Logger name.
    level : int, default=logging.INFO
        Logging level.
    log_file : Optional[str], default=None
        Optional log file path. If provided, file logging is enabled.
    stream : Optional[TextIO], default=None
        Console output stream for the stream handler. None keeps the
        logging default (sys.stderr); pass sys.stdout to log to stdout.

    Returns
    -------
    logging.Logger
        Configured logger instance.
    """
    logger = logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()

    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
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


logger = setup_logger("renewal_baseline", stream=sys.stdout)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    ap = argparse.ArgumentParser(
        description="Renewing-compartment fraction and baseline proliferation load")
    ap.add_argument("-i", "--indir", required=True,
                    help="combine h5ad directory ({outdir}/common/5_combine_h5ad)")
    ap.add_argument("-c", "--counter", default="scTE",
                    help="counter name in the h5ad filename (default: scTE)")
    ap.add_argument("-t", "--tissues", nargs="+", required=True,
                    help="tissue names in panel x-axis order")
    ap.add_argument("-g", "--geneset-gmt", required=True,
                    help="GMT file holding the proliferation gene set")
    ap.add_argument("-s", "--proliferation-set", default="Proliferation load (E2F/G2M, Hallmark)",
                    help="gene-set name for the proliferation load (panel B)")
    ap.add_argument("-r", "--renewing-cell-types", default="{}",
                    help="JSON {tissue: [cell type, ...]} defining the renewing compartment")
    ap.add_argument("-G", "--group-samples", required=True,
                    help="JSON {group: [sample id, ...]} sample grouping")
    ap.add_argument("-O", "--group-order", nargs="*", default=None,
                    help="display order of groups (default: key order of --group-samples)")
    ap.add_argument("-L", "--group-labels", default="{}",
                    help="JSON {group: display label}; missing groups keep their key")
    ap.add_argument("-C", "--group-colors", default="{}",
                    help="JSON {group: color}; missing groups use the built-in palette")
    ap.add_argument("-b", "--baseline-group", required=True,
                    help="reference group shown in panel B")
    ap.add_argument("-m", "--min-genes", type=int, default=10,
                    help="minimum number of gene-set genes present on a h5ad (default: 10)")
    ap.add_argument("-e", "--seed", type=int, default=20261223,
                    help="RNG seed for panel B jitter")
    ap.add_argument("-o", "--out-dir", required=True, help="output directory")
    ap.add_argument("-B", "--basename", default="renewal_baseline",
                    help="figure basename without extension")
    ap.add_argument("-f", "--formats", nargs="+", default=["png"],
                    metavar="FMT", help="figure formats (default: png)")
    ap.add_argument("-d", "--dpi", type=int, default=300,
                    help="raster dpi for png (default: 300)")
    ap.add_argument("-l", "--log", default=None,
                    help="optional log file path (stdout is always logged)")
    return ap.parse_args(argv)


def read_gmt(path: str) -> Dict[str, List[str]]:
    """Read a GMT file into a {set name: [genes]} mapping."""
    sets: Dict[str, List[str]] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            sets[fields[0]] = [g for g in fields[2:] if g]
    return sets


def parse_json_obj(raw: str, flag: str) -> Dict:
    """Parse a JSON object CLI argument."""
    try:
        value = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise ValueError(f"{flag} is not valid JSON: {exc}") from exc
    if not isinstance(value, dict):
        raise ValueError(f"{flag} must be a JSON object, got {type(value).__name__}")
    return value


def sample_to_group(group_samples: Dict[str, List[str]]) -> Dict[str, str]:
    """Invert {group: [samples]} into {sample: group}, rejecting duplicates."""
    mapping: Dict[str, str] = {}
    for group, samples in group_samples.items():
        for sample in samples:
            prev = mapping.get(sample)
            if prev is not None and prev != group:
                raise ValueError(
                    f"sample {sample!r} appears in two groups: {prev!r} and {group!r}")
            mapping[sample] = group
    return mapping


def resolve_groups(group_samples: Dict[str, List[str]],
                   group_order: Optional[List[str]]) -> List[str]:
    """Resolve and validate the display order of groups."""
    if not group_samples:
        raise ValueError("sample_groups is empty; pass group -> [sample] mappings")
    order = list(group_order) if group_order else list(group_samples.keys())
    missing = [g for g in order if g not in group_samples]
    if missing:
        raise ValueError(f"group_order entries not in sample_groups: {missing}")
    extra = [g for g in group_samples if g not in order]
    if extra:
        logger.warning(f"sample_groups groups not plotted (absent from group_order): {extra}")
    return order


def resolve_renewing(raw: str, tissues: Sequence[str],
                     observed: Dict[str, set]) -> Dict[str, List[str]]:
    """Parse and validate the renewing-compartment definition per tissue."""
    parsed = parse_json_obj(raw, "--renewing-cell-types")
    renewing: Dict[str, List[str]] = {}
    for tissue in tissues:
        members = parsed.get(tissue) or []
        if not isinstance(members, list):
            raise ValueError(
                f"--renewing-cell-types[{tissue!r}] must be a list of cell types")
        seen: List[str] = []
        for ct in members:
            ct = str(ct)
            if ct not in observed[tissue]:
                raise ValueError(
                    f"--renewing-cell-types[{tissue!r}] names unknown cell type {ct!r}; "
                    f"available: {sorted(observed[tissue])}")
            if ct not in seen:
                seen.append(ct)
        renewing[tissue] = seen
    unknown = [t for t in parsed if t not in tissues]
    if unknown:
        logger.warning(f"--renewing-cell-types has tissues not in --tissues: {unknown}")
    return renewing


def decode_strings(values: Sequence) -> List[str]:
    """Decode h5py byte/string values into Python str."""
    return [v.decode("utf-8") if isinstance(v, (bytes, np.bytes_)) else str(v)
            for v in values]


def read_h5_column(container: h5py.Group, key: str) -> np.ndarray:
    """Read one obs/var column from an h5ad group (categorical, string or numeric)."""
    obj = container[key]
    if isinstance(obj, h5py.Group):
        if "categories" in obj and "codes" in obj:
            cats = decode_strings(obj["categories"][:])
            codes = obj["codes"][:]
            return np.array([cats[c] if c >= 0 else "" for c in codes], dtype=object)
        if "values" in obj:
            return np.array(decode_strings(obj["values"][:]), dtype=object)
        raise ValueError(f"unsupported h5ad column encoding at {key!r}")
    arr = obj[:]
    if arr.dtype.kind in ("O", "S", "U"):
        return np.array(decode_strings(arr), dtype=object)
    return arr


def h5ad_path(indir: str, tissue: str, counter: str) -> str:
    """Resolve the auto-annotation h5ad of one tissue."""
    path = os.path.join(indir, tissue, f"{tissue}_{counter}_auto.h5ad")
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"auto h5ad not found for tissue {tissue!r}: {path}")
    return path


def load_tissue_meta(indir: str, counter: str, tissue: str) -> dict:
    """Load obs-level metadata and raw gene names of one h5ad."""
    path = h5ad_path(indir, tissue, counter)
    with h5py.File(path, "r") as fh:
        obs = fh["obs"]
        for key in ("sample_id", "cell_type", "total_counts"):
            if key not in obs:
                raise ValueError(f"{path}: obs column {key!r} missing")
        sample = read_h5_column(obs, "sample_id")
        cell_type = read_h5_column(obs, "cell_type")
        total_counts = obs["total_counts"][:].astype(np.float64)
        if "raw" not in fh or "X" not in fh["raw"]:
            raise ValueError(f"{path}: raw.X missing (needed for gene counts)")
        raw_var = fh["raw/var"]
        genes = decode_strings(read_h5_column(raw_var, "gene_barcode"))
        gene_type = read_h5_column(raw_var, "gene_type") if "gene_type" in raw_var else None
    return {
        "path": path,
        "sample": sample,
        "cell_type": cell_type,
        "total_counts": total_counts,
        "raw_genes": genes,
        "non_te_mask": (np.array(gene_type != "TE", dtype=bool)
                        if gene_type is not None else None),
    }


def observed_cell_types(meta: Dict[str, dict]) -> Dict[str, set]:
    """Return the cell types available per tissue in the h5ad obs."""
    observed: Dict[str, set] = {}
    for tissue, info in meta.items():
        cts = {str(c) for c in info["cell_type"] if str(c)}
        if not cts:
            raise ValueError(f"{info['path']}: no cell_type values")
        observed[tissue] = cts
    return observed


def compute_renewal_table(meta: Dict[str, dict], tissues: Sequence[str],
                          renewing: Dict[str, List[str]],
                          group_of: Dict[str, str]) -> pd.DataFrame:
    """Per (tissue, sample) renewing-compartment fraction from h5ad obs."""
    rows: List[dict] = []
    for tissue in tissues:
        info = meta[tissue]
        sample_arr = info["sample"]
        ct_arr = info["cell_type"]
        samples = sorted({str(s) for s in sample_arr})
        members = set(renewing[tissue])
        for sample in samples:
            if sample not in group_of:
                raise ValueError(
                    f"sample {sample!r} is not listed in sample_groups; "
                    "add it to the group mapping")
            mask = np.array([str(s) == sample for s in sample_arr], dtype=bool)
            n_total = int(mask.sum())
            n_renewing = int(sum(1 for c in ct_arr[mask] if str(c) in members))
            pct = round(100.0 * n_renewing / n_total, 2) if n_total else 0.0
            rows.append({
                "tissue": tissue,
                "sample": sample,
                "group": group_of[sample],
                "n_total": n_total,
                "n_renewing": n_renewing,
                "pct_renewing": pct,
                "renewing_compartment": "; ".join(renewing[tissue]) if renewing[tissue] else "none",
            })
    return pd.DataFrame(rows)


def reconstruct_counts_row(fh: h5py.File, row_idx: int,
                           col_lookup: np.ndarray, non_te_mask: np.ndarray,
                           total_count: float) -> Tuple[np.ndarray, np.ndarray, float]:
    """Recover one cell's gene-set counts and gene-only denominator from raw.X.

    Returns the gene-set column ids and integer counts, plus the sum of
    non-TE (gene feature) counts used as the CPM denominator.
    """
    raw_x = fh["raw/X"]
    indptr = raw_x["indptr"]
    start, end = int(indptr[row_idx]), int(indptr[row_idx + 1])
    if end <= start:
        return (np.empty(0, dtype=np.int32), np.empty(0, dtype=np.float64), 0.0)
    indices = raw_x["indices"][start:end]
    vals = raw_x["data"][start:end].astype(np.float64)
    counts_all = np.rint(np.expm1(vals) * total_count / NORM_TARGET_SUM)
    gene_total = float(counts_all[non_te_mask[indices]].sum())
    cols = col_lookup[indices]
    hit = cols >= 0
    if not hit.any():
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.float64), gene_total
    return cols[hit], counts_all[hit], gene_total


def tissue_baseline_rows(info: dict, tissue: str, genes: Sequence[str],
                         group_of: Dict[str, str], baseline_group: str,
                         renewing: set, min_genes: int) -> List[dict]:
    """Recover baseline proliferation load per (cell type, sample) from raw.X."""
    gene_to_col: Dict[str, int] = {}
    for i, g in enumerate(info["raw_genes"]):
        gene_to_col.setdefault(g, i)
    present = [g for g in genes if g in gene_to_col]
    if len(present) < min_genes:
        logger.info(
            f"skip {info['path']}: only {len(present)} gene-set genes present "
            f"(< {min_genes})")
        return []
    col_lookup = np.full(len(info["raw_genes"]), -1, dtype=np.int32)
    col_lookup[[gene_to_col[g] for g in present]] = np.arange(len(present), dtype=np.int32)
    non_te_mask = info.get("non_te_mask")
    if non_te_mask is None:
        raise ValueError(
            f"{info['path']}: raw/var has no gene_type column; cannot separate gene counts from TE")

    sample_arr = info["sample"]
    ct_arr = info["cell_type"]
    total_counts = info["total_counts"]
    sample_names = {str(s) for s in sample_arr}
    missing = sorted(s for s in sample_names if s not in group_of)
    if missing:
        raise ValueError(
            f"sample(s) not listed in sample_groups: {missing}; "
            "add them to the group mapping")
    sel = np.array([
        group_of.get(str(sample_arr[i])) == baseline_group
        for i in range(len(sample_arr))
    ], dtype=bool)
    row_ids = np.flatnonzero(sel)
    if not len(row_ids):
        return []
    keys = sorted({(str(ct_arr[i]), str(sample_arr[i])) for i in row_ids})
    key_index = {k: i for i, k in enumerate(keys)}
    acc = np.zeros((len(keys), len(present)), dtype=np.float64)
    n_counts = np.zeros(len(keys), dtype=np.float64)

    with h5py.File(info["path"], "r") as fh:
        for row in row_ids:
            row = int(row)
            ki = key_index[(str(ct_arr[row]), str(sample_arr[row]))]
            cols, counts, gene_total = reconstruct_counts_row(
                fh, row, col_lookup, non_te_mask, float(total_counts[row]))
            if len(cols):
                acc[ki, cols] += counts
            n_counts[ki] += gene_total

    rows: List[dict] = []
    for key, ki in key_index.items():
        cell_type, sample = key
        if n_counts[ki] <= 0:
            raise ValueError(f"{info['path']}: zero total_counts for {key}")
        cpm = acc[ki] / n_counts[ki] * 1e6
        logcpm = np.log2(cpm + 1.0)
        rows.append({
            "tissue": tissue,
            "cell_type": cell_type,
            "sample": sample,
            "mean_log2cpm": float(logcpm.mean()),
            "n_genes": len(present),
            "renewing": cell_type in renewing,
        })
    return rows


def compute_baseline_table(meta: Dict[str, dict], tissues: Sequence[str],
                           genes: Sequence[str], group_of: Dict[str, str],
                           baseline_group: str, renewing: Dict[str, List[str]],
                           min_genes: int) -> pd.DataFrame:
    """Baseline group-set mean log2(CPM + 1) per cell type and baseline sample."""
    rows: List[dict] = []
    for tissue in tissues:
        members = set(renewing[tissue])
        rows.extend(tissue_baseline_rows(
            meta[tissue], tissue, genes, group_of, baseline_group, members, min_genes))
    return pd.DataFrame(rows)


def panel_header(ax, letter: str) -> None:
    """Draw the bold panel letter above the axes."""
    ax.text(0.0, 1.035, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=12, fontweight="bold")


def draw_panel_a(ax, renewal: pd.DataFrame, tissues: Sequence[str],
                 groups: Sequence[str], labels: Dict[str, str],
                 colors: Dict[str, str]) -> None:
    """Panel A: renewing-compartment fraction per tissue and sample."""
    if len(groups) == 1:
        offsets = {groups[0]: 0.0}
    else:
        offsets = {g: float(o) for g, o in
                   zip(groups, np.linspace(-0.24, 0.24, len(groups)))}
    x = np.arange(len(tissues))
    for group in groups:
        first = True
        for i, tissue in enumerate(tissues):
            sub = renewal[(renewal["tissue"] == tissue) &
                          (renewal["group"] == group)].sort_values("sample")
            if sub.empty:
                continue
            shifts = (np.linspace(-0.03, 0.03, len(sub)) if len(sub) > 1
                      else np.zeros(1))
            ax.scatter(i + offsets[group] + shifts, sub["pct_renewing"],
                       s=46, color=colors[group], edgecolor="white",
                       linewidth=0.6, zorder=3,
                       label=labels[group] if first else None)
            first = False
    ax.set_xticks(x)
    ax.set_xticklabels(tissues)
    ax.set_xlim(-0.55, len(tissues) - 1 + 0.55)
    vmax = float(renewal["pct_renewing"].max()) if len(renewal) else 0.0
    top = math.ceil(vmax * 1.2 * 2) / 2.0 if vmax > 0 else 1.0
    ax.set_ylim(-round(0.055 * top, 1), top)
    ax.set_ylabel("renewing compartment (% of cells)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=False, handletextpad=0.35,
              borderaxespad=0.2, labelspacing=0.28)
    panel_header(ax, "A")


def draw_panel_b(ax, baseline: pd.DataFrame, tissues: Sequence[str],
                 baseline_label: str, set_name: str, seed: int,
                 point_color: str) -> None:
    """Panel B: baseline proliferation load per cell type."""
    rng = np.random.default_rng(seed)
    for i, tissue in enumerate(tissues):
        sub = baseline[baseline["tissue"] == tissue].sort_values(
            ["cell_type", "sample"]).reset_index(drop=True)
        if sub.empty:
            continue
        jit = rng.uniform(-0.20, 0.20, size=len(sub))
        for jitter, (_, row) in zip(jit, sub.iterrows()):
            ax.scatter(i + jitter, row["mean_log2cpm"], s=42,
                       facecolor=point_color if row["renewing"] else "none",
                       edgecolor=point_color, linewidth=1.1, zorder=3)
    ax.set_xticks(np.arange(len(tissues)))
    ax.set_xticklabels(tissues)
    ax.set_xlim(-0.55, len(tissues) - 1 + 0.55)
    if len(baseline):
        vals = baseline["mean_log2cpm"].astype(float)
        span = float(vals.max() - vals.min())
        pad = 0.2 * span if span > 0 else 0.5
        ax.set_ylim(math.floor((float(vals.min()) - pad) * 10) / 10.0,
                    math.ceil((float(vals.max()) + pad) * 10) / 10.0)
    ax.set_ylabel(f"{set_name}\nmean log2(CPM + 1), {baseline_label}")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    handles = [
        Line2D([], [], marker="o", linestyle="none", markersize=6.5,
               markerfacecolor=point_color, markeredgecolor=point_color,
               markeredgewidth=1.1, label="renewing compartment"),
        Line2D([], [], marker="o", linestyle="none", markersize=6.5,
               markerfacecolor="none", markeredgecolor=point_color,
               markeredgewidth=1.1, label="other cell type"),
    ]
    ax.legend(handles=handles, loc="upper right", frameon=False,
              handletextpad=0.35, borderaxespad=0.2, labelspacing=0.28)
    panel_header(ax, "B")


def text_boxes(fig) -> List[Tuple[str, str, object]]:
    """Collect drawn text elements and their window extents."""
    boxes = []

    def add(text, tag):
        if not text.get_text().strip():
            return
        try:
            bb = text.get_window_extent()
        except Exception:
            return
        if bb is None or not np.isfinite([bb.x0, bb.y0, bb.x1, bb.y1]).all():
            return
        boxes.append((tag, text.get_text()[:40], bb))

    for ax in fig.axes:
        for text in ax.texts:
            add(text, "ax.text")
        xlo, xhi = sorted(ax.get_xlim())
        ylo, yhi = sorted(ax.get_ylim())
        for text in ax.get_xticklabels():
            if text.get_visible() and text.get_text().strip():
                xpos = text.get_position()[0]
                if xlo - 1e-9 <= xpos <= xhi + 1e-9:
                    add(text, "tick")
        for text in ax.get_yticklabels():
            if text.get_visible() and text.get_text().strip():
                ypos = text.get_position()[1]
                if ylo - 1e-9 <= ypos <= yhi + 1e-9:
                    add(text, "tick")
        add(ax.xaxis.label, "xlabel")
        add(ax.yaxis.label, "ylabel")
        add(ax.title, "title")
        leg = ax.get_legend()
        if leg is not None:
            for text in leg.get_texts() + [leg.get_title()]:
                add(text, "legend")
            boxes.append(("legendbox", "LEGEND", leg.get_window_extent()))
    for text in fig.texts:
        add(text, "fig.text")
    return boxes


def probe_layout(fig, name: str) -> int:
    """Return the number of layout problems (text overlaps / off-canvas text)."""
    fig.canvas.draw()
    boxes = text_boxes(fig)
    problems = 0
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            ti, si, bi = boxes[i]
            tj, sj, bj = boxes[j]
            if ti == "legendbox" and tj == "legendbox":
                continue
            if (ti == "legendbox" and tj == "legend") or (
                    tj == "legendbox" and ti == "legend"):
                continue
            ox = min(bi.x1, bj.x1) - max(bi.x0, bj.x0)
            oy = min(bi.y1, bj.y1) - max(bi.y0, bj.y0)
            if ox > 1 and oy > 1:
                logger.warning(
                    f"[{name}] overlap {ti}:{si!r} vs {tj}:{sj!r} "
                    f"({ox:.0f}x{oy:.0f}px)")
                problems += 1
    width, height = fig.canvas.get_width_height()
    for tag, text, bb in boxes:
        if bb.x0 < 3 or bb.y0 < 3 or bb.x1 > width - 3 or bb.y1 > height - 3:
            logger.warning(
                f"[{name}] off-canvas {tag}:{text!r} bbox="
                f"({bb.x0:.0f},{bb.y0:.0f},{bb.x1:.0f},{bb.y1:.0f}) canvas={width}x{height}")
            problems += 1
    return problems


def build_figure(renewal: pd.DataFrame, baseline: pd.DataFrame,
                 tissues: Sequence[str], groups: Sequence[str],
                 labels: Dict[str, str], colors: Dict[str, str],
                 baseline_group: str, set_name: str, seed: int,
                 point_color: str):
    """Build the two-panel figure and fail on a text layout overlap."""
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9.5, "axes.titlesize": 9.5,
        "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 8.5,
        "font.family": "DejaVu Sans", "axes.linewidth": 0.8,
    })
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(10.6, 4.7), gridspec_kw=dict(width_ratios=[1.0, 1.0]))
    draw_panel_a(ax_a, renewal, tissues, groups, labels, colors)
    draw_panel_b(ax_b, baseline, tissues, labels.get(baseline_group, baseline_group),
                 set_name, seed, point_color)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.90, bottom=0.115, wspace=0.28)
    problems = probe_layout(fig, "renewal_baseline")
    if problems:
        raise RuntimeError(f"renewal_baseline figure layout has {problems} problem(s)")
    return fig


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the analysis and write figure + source tables."""
    args = parse_args(argv)
    global logger
    logger = setup_logger("renewal_baseline",
                          log_file=args.log if args.log else None,
                          stream=sys.stdout)
    bad = [f for f in args.formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(f"--formats: unsupported format(s) {bad}; valid: {list(VALID_FORMATS)}")
    if args.tissues is None or not args.tissues:
        raise ValueError("--tissues must list at least one tissue")

    sets = read_gmt(args.geneset_gmt)
    if args.proliferation_set not in sets:
        raise ValueError(
            f"gene set {args.proliferation_set!r} not in {args.geneset_gmt}; "
            f"available: {list(sets)}")
    genes = sets[args.proliferation_set]
    group_samples = parse_json_obj(args.group_samples, "--group-samples")
    groups = resolve_groups(group_samples, args.group_order)
    group_of = sample_to_group(group_samples)
    if args.baseline_group not in group_samples:
        raise ValueError(
            f"--baseline-group {args.baseline_group!r} not in --group-samples "
            f"({list(group_samples)})")
    labels = parse_json_obj(args.group_labels, "--group-labels")
    colors_cfg = parse_json_obj(args.group_colors, "--group-colors")
    colors = {g: colors_cfg.get(g) or DEFAULT_GROUP_COLORS[i % len(DEFAULT_GROUP_COLORS)]
              for i, g in enumerate(groups)}

    meta = {t: load_tissue_meta(args.indir, args.counter, t) for t in args.tissues}
    observed = observed_cell_types(meta)
    renewing = resolve_renewing(args.renewing_cell_types, args.tissues, observed)
    renewal = compute_renewal_table(meta, args.tissues, renewing, group_of)
    unlisted = sorted(set(renewal["group"]) - set(groups))
    if unlisted:
        raise ValueError(
            f"data contains groups missing from group_order: {unlisted}")
    baseline = compute_baseline_table(
        meta, args.tissues, genes, group_of, args.baseline_group, renewing,
        args.min_genes)
    if baseline.empty:
        raise RuntimeError(
            f"no cell type passed the min-genes gate ({args.min_genes}) for baseline group "
            f"{args.baseline_group!r}")

    tissue_order = {t: i for i, t in enumerate(args.tissues)}
    group_order = {g: i for i, g in enumerate(groups)}
    renewal = renewal.sort_values(
        ["tissue", "group", "sample"],
        key=lambda s: s.map(tissue_order) if s.name == "tissue"
        else s.map(group_order) if s.name == "group" else s).reset_index(drop=True)
    baseline = baseline.sort_values(
        ["tissue", "cell_type", "sample"],
        key=lambda s: s.map(tissue_order) if s.name == "tissue" else s).reset_index(drop=True)

    os.makedirs(args.out_dir, exist_ok=True)
    fig = build_figure(renewal, baseline, args.tissues, groups, labels, colors,
                       args.baseline_group, args.proliferation_set, args.seed,
                       DEFAULT_PROLIFERATION_COLOR)
    for fmt in args.formats:
        fig.savefig(os.path.join(args.out_dir, f"{args.basename}.{fmt}"), dpi=args.dpi)
    plt.close(fig)

    renewal[["tissue", "sample", "group", "n_total", "n_renewing",
             "pct_renewing", "renewing_compartment"]].to_csv(
        os.path.join(args.out_dir, "renewing_compartment_fraction.tsv"),
        sep="\t", index=False)
    baseline[["tissue", "cell_type", "sample", "mean_log2cpm", "n_genes",
              "renewing"]].to_csv(
        os.path.join(args.out_dir, "baseline_proliferation.tsv"),
        sep="\t", index=False)
    logger.info(
        f"renewal_baseline done: panel A rows={len(renewal)}, "
        f"panel B rows={len(baseline)}, out={args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
