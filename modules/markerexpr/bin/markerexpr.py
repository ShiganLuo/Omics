#!/usr/bin/env python3
"""Marker-expression viewer for scRNA-seq h5ad objects.

Select cells by Leiden cluster, an explicit barcode list, or the whole
h5ad object (e.g. one tissue), then render a marker-panel dotplot plus a
per-gene statistics table for that selection. Markers are supplied at the
CLI as a flat gene list and/or a categorized TSV panel.

Outputs (written under --out-dir):
  <prefix>_dotplot.<fmt>    marker x selection dotplot, one file per format
  <prefix>_expression.tsv   category/gene/n_cells/pct_expressing/mean per gene
  README.md                 methods note for this run (口径, parameters, gene
                            resolution log)

setup_logger() is copied verbatim from src/common/util/LogUtil.py and the
VALID_FORMATS/PlotFormat table follows the same module self-containment
rule (modules/modules.md 脚本撰写规范 #0).

Usage:
  python markerexpr.py --h5ad ovaries_scTE_auto.h5ad \
      --out-dir out/q6_leiden12 --out-prefix q6_leiden12 \
      --cluster 12 --marker-file panel.tsv --label "ovaries Leiden 12" \
      --vmax 1.8 --format png --format pdf

  python markerexpr.py --h5ad ovaries_scTE_auto.h5ad \
      --out-dir out/cells --out-prefix my_cells \
      --cells-file barcodes.txt --markers CDKN1A,MKI67
"""

import argparse
import logging
import math
import os
import sys
from typing import Dict, List, Optional, Sequence, TextIO, Tuple

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.cm as mcm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.text import Text

PlotFormat = str
VALID_FORMATS: Tuple[str, ...] = (
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg", "pgf",
    "raw", "rgba",
)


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


logger = setup_logger("markerexpr", stream=sys.stdout)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse the command line.

    Parameters
    ----------
    argv : Optional[Sequence[str]]
        Argument vector override (defaults to sys.argv[1:]).

    Returns
    -------
    argparse.Namespace
        Parsed arguments.
    """
    ap = argparse.ArgumentParser(
        description="Marker-expression dotplot + stats table for a cell selection.")
    ap.add_argument("--h5ad", required=True,
                    help="scanpy h5ad with obs annotations and raw expression")
    ap.add_argument("--out-dir", required=True, help="output directory")
    ap.add_argument("--out-prefix", default="markerexpr",
                    help="output filename prefix (default: markerexpr)")
    ap.add_argument("--cluster", default=None,
                    help="cluster id to select inside --cluster-col")
    ap.add_argument("--cluster-col", default="leiden",
                    help="obs column holding cluster ids (default: leiden)")
    ap.add_argument("--cells", nargs="*", default=None,
                    metavar="BARCODE",
                    help="explicit cell barcodes (space/comma separated)")
    ap.add_argument("--cells-file", default=None,
                    help="file with one cell barcode per line")
    ap.add_argument("--markers", nargs="*", default=None, metavar="GENE",
                    help="marker genes (space/comma separated)")
    ap.add_argument("--marker-file", default=None,
                    help="TSV panel: category<TAB>gene per row, file order kept")
    ap.add_argument("--marker-category", default="markers",
                    help="category label for --markers genes (default: markers)")
    ap.add_argument("--label", default=None,
                    help="x-axis group label (default: derived from selection)")
    ap.add_argument("--vmin", type=float, default=0.0,
                    help="color scale lower bound (default: 0)")
    ap.add_argument("--vmax", type=float, default=None,
                    help="color scale upper bound (default: data-driven)")
    ap.add_argument("-f", "--format", action="append", dest="formats",
                    metavar="FMT", default=None,
                    help="output image format, repeatable (default: png)")
    ap.add_argument("-l", "--log", default=None,
                    help="optional log file path (default: stdout only)")
    return ap.parse_args(argv)


def flatten_multi(values: Optional[List[str]]) -> List[str]:
    """Flatten space- and comma-separated CLI values into one list.

    Parameters
    ----------
    values : Optional[List[str]]
        Raw nargs values, each possibly carrying commas.

    Returns
    -------
    List[str]
        Flattened, whitespace-stripped tokens without empty strings.
    """
    out: List[str] = []
    for value in values or []:
        for token in str(value).replace(",", " ").split():
            if token:
                out.append(token)
    return out


def load_panel(markers: Optional[List[str]], marker_file: Optional[str],
               marker_category: str) -> List[Tuple[str, str]]:
    """Build the ordered (category, gene) marker panel.

    Parameters
    ----------
    markers : Optional[List[str]]
        Flat gene list rendered under marker_category.
    marker_file : Optional[str]
        TSV panel file with category<TAB>gene rows; file order is kept.
        Lines starting with '#' and a literal 'category<TAB>gene' header
        are skipped.
    marker_category : str
        Category label for the flat list.

    Returns
    -------
    List[Tuple[str, str]]
        Ordered (category, gene) rows without duplicate genes.

    Raises
    ------
    ValueError
        If no markers are given or a panel row has fewer than two fields.
    """
    panel: List[Tuple[str, str]] = []
    if marker_file:
        with open(marker_file, encoding="utf-8") as handle:
            for line_no, line in enumerate(handle, 1):
                line = line.rstrip("\n")
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.split("\t")
                if line_no == 1 and len(fields) == 2 and \
                        fields[0].strip().lower() == "category" and \
                        fields[1].strip().lower() == "gene":
                    continue
                if len(fields) < 2:
                    raise ValueError(
                        f"{marker_file}:{line_no}: expected category<TAB>gene, "
                        f"got {line!r}; split the row by one TAB character")
                panel.append((fields[0].strip(), fields[1].strip()))
    for gene in flatten_multi(markers):
        panel.append((marker_category, gene))
    seen: Dict[str, str] = {}
    unique: List[Tuple[str, str]] = []
    for category, gene in panel:
        if gene in seen:
            logger.warning(f"duplicate panel gene {gene} kept at first "
                           f"category {seen[gene]!r}, later {category!r} dropped")
            continue
        seen[gene] = category
        unique.append((category, gene))
    if not unique:
        raise ValueError(
            "no markers given; pass --markers GENES and/or --marker-file "
            "panel.tsv (category<TAB>gene rows)")
    return unique


def resolve_selection(adata: ad.AnnData, args: argparse.Namespace
                      ) -> Tuple[np.ndarray, str]:
    """Compute the boolean cell mask and a display description.

    Parameters
    ----------
    adata : sc.AnnData
        Object carrying obs annotations and obs_names barcodes.
    args : argparse.Namespace
        Parsed CLI arguments (cluster/cluster_col/cells/cells_file).

    Returns
    -------
    Tuple[np.ndarray, str]
        Boolean mask over cells and a short selection description.

    Raises
    ------
    ValueError
        If both cluster and cell selections are requested, if the cluster
        column is absent, or if the selection matches no cells.
    """
    if args.cluster and (flatten_multi(args.cells) or args.cells_file):
        raise ValueError(
            "--cluster selects one cluster and --cells/--cells-file select "
            "explicit barcodes; pass exactly one of the two")
    if args.cluster:
        if args.cluster_col not in adata.obs:
            raise ValueError(
                f"cluster column {args.cluster_col!r} not in obs; available "
                f"columns: {', '.join(map(str, adata.obs.columns))}; pass the "
                f"right one via --cluster-col")
        values = adata.obs[args.cluster_col].astype(str).values
        mask = values == str(args.cluster)
        desc = f"{args.cluster_col} {args.cluster}"
    else:
        barcodes = flatten_multi(args.cells)
        if args.cells_file:
            with open(args.cells_file, encoding="utf-8") as handle:
                barcodes += [ln.strip() for ln in handle if ln.strip()]
        if not barcodes:
            mask = np.ones(adata.n_obs, dtype=bool)
            desc = "all cells"
        else:
            names = np.asarray(adata.obs_names.astype(str))
            mask = np.isin(names, np.asarray(sorted(set(barcodes))))
            missing = sorted(set(barcodes) - set(names[mask]))
            if missing:
                logger.warning(
                    f"{len(missing)} requested barcodes absent from obs_names "
                    f"(first: {', '.join(missing[:5])})")
            desc = f"cells (n={int(mask.sum())})"
    if int(mask.sum()) == 0:
        raise ValueError(
            f"selection {desc!r} matched 0 cells; check --cluster/--cluster-col "
            f"values and barcode spelling against obs_names")
    return mask, desc


def resolve_genes(ref_names: Sequence[str], panel: List[Tuple[str, str]]
                  ) -> Tuple[List[Tuple[str, str, int]], List[str]]:
    """Map panel genes onto expression-matrix columns.

    Resolution order per gene: exact name, dotted-name prefix, then
    case-insensitive name. Genes resolving under a different name are
    reported so the mapping is auditable.

    Parameters
    ----------
    ref_names : Sequence[str]}
        var_names of the expression matrix (raw slot preferred).
    panel : List[Tuple[str, str]]
        Ordered (category, gene) rows.

    Returns
    -------
    Tuple[List[Tuple[str, str, int]], List[str]]
        Resolved (category, gene_in_data, column index) rows in panel
        order, and the gene names that could not be resolved.
    """
    index: Dict[str, int] = {}
    for j, name in enumerate(ref_names):
        index.setdefault(name, j)
        if "." in name:
            index.setdefault(name.split(".")[0], j)
    lower_map: Dict[str, str] = {str(n).lower(): str(n) for n in ref_names}
    resolved: List[Tuple[str, str, int]] = []
    missing: List[str] = []
    for category, gene in panel:
        if gene in index:
            found = str(ref_names[index[gene]])
            resolved.append((category, found, index[gene]))
        elif gene.lower() in lower_map:
            found = lower_map[gene.lower()]
            logger.info(f"marker {gene} resolved case-insensitively to {found}")
            resolved.append((category, found, index[found]))
        else:
            missing.append(gene)
    return resolved, missing


def compute_expression(ref: ad.AnnData, mask: np.ndarray,
                       resolved: List[Tuple[str, str, int]]
                       ) -> pd.DataFrame:
    """Summarize per-gene expression inside the selected cells.

    Parameters
    ----------
    ref : sc.AnnData
        Expression source (raw slot when present, log-normalized matrix).
    mask : np.ndarray
        Boolean cell mask.
    resolved : List[Tuple[str, str, int]]
        Resolved (category, gene_in_data, column index) rows.

    Returns
    -------
    pd.DataFrame
        Columns category, gene, n_cells, pct_expressing, mean_expression
        in panel order.
    """
    columns = [idx for _, _, idx in resolved]
    sub = ref.X[mask][:, columns]
    sub = np.asarray(sub.todense() if hasattr(sub, "todense") else sub)
    pct = (sub > 0).mean(axis=0) * 100.0
    mean = sub.mean(axis=0)
    return pd.DataFrame({
        "category": [c for c, _, _ in resolved],
        "gene": [g for _, g, _ in resolved],
        "n_cells": int(mask.sum()),
        "pct_expressing": np.round(pct, 2),
        "mean_expression": np.round(mean, 4),
    })


def ink_masks(fig: Figure, artists: Dict[str, Text]) -> Dict[str, np.ndarray]:
    """Measure each named text artist's ink via on/off rendering.

    Two full renders per artist (target visible vs alpha=0) are differenced
    so the static background and antialiasing tails cancel; the layout is
    never re-flowed, which a hide-based isolation would trigger.

    Parameters
    ----------
    fig : Figure
        Laid-out figure with visible figure patch.
    artists : Dict[str, Text]
        Display name -> matplotlib text artist.

    Returns
    -------
    Dict[str, np.ndarray]
        Display name -> boolean ink mask over the canvas.
    """
    fig.canvas.draw()
    base = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
    masks: Dict[str, np.ndarray] = {}
    for name, artist in artists.items():
        alpha = artist.get_alpha()
        artist.set_alpha(0.0)
        fig.canvas.draw()
        hidden = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        artist.set_alpha(alpha)
        masks[name] = np.any(base != hidden, axis=2)
    return masks


def assert_no_text_overlaps(fig: Figure, artists: Dict[str, Text],
                            edge_margin: int = 2) -> None:
    """Fail the render when text ink overlaps or touches the canvas edge.

    Parameters
    ----------
    fig : Figure
        Laid-out figure.
    artists : Dict[str, Text]
        Display name -> matplotlib text artist to gate.
    edge_margin : int
        Pixel distance from the canvas edge counted as touching.

    Raises
    ------
    RuntimeError
        On any true ink overlap between two artists, or ink within
        edge_margin of the canvas border.
    """
    masks = ink_masks(fig, artists)
    height, width = next(iter(masks.values())).shape
    for name, mask in masks.items():
        rows, cols = np.nonzero(mask)
        if rows.size == 0:
            continue
        if rows.min() < edge_margin or cols.min() < edge_margin or \
                rows.max() >= height - edge_margin or cols.max() >= width - edge_margin:
            raise RuntimeError(
                f"figure text {name!r} touches the canvas edge; enlarge the "
                f"figure margins (subplots_adjust) before saving")
    names = list(masks)
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            if np.any(masks[first] & masks[second]):
                raise RuntimeError(
                    f"figure texts overlap in rendered ink: {first!r} vs "
                    f"{second!r}; move or shrink one of them")


def draw_dotplot(table: pd.DataFrame, label: str, vmin: float, vmax: float,
                 out_prefix: str, image_formats: List[str]) -> None:
    """Render the marker x selection dotplot and save every format.

    Parameters
    ----------
    table : pd.DataFrame
        Per-gene statistics from compute_expression.
    label : str
        Group label on the x axis.
    vmin, vmax : float
        Color scale bounds for mean expression.
    out_prefix : str
        Output path prefix (extension added per format).
    image_formats : List[str]
        Validated matplotlib formats to save.
    """
    n_genes = len(table)
    fig_height = 0.26 * n_genes + 2.4
    fig = plt.figure(figsize=(8.2, fig_height))
    fig.patch.set_facecolor("white")
    bottom = max(0.06, 0.55 / fig_height)
    ax = fig.add_axes((0.30, bottom, 0.34, 0.90 - bottom))
    ax.set_facecolor("white")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    sizes = table["pct_expressing"].to_numpy() * 2.5 + 5
    ax.scatter(np.zeros(n_genes), np.arange(n_genes), s=sizes,
               c=table["mean_expression"].to_numpy(), cmap="RdYlBu_r",
               vmin=vmin, vmax=vmax, edgecolors="k", linewidths=0.3)
    ax.set_xlim(-0.5, 0.5)
    ax.set_xticks([0])
    ax.set_xticklabels([label], fontsize=9)
    ax.set_yticks(range(n_genes))
    ax.set_yticklabels([f"{g} ({c})" for g, c in
                        zip(table["gene"], table["category"])], fontsize=8.5)
    ax.invert_yaxis()
    for bound in np.nonzero(table["category"].to_numpy()[1:] !=
                            table["category"].to_numpy()[:-1])[0] + 1:
        ax.axhline(bound - 0.5, color="#cccccc", lw=0.8)

    sm = mcm.ScalarMappable(cmap="RdYlBu_r", norm=Normalize(vmin, vmax))
    cb_ax = fig.add_axes((0.72, 0.32, 0.022, 0.30))
    cb = fig.colorbar(sm, cax=cb_ax)
    cb.set_label("mean expression (log-normalized)", fontsize=9)
    size_ax = fig.add_axes((0.79, 0.66, 0.19, 0.24))
    size_ax.axis("off")
    size_ax.set_xlim(0, 1)
    size_ax.set_ylim(0, 1)
    size_ax.text(0.55, 1.06, "% expressing", ha="center", va="bottom", fontsize=9)
    for y, pct in zip((0.82, 0.58, 0.34, 0.10), (100, 75, 50, 25)):
        size_ax.scatter([0.42], [y], s=pct * 2.5 + 5, c="#999999",
                        edgecolors="k", linewidths=0.3, clip_on=False)
        size_ax.text(0.58, y, f"{pct}%", ha="left", va="center", fontsize=9)

    gated: Dict[str, Text] = {
        f"x_label[{label}]": ax.get_xticklabels()[0],
        "colorbar_label": cb.ax.yaxis.label,
    }
    for tick in ax.get_yticklabels():
        gated[f"y_label[{tick.get_text()}]"] = tick
    for tick in cb.ax.get_yticklabels():
        gated[f"colorbar_tick[{tick.get_text()}]"] = tick
    for text in size_ax.texts:
        gated[f"size_legend[{text.get_text()}]"] = text
    assert_no_text_overlaps(fig, gated)
    for fmt in image_formats:
        fig.savefig(f"{out_prefix}_dotplot.{fmt}", dpi=300, facecolor="white")
    plt.close(fig)


def write_expression_table(table: pd.DataFrame, out_prefix: str) -> str:
    """Write the per-gene statistics TSV.

    Parameters
    ----------
    table : pd.DataFrame
        Per-gene statistics from compute_expression.
    out_prefix : str
        Output path prefix.

    Returns
    -------
    str
        Path of the written table.
    """
    path = f"{out_prefix}_expression.tsv"
    table.to_csv(path, sep="\t", index=False)
    return path


def write_methods_readme(args: argparse.Namespace, selection_desc: str,
                         panel: List[Tuple[str, str]],
                         resolved: List[Tuple[str, str, int]],
                         missing: List[str], n_cells: int, vmin: float,
                         vmax: float) -> str:
    """Write the per-run methods README beside the figure.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments (recorded as the run parameters).
    selection_desc : str
        Selection description used on the figure.
    panel : List[Tuple[str, str]]
        Requested (category, gene) panel.
    resolved : List[Tuple[str, str, int]]
        Resolved (category, gene_in_data, index) rows.
    missing : List[str]
        Genes not found in the expression matrix.
    n_cells : int
        Number of selected cells.
    vmin, vmax : float
        Applied color scale bounds.

    Returns
    -------
    str
        Path of the written README.
    """
    renames = [(g, d) for (c, g), (_, d, _) in zip(panel, resolved) if g != d]
    lines = [
        "# markerexpr run methods",
        "",
        "## 运行参数",
        "",
        f"- h5ad: `{os.path.abspath(args.h5ad)}`",
        f"- selection: {selection_desc} (n={n_cells} cells)",
        f"- cluster_col: `{args.cluster_col}`; cluster: `{args.cluster}`",
        f"- marker panel: {len(panel)} genes"
        + (f" from `{os.path.abspath(args.marker_file)}`" if args.marker_file else "")
        + (f"; flat list under category `{args.marker_category}`"
           if flatten_multi(args.markers) else ""),
        f"- color scale: [{vmin}, {vmax}] (vmin/vmax"
        + (" set explicitly" if args.vmax is not None else " vmax data-driven") + ")",
        f"- formats: {', '.join(args.formats or ['png'])}",
        "",
        "## 统计口径",
        "",
        "- 表达矩阵取 h5ad 的 raw 槽（全基因 log-normalized 矩阵）；",
        "  raw 缺失时回退 X 并在图注与日志中声明。",
        "- `pct_expressing` = 100 x 选中细胞中表达量 > 0 的细胞占比。",
        "- `mean_expression` = 选中细胞表达量的算术均值（log-normalized 尺度，",
        "  非转录本绝对数）。",
        "- 点大小 = pct_expressing x 2.5 + 5（与 q6_dotplot 同一几何映射）；",
        "  点颜色 = mean_expression，RdYlBu_r 色带。",
        "- 本图为描述性统计，不含假设检验，不支持显著性结论。",
        "",
        "## 基因匹配",
        "",
        "解析顺序：精确名 -> 点号前缀 -> 忽略大小写；解析结果如下。",
        "",
    ]
    for requested, found in renames:
        lines.append(f"- `{requested}` -> `{found}`")
    if not renames:
        lines.append("- 全部 panel 基因按精确名命中。")
    if missing:
        lines.append("")
        lines.append(f"未命中基因（未出图）：{', '.join(missing)}")
    lines += [
        "",
        "## 输出",
        "",
        f"- `{args.out_prefix}_dotplot.<fmt>`: dotplot，每种格式一份。",
        f"- `{args.out_prefix}_expression.tsv`: 逐基因 category/gene/n_cells/"
        "pct_expressing/mean_expression。",
    ]
    path = os.path.join(os.path.abspath(args.out_dir), "README.md")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Orchestrate: parse, select, summarize, draw, document."""
    args = parse_args(argv)
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)) or ".", exist_ok=True)
        setup_logger("markerexpr", log_file=args.log, stream=sys.stdout)
    for fmt in flatten_multi(args.formats or ["png"]):
        if fmt not in VALID_FORMATS:
            raise ValueError(f"unknown format {fmt!r}; valid: {', '.join(VALID_FORMATS)}")
    args.formats = flatten_multi(args.formats or ["png"])
    os.makedirs(args.out_dir, exist_ok=True)
    panel = load_panel(args.markers, args.marker_file, args.marker_category)
    adata = sc.read_h5ad(args.h5ad)
    mask, selection_desc = resolve_selection(adata, args)
    ref = adata.raw if adata.raw is not None else adata
    if adata.raw is None:
        logger.warning("h5ad has no raw slot; using X as the expression matrix")
    resolved, missing = resolve_genes(list(ref.var_names), panel)
    if not resolved:
        raise ValueError(
            f"none of the {len(panel)} panel genes resolved against "
            f"{args.h5ad}; check symbols against the annotation")
    if missing:
        logger.warning(f"genes not in annotation (skipped): {', '.join(missing)}")
    table = compute_expression(ref, mask, resolved)
    out_prefix = os.path.join(args.out_dir, args.out_prefix)
    vmax = args.vmax if args.vmax is not None else \
        max(1.0, math.ceil(table["mean_expression"].max() * 5.0) / 5.0)
    write_expression_table(table, out_prefix)
    draw_dotplot(table, args.label or selection_desc, args.vmin, vmax,
                 out_prefix, args.formats)
    write_methods_readme(args, selection_desc, panel, resolved, missing,
                         int(mask.sum()), args.vmin, vmax)
    logger.info(f"done -> {out_prefix}_dotplot.{args.formats[0]} "
                f"(n={int(mask.sum())} cells, {len(resolved)} genes)")


if __name__ == "__main__":
    main()
