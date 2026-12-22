#!/usr/bin/env python
"""Quantify a KRAB-ZFP gene set across cell types from pseudobulk counts and DEG tables.

For every (tissue, cell_type) row of the cell-type roster the engine computes:

- gene-set abundance: CPM of the gene set relative to all gene counts, per
  pseudobulk sample, summarised as group means over the control and
  experimental samples of the configured contrast;
- per-gene differential statistics: subset of the upstream DESeq2 table
  (comparison built from ``--design`` and ``--contrast``) for the gene-set
  genes, plus a rank test of the gene set's per-gene log2FC distribution
  against all other expressed genes (Mann-Whitney U);
- a focal-gene table (raw counts and statistics for the configured focal
  genes, e.g. KRAB-ZFP cofactors).

It writes four TSV tables and two figure layouts (paired CPM + log2 ratio,
and the single-panel CPM layout) in every requested format.

Command line
------------
    -c/--pseudobulk-dir   root holding <tissue>/pseudobulk_counts_gene and
                          <tissue>/deg_pseudobulk_gene
    -C/--cell-types       TSV with tissue and cell_type columns
    -g/--geneset          GMT file with the gene set on the first line
    -G/--sample-groups    JSON object group -> [sample names]
    -t/--tissues          tissue labels in figure order
    -D/--design           design prefix of the DEG comparison key
                          (e.g. WT_CKO_TRA in
                          WT_CKO_TRA.intestine_WT_vs_intestine_CKO)
    -V/--contrast         control and experimental group names (two values)
    -F/--focal-genes      gene symbols reported separately
    -B/--basemean-min     minimum baseMean for a gene to enter the rank test
    -P/--padj-cutoff      adjusted p-value cutoff for significant genes
    -o/--out-dir          output directory
    -b/--basename         figure basename (default krab_zfp_expression)
    -f/--formats          figure formats (png pdf svg eps ...)
    -d/--dpi              raster resolution (default 300)
    -K/--tissue-colors    JSON object tissue -> colour override
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, TextIO, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from scipy import stats

META_COLUMNS = {"sample", "cell_type", "n_cells", "n_counts"}
PLOT_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg",
                "pgf", "raw", "rgba")
DEFAULT_TISSUE_COLORS = {"Intestine": "#4C72B0", "Lung": "#DD8452", "Muscle": "#55A868"}
FALLBACK_COLORS = ["#4C72B0", "#DD8452", "#55A868", "#8172B3", "#937860",
                   "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]
SUMMARY_TABLE = "krab_zfp_summary_by_celltype.tsv"
STATS_TABLE = "krab_zfp_stats.tsv"
DEG_TABLE = "krab_zfp_deg_significant.tsv"
FOCAL_TABLE = "krab_zfp_focal_genes.tsv"

SummaryRow = Dict[str, Any]


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    Copied verbatim from src/download/LogUtil.py so the module directory stays
    self-contained.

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


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments; path and analysis-value flags carry no defaults."""
    parser = argparse.ArgumentParser(
        description="KRAB-ZFP gene-set abundance and per-gene statistics across cell types."
    )
    parser.add_argument("-c", "--pseudobulk-dir", required=True,
                        help="root holding <tissue>/[<counter>/]pseudobulk_counts_gene and deg_pseudobulk_gene")
    parser.add_argument("-k", "--counter", default="",
                        help="optional counter sub-directory between tissue and pseudobulk_* (e.g. scTE)")
    parser.add_argument("-C", "--cell-types", required=True,
                        help="TSV with tissue and cell_type columns")
    parser.add_argument("-g", "--geneset", required=True, help="GMT file (first line)")
    parser.add_argument("-G", "--sample-groups", required=True,
                        help="JSON object group -> [sample names]")
    parser.add_argument("-t", "--tissues", nargs="+", required=True,
                        help="tissue labels in figure order")
    parser.add_argument("-D", "--design", required=True,
                        help="design prefix of the DEG comparison key")
    parser.add_argument("-V", "--contrast", nargs=2, required=True,
                        metavar=("CONTROL", "EXPERIMENTAL"),
                        help="control and experimental group names")
    parser.add_argument("-F", "--focal-genes", nargs="+", required=True,
                        help="gene symbols reported separately")
    parser.add_argument("-B", "--basemean-min", type=float, required=True,
                        help="minimum baseMean to enter the rank test")
    parser.add_argument("-P", "--padj-cutoff", type=float, required=True,
                        help="adjusted p-value cutoff for significant genes")
    parser.add_argument("-o", "--out-dir", required=True, help="output directory")
    parser.add_argument("-b", "--basename", default="krab_zfp_expression",
                        help="figure basename (default krab_zfp_expression)")
    parser.add_argument("-f", "--formats", nargs="+", default=["png"],
                        help="figure formats: " + " ".join(PLOT_FORMATS))
    parser.add_argument("-d", "--dpi", type=int, default=300, help="raster resolution (300)")
    parser.add_argument("-K", "--tissue-colors", default="{}",
                        help="JSON object tissue -> colour override")
    return parser.parse_args(argv)


def validate_formats(formats: List[str]) -> List[str]:
    """Return the format list after checking every entry against PLOT_FORMATS."""
    bad = [f for f in formats if f not in PLOT_FORMATS]
    if bad:
        raise SystemExit(f"unsupported figure format(s): {bad}; legal values: {list(PLOT_FORMATS)}")
    return list(formats)


def load_gmt(path: Path) -> List[str]:
    """Read gene symbols from the first line of a GMT file (column 3 onward)."""
    with open(path, encoding="utf-8") as handle:
        fields = handle.readline().rstrip("\n").split("\t")
    genes = [g.strip() for g in fields[2:] if g.strip()]
    if not genes:
        raise ValueError(f"gene set is empty in {path}")
    return sorted(set(genes))


def load_cell_types(path: Path, tissues: List[str]) -> List[Tuple[str, str]]:
    """Read (tissue, cell_type) pairs in roster order, dropping duplicate rows."""
    roster = pd.read_csv(path, sep="\t", dtype=str)
    missing = {"tissue", "cell_type"} - set(roster.columns)
    if missing:
        raise ValueError(f"cell-types file {path} lacks column(s) {sorted(missing)}")
    roster = roster[["tissue", "cell_type"]].dropna()
    roster["tissue"] = roster["tissue"].str.strip()
    roster["cell_type"] = roster["cell_type"].str.strip()
    roster = roster.drop_duplicates()
    unknown = sorted(set(roster["tissue"]) - set(tissues))
    if unknown:
        raise ValueError(f"cell-types file {path} lists tissues not in --tissues: {unknown}")
    pairs = [(t, c) for t, c in roster.itertuples(index=False) if c]
    if not pairs:
        raise ValueError(f"no (tissue, cell_type) rows in {path}")
    return pairs


def comparison_key(design: str, contrast: List[str], tissue: str) -> str:
    """Compose the DEG comparison key for one tissue (e.g. WT_CKO_TRA.intestine_WT_vs_intestine_CKO)."""
    low = tissue.lower()
    return f"{design}.{low}_{contrast[0]}_vs_{low}_{contrast[1]}"


def load_deg_table(path: Path, comparison: str) -> pd.DataFrame:
    """Load one tissue's DEG table restricted to the requested comparison."""
    table = pd.read_csv(path, sep=",", dtype={"gene": str, "cell_type": str, "comparison": str})
    table = table[table["comparison"] == comparison].copy()
    if table.empty:
        keys = sorted(pd.read_csv(path, sep=",", usecols=["comparison"])["comparison"].astype(str).unique())
        raise ValueError(f"comparison '{comparison}' not found in {path}; available: {keys}")
    return table


def counter_root(pseudobulk_dir: Path, counter: str, tissue: str) -> Path:
    """Directory holding one tissue's pseudobulk_counts_gene / deg_pseudobulk_gene trees."""
    return pseudobulk_dir / tissue / counter if counter else pseudobulk_dir / tissue


def counts_path(pseudobulk_dir: Path, counter: str, tissue: str, cell_type: str) -> Path:
    """Path of one (tissue, cell_type) gene pseudobulk counts CSV."""
    token = cell_type.replace(" ", "_")
    return (counter_root(pseudobulk_dir, counter, tissue)
            / "pseudobulk_counts_gene" / f"{tissue}_{token}_counts.csv")


def group_samples(sample_groups: Dict[str, List[str]], contrast: List[str],
                  samples: List[str], label: str) -> Tuple[List[str], List[str]]:
    """Resolve control/experimental samples present in one counts table.

    Group lists may name every sample of the cohort (tissues often carry
    tissue-prefixed sample ids); names absent from ``samples`` are ignored.
    Both groups must contribute at least one sample that is present.
    """
    present = set(samples)
    resolved = []
    for group in contrast:
        if group not in sample_groups:
            raise ValueError(f"group '{group}' missing from --sample-groups")
        names = [str(s) for s in sample_groups[group] if str(s) in present]
        if not names:
            raise ValueError(f"no sample of --sample-groups group '{group}' found in {label}")
        resolved.append(names)
    return resolved[0], resolved[1]


def rank_test(tested: pd.Series, background: pd.Series) -> Tuple[float, float]:
    """Mann-Whitney U p-value and median log2FC shift of gene set vs background."""
    if len(tested) < 3 or len(background) < 3:
        return np.nan, np.nan
    _, pvalue = stats.mannwhitneyu(tested, background, alternative="two-sided")
    return float(pvalue), float(tested.median() - background.median())


def compute_cell_type(tissue: str, cell_type: str, geneset: List[str],
                      args: argparse.Namespace, sample_groups: Dict[str, List[str]],
                      deg_tables: Dict[str, pd.DataFrame]) -> Tuple[SummaryRow, pd.DataFrame, List[Dict[str, Any]]]:
    """Compute summary row, per-gene statistics and focal rows for one cell type."""
    label = f"{tissue}/{cell_type}"
    cpath = counts_path(Path(args.pseudobulk_dir), args.counter, tissue, cell_type)
    counts = pd.read_csv(cpath)
    universe = [c for c in counts.columns if c not in META_COLUMNS]
    genes = [g for g in geneset if g in set(universe)]
    if not genes:
        raise ValueError(f"no gene-set symbol found in the gene universe of {cpath}")
    control, experimental = group_samples(sample_groups, args.contrast, list(counts["sample"]), label)
    total = counts[universe].sum(axis=1)
    fraction = counts[genes].sum(axis=1) / total * 1e6
    is_control = counts["sample"].isin(control)
    is_experimental = counts["sample"].isin(experimental)
    if not is_control.any() or not is_experimental.any():
        raise ValueError(f"no counts rows for the configured contrast in {cpath}")
    c_cpm = float(fraction[is_control].mean())
    e_cpm = float(fraction[is_experimental].mean())

    deg = deg_tables[tissue]
    cell = deg[deg["cell_type"] == cell_type].copy()
    if cell.empty:
        raise ValueError(f"cell_type '{cell_type}' absent from the DEG table of {tissue}")
    deg_stats = cell[["gene", "baseMean", "log2FC", "lfcSE", "pval", "pval_adj", "significant"]].copy()
    deg_stats.insert(0, "cell_type", cell_type)
    deg_stats.insert(0, "tissue", tissue)
    in_set = cell["gene"].isin(set(geneset))
    expressed = cell["baseMean"] >= args.basemean_min
    tested = cell.loc[in_set & expressed, "log2FC"].dropna()
    background = cell.loc[~in_set & expressed, "log2FC"].dropna()
    mwu_p, shift = rank_test(tested, background)
    sig = cell[in_set & expressed & (cell["pval_adj"] < args.padj_cutoff)]

    row: SummaryRow = {
        "tissue": tissue, "cell_type": cell_type,
        "n_geneset_genes": len(genes),
        "n_geneset_detected_control": int((counts.loc[is_control, genes].sum(axis=0) > 0).sum()),
        "n_geneset_detected_experimental": int((counts.loc[is_experimental, genes].sum(axis=0) > 0).sum()),
        "cpm_control": c_cpm, "cpm_control_sd": float(fraction[is_control].std()),
        "cpm_experimental": e_cpm, "cpm_experimental_sd": float(fraction[is_experimental].std()),
        "log2ratio_experimental_vs_control": float(np.log2(e_cpm / c_cpm)),
        "n_geneset_tested": len(tested),
        "median_log2FC_geneset": float(tested.median()) if len(tested) else np.nan,
        "median_log2FC_bg": float(background.median()) if len(background) else np.nan,
        "shift_median_log2FC": shift,
        "frac_geneset_up": float((tested > 0).mean()) if len(tested) else np.nan,
        "mwu_p": mwu_p,
        "n_sig_geneset": len(sig),
        "n_sig_geneset_up": int((sig["log2FC"] > 0).sum()),
        "n_sig_geneset_down": int((sig["log2FC"] < 0).sum()),
        "n_strict_geneset": int((sig["log2FC"].abs() >= 1).sum()),
    }
    focal = build_focal_rows(tissue, cell_type, cell, counts, universe,
                             is_control, is_experimental, args.focal_genes)
    return row, deg_stats[deg_stats["gene"].isin(set(geneset))], focal


def build_focal_rows(tissue: str, cell_type: str, cell: pd.DataFrame, counts: pd.DataFrame,
                     universe: List[str], is_control: pd.Series, is_experimental: pd.Series,
                     focal_genes: List[str]) -> List[Dict[str, Any]]:
    """Collect raw counts and DEG statistics for the configured focal genes."""
    rows = []
    for gene in focal_genes:
        match = cell[cell["gene"] == gene]
        if match.empty:
            raise ValueError(f"focal gene '{gene}' absent from the DEG table of {tissue}/{cell_type}")
        entry = match.iloc[0]
        in_counts = gene in universe
        rows.append({
            "tissue": tissue, "cell_type": cell_type, "gene": gene,
            "baseMean": float(entry["baseMean"]),
            "log2FC": float(entry["log2FC"]),
            "pval_adj": float(entry["pval_adj"]) if pd.notna(entry["pval_adj"]) else np.nan,
            "counts_control": float(counts.loc[is_control, gene].sum()) if in_counts else np.nan,
            "counts_experimental": float(counts.loc[is_experimental, gene].sum()) if in_counts else np.nan,
        })
    return rows


def resolve_colors(tissues: List[str], overrides: Dict[str, str]) -> Dict[str, str]:
    """Assign one colour per tissue: explicit override > built-in default > fallback palette."""
    colors = {}
    for index, tissue in enumerate(tissues):
        if tissue in overrides:
            colors[tissue] = overrides[tissue]
        elif tissue in DEFAULT_TISSUE_COLORS:
            colors[tissue] = DEFAULT_TISSUE_COLORS[tissue]
        else:
            colors[tissue] = FALLBACK_COLORS[index % len(FALLBACK_COLORS)]
    return colors


def order_rows(summary: pd.DataFrame, tissues: List[str]) -> List[SummaryRow]:
    """Row order drawn top-to-bottom: tissue order, within tissue descending log2 ratio."""
    ordered = []
    for tissue in tissues:
        block = summary[summary["tissue"] == tissue].sort_values(
            "log2ratio_experimental_vs_control", ascending=False)
        ordered.extend(block.to_dict("records"))
    return ordered


def y_positions(count: int) -> np.ndarray:
    """Y coordinates with the first row on top (row index 0 -> highest y)."""
    return np.arange(count)[::-1]


def draw_paired(ax: Axes, rows: List[SummaryRow], colors: Dict[str, str],
                contrast: List[str]) -> None:
    """Draw the paired CPM panel (control hollow, experimental filled)."""
    y = y_positions(len(rows))
    for yi, row in zip(y, rows):
        color = colors[row["tissue"]]
        ax.plot([row["cpm_control"], row["cpm_experimental"]], [yi, yi], color=color,
                lw=1.0, alpha=0.65, zorder=1)
        ax.scatter([row["cpm_control"]], [yi], s=34, facecolors="white", edgecolors=color,
                   linewidths=1.1, zorder=3)
        ax.scatter([row["cpm_experimental"]], [yi], s=34, facecolors=color, edgecolors=color,
                   linewidths=0.6, zorder=3)
    values = [row[k] for row in rows for k in ("cpm_control", "cpm_experimental")]
    ax.set_xscale("log")
    ax.set_xlim(10 ** np.floor(np.log10(min(values) * 0.65)),
                10 ** np.ceil(np.log10(max(values) * 1.5)))
    ax.set_yticks(y)
    ax.set_yticklabels([row["cell_type"] for row in rows], fontsize=9.5)
    ax.set_ylim(-0.8, len(rows) - 0.2)
    ax.set_xlabel("KRAB-ZFP family counts (CPM, log scale)", fontsize=11)
    ax.tick_params(axis="both", length=3.5, width=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(handles=[
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white",
               markeredgecolor="black", markersize=6, label=contrast[0]),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="black",
               markeredgecolor="black", markersize=6, label=contrast[1]),
    ], loc="lower right", frameon=False, handletextpad=0.4)


def draw_ratio(ax: Axes, rows: List[SummaryRow], colors: Dict[str, str],
               contrast: List[str]) -> None:
    """Draw the log2 ratio panel (one lollipop per cell type)."""
    y = y_positions(len(rows))
    values = [row["log2ratio_experimental_vs_control"] for row in rows]
    for yi, row, value in zip(y, rows, values):
        color = colors[row["tissue"]]
        ax.plot([0, value], [yi, yi], color=color, lw=1.0, alpha=0.65, zorder=1)
        ax.scatter([value], [yi], s=34, facecolors=color, edgecolors=color, linewidths=0.6, zorder=3)
    ax.axvline(0, color="black", lw=0.8)
    limit = max(abs(v) for v in values) + 0.45
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-0.8, len(rows) - 0.2)
    ax.tick_params(labelleft=False)
    ax.set_xlabel(f"log2({contrast[1]} / {contrast[0]}), CPM", fontsize=11)
    ax.tick_params(axis="both", length=3.5, width=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def add_tissue_labels(fig: Figure, ax: Axes, rows: List[SummaryRow],
                      colors: Dict[str, str], tissues: List[str], x_figure: float) -> None:
    """Annotate tissue blocks on the left margin and separate them with rules."""
    transform = blended_transform_factory(fig.transFigure, ax.transData)
    y_of = {id(row): yi for yi, row in zip(y_positions(len(rows)), rows)}
    for tissue in tissues:
        ys = [y_of[id(row)] for row in rows if row["tissue"] == tissue]
        fig.text(x_figure, float(np.mean(ys)), tissue, transform=transform,
                 rotation=90, va="center", ha="center", fontsize=10.5,
                 color=colors[tissue], fontweight="bold")
        if tissue != tissues[0]:
            ax.axhline(max(ys) + 0.5, color="0.82", lw=0.7, zorder=0)


def build_expression_figure(rows: List[SummaryRow], colors: Dict[str, str],
                            tissues: List[str], contrast: List[str]) -> Figure:
    """Two-panel figure: paired CPM (left) and log2 ratio (right)."""
    fig, (ax_left, ax_right) = plt.subplots(
        1, 2, figsize=(8.6, 6.4), sharey=True,
        gridspec_kw=dict(width_ratios=[1.35, 1.0], wspace=0.08))
    draw_paired(ax_left, rows, colors, contrast)
    draw_ratio(ax_right, rows, colors, contrast)
    add_tissue_labels(fig, ax_left, rows, colors, tissues, 0.035)
    fig.subplots_adjust(left=0.33, right=0.985, top=0.97, bottom=0.115)
    return fig


def build_panel_figure(rows: List[SummaryRow], colors: Dict[str, str],
                       tissues: List[str], contrast: List[str]) -> Figure:
    """Single-panel figure (paired CPM only)."""
    fig, ax = plt.subplots(figsize=(6.0, 7.0))
    draw_paired(ax, rows, colors, contrast)
    add_tissue_labels(fig, ax, rows, colors, tissues, 0.026)
    fig.subplots_adjust(left=0.405, right=0.975, top=0.985, bottom=0.075)
    return fig


def save_figure(fig: Figure, out_dir: Path, basename: str,
                formats: List[str], dpi: int) -> List[Path]:
    """Save the figure in every requested format and return the paths."""
    paths = []
    for fmt in formats:
        path = out_dir / f"{basename}.{fmt}"
        if fmt in ("pgf", "raw", "rgba"):
            fig.savefig(path)
        else:
            fig.savefig(path, dpi=dpi)
        paths.append(path)
    plt.close(fig)
    return paths


def write_tables(out_dir: Path, summary: pd.DataFrame, stats_all: pd.DataFrame,
                 deg_sig: pd.DataFrame, focal: pd.DataFrame) -> None:
    """Write the four TSV deliverables."""
    summary.to_csv(out_dir / SUMMARY_TABLE, sep="\t", index=False)
    stats_all.to_csv(out_dir / STATS_TABLE, sep="\t", index=False)
    deg_sig.to_csv(out_dir / DEG_TABLE, sep="\t", index=False)
    focal.to_csv(out_dir / FOCAL_TABLE, sep="\t", index=False)


def run_analysis(args: argparse.Namespace, logger: logging.Logger) -> None:
    """Compute all cell types, write tables and both figure layouts."""
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    formats = validate_formats(args.formats)
    sample_groups = json.loads(args.sample_groups)
    tissue_colors = json.loads(args.tissue_colors)
    geneset = load_gmt(Path(args.geneset))
    roster = load_cell_types(Path(args.cell_types), list(args.tissues))
    deg_tables = {
        tissue: load_deg_table(
            counter_root(Path(args.pseudobulk_dir), args.counter, tissue)
            / "deg_pseudobulk_gene" / "all_pseudobulk_DEG.csv",
            comparison_key(args.design, list(args.contrast), tissue))
        for tissue in args.tissues
    }
    logger.info(f"gene set: {len(geneset)} symbols; cell types: {len(roster)}; "
                f"contrast: {args.contrast[0]} vs {args.contrast[1]}")

    summary_rows, stats_frames, focal_rows = [], [], []
    for tissue, cell_type in roster:
        row, stats_frame, focal = compute_cell_type(
            tissue, cell_type, geneset, args, sample_groups, deg_tables)
        summary_rows.append(row)
        stats_frames.append(stats_frame)
        focal_rows.extend(focal)
    summary = pd.DataFrame(summary_rows)
    stats_all = pd.concat(stats_frames, ignore_index=True)
    deg_sig = stats_all[stats_all["pval_adj"] < args.padj_cutoff].sort_values(
        ["tissue", "cell_type", "pval_adj", "log2FC"])
    focal = pd.DataFrame(focal_rows)
    write_tables(out_dir, summary, stats_all, deg_sig, focal)

    rows = order_rows(summary, list(args.tissues))
    colors = resolve_colors(list(args.tissues), tissue_colors)
    fig_expression = build_expression_figure(rows, colors, list(args.tissues), list(args.contrast))
    save_figure(fig_expression, out_dir, args.basename, formats, args.dpi)
    fig_panel = build_panel_figure(rows, colors, list(args.tissues), list(args.contrast))
    save_figure(fig_panel, out_dir, args.basename + "_panel", formats, args.dpi)
    logger.info(f"significant gene-set rows (padj < {args.padj_cutoff}): {len(deg_sig)}")
    logger.info(f"outputs written to {out_dir}")


def main(argv: Optional[List[str]] = None) -> None:
    """Parse arguments, configure logging and run the analysis."""
    args = parse_args(argv)
    logger = setup_logger("krab_zfp_quant", stream=sys.stdout)
    logger.info(f"pseudobulk_dir={args.pseudobulk_dir} out_dir={args.out_dir}")
    run_analysis(args, logger)


if __name__ == "__main__":
    main()
