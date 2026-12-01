#!/usr/bin/env python3
"""ORA vs GSEA focus figure for one pseudobulk DEG unit and one gene set.

Combines three products for a configured focus gene set:
  1. ORA (hypergeometric) of the set against the unit's up/down gene lists
     (lists produced by go-kegg.r via function_pseudobulk_go), tested for
     every GMT set with BH per direction;
  2. a gsea.r/gseapy-style GSEA stack (running weighted-KS ES, hit barcode,
     gradient bar, sign-graded rank metric) drawn in the SAME ranking
     convention as gsea.r/--value-col, annotated with the NES/padj read
     from the unit's fgsea table (gsea.csv of function_pseudobulk_gsea);
  3. a volcano highlighting the set members, with the significantly
     up/down set members (ORA hits) name-labelled via a collision-free
     ladder in a right-side gutter.

Figure variants selectable via --figures (default: all three; each is
saved as <out>/<figure>.<fmt>):
  ora_vs_gsea   the GSEA stack (ES curve + hit barcode + gradient bar +
                rank metric) beside the volcano, annotated with the
                fgsea NES/padj read from gsea.csv (unchanged legacy view);
  single_panel  one volcano panel with a set-membership barcode strip and
                a log2FC density strip (set vs all genes) on top; no ES
                curve and no GSEA statistic is drawn, the ORA result
                (k/K, padj) is annotated instead;
  rank_aligned  top: the rank-ordered ranking-metric landscape with set
                members overlaid (ORA hits red, gutter-labelled), bottom:
                the set-membership barcode on the same rank x axis; the
                ORA result is annotated, no GSEA statistic is drawn.

House spec: no in-figure titles/footnotes, one figure-level legend,
no clipped labels; missing values (pval_adj NA) are never drawn;
pval_adj=0 (numeric underflow) is drawn as a finite lower bound above
every real point; label collisions, text-vs-curve overlap and edge
clipping are checked programmatically after drawing.

The ``setup_logger`` below is copied verbatim from
``src/common/util/LogUtil`` (module bin scripts are self-contained,
modules/modules.md 脚本撰写规范 #0).

Usage:
  python ora_vs_gsea.py -i <contrast>_<cell_type>_DEG.csv \
      -u up_genes.txt -d down_genes.txt -g geneset.gmt \
      -s KEGG_CELLULAR_SENESCENCE --legend-prefix Senescence \
      -c GSEA/gsea.csv --value-col stat -o <outdir> -f png -f pdf --dpi 300
  # only the two de-inference views (no GSEA statistic figures):
  python ora_vs_gsea.py ... -F single_panel rank_aligned
"""
import argparse
import logging as _logging
import os
import sys
from typing import Any, Dict, List, Optional as _Optional, Set, TextIO as _TextIO, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.collections as mcoll
import matplotlib.pyplot as plt
import matplotlib.text as mtext
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import gaussian_kde, hypergeom


def setup_logger(
    logger_name: str,
    level: int = _logging.INFO,
    log_file: _Optional[str] = None,
    stream: _Optional[_TextIO] = None,
) -> _logging.Logger:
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
    logger = _logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()

    fmt = _logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    if log_file:
        file_handler = _logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        logger.addHandler(file_handler)

    stream_handler = _logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    logger.addHandler(stream_handler)

    return logger


logger = setup_logger("ora_vs_gsea", stream=sys.stdout)

RED = "#D73027"
BLUE = "#4575B4"
GREY = "#C4C4C4"
DARK = "#333333"
STAT_BBOX = dict(facecolor="white", alpha=0.75, edgecolor="none", pad=1.5)
LEGAL_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff",
                 "jpg", "jpeg", "pgf", "raw", "rgba")
FIGURE_NAMES = ("ora_vs_gsea", "single_panel", "rank_aligned")

def normalize_figures(values: _Optional[List[str]]) -> List[str]:
    """Normalize --figures input: multi-token and comma-separated forms.

    Keeps first-seen order, drops duplicates, rejects unknown names.

    Parameters
    ----------
    values : list of str or None
        Raw argparse values (``-F a b`` and ``-F a,b`` both accepted).

    Returns
    -------
    list of str
        Unique legal figure names, non-empty.

    Raises
    ------
    ValueError
        On an unknown name or an empty selection.
    """
    items: List[str] = []
    for v in values or []:
        items.extend(x.strip() for x in str(v).split(",") if x.strip())
    seen: List[str] = []
    for x in items:
        if x not in FIGURE_NAMES:
            raise ValueError(
                f"unknown figure {x!r}; legal values: {' '.join(FIGURE_NAMES)}")
        if x not in seen:
            seen.append(x)
    if not seen:
        raise ValueError(
            f"--figures must name at least one of: {' '.join(FIGURE_NAMES)}")
    return seen


def parse_args(argv: List[str]) -> argparse.Namespace:
    """Parse CLI arguments (unit inputs, focus set, ranking convention)."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--deg", required=True,
                        help="pseudobulk DEG table "
                             "(<contrast>_<cell_type>_DEG.csv)")
    parser.add_argument("-u", "--up", required=True,
                        help="up-regulated gene list (up_genes.txt)")
    parser.add_argument("-d", "--down", required=True,
                        help="down-regulated gene list (down_genes.txt)")
    parser.add_argument("-g", "--gmt", required=True,
                        help="GMT gene-set file")
    parser.add_argument("-s", "--set", required=True, dest="set_name",
                        help="focus gene-set name inside the GMT")
    parser.add_argument("-c", "--gsea-csv", required=True,
                        help="fgsea result table (GSEA/gsea.csv of "
                             "function_pseudobulk_gsea) for NES/padj")
    parser.add_argument("--gene-col", default="gene",
                        help="gene column of the DEG table (default: gene)")
    parser.add_argument("--value-col", default="stat",
                        help="ranking column; must match the fgsea run's "
                             "gsea.value_col (default: stat)")
    parser.add_argument("--legend-prefix", default="Gene-set",
                        help="legend wording for set members, e.g. "
                             "'Senescence' (default: Gene-set)")
    parser.add_argument("-o", "--out", required=True,
                        help="output directory")
    parser.add_argument("-f", "--format", action="append", dest="formats",
                        default=None,
                        help="figure format, repeatable (default: png); "
                             f"legal values: {' '.join(LEGAL_FORMATS)}")
    parser.add_argument("--dpi", type=int, default=300,
                        help="figure DPI (default: 300)")
    parser.add_argument("-F", "--figures", nargs="+",
                        default=list(FIGURE_NAMES), metavar="NAME",
                        help="figure variants to render (multi-token or "
                             "comma-separated): " + " ".join(FIGURE_NAMES) +
                             " (default: all three)")
    parser.add_argument("-l", "--log", default="",
                        help="optional log file path (also logs to stdout)")
    args = parser.parse_args(argv)
    bad = [f for f in (args.formats or ["png"]) if f not in LEGAL_FORMATS]
    if bad:
        parser.error(f"illegal format(s) {bad}; legal values: "
                     f"{' '.join(LEGAL_FORMATS)}")
    try:
        args.figures = normalize_figures(args.figures)
    except ValueError as e:
        parser.error(str(e))
    return args


def load_gmt(path: str) -> Dict[str, Set[str]]:
    """Parse a GMT file into {set_name: set(gene symbols)}."""
    sets: Dict[str, Set[str]] = {}
    with open(path) as fh:
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[0]:
                sets[parts[0]] = set(parts[2:])
    return sets


def load_gene_list(path: str) -> Set[str]:
    """Read a whitespace-separated gene list (empty file -> empty set)."""
    with open(path) as fh:
        return set(fh.read().split())


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment (monotone step-up)."""
    n = len(pvals)
    if n == 0:
        return pvals
    order = np.argsort(pvals)
    ranked = pvals[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.minimum(ranked, 1.0)
    return adj


def compute_ora(gmt: Dict[str, Set[str]], universe: Set[str], up: Set[str],
                down: Set[str], set_name: str,
                logger: _logging.Logger) -> pd.DataFrame:
    """Hypergeometric ORA of every GMT set vs up/down lists, BH per direction.

    Universe = genes of the DEG table. Returns tidy rows; the focus set is
    flagged in the ``focus`` column.
    """
    rows: List[Dict[str, Any]] = []
    for direction, gene_list in (("up", up), ("down", down)):
        lst = gene_list & universe
        tested = []
        for name, members in gmt.items():
            K_set = members & universe
            k = len(K_set & lst)
            pval = (float(hypergeom.sf(k - 1, len(universe), len(K_set),
                                       len(lst))) if k > 0 else 1.0)
            tested.append((name, k, len(K_set), len(lst), len(universe), pval))
        padj = bh_adjust(np.array([t[5] for t in tested]))
        for (name, k, K, n, N, pval), q in zip(tested, padj):
            rows.append({
                "set": name, "direction": direction,
                "k": k, "K": K, "n": n, "N": N,
                "GeneRatio": f"{k}/{n}", "BgRatio": f"{K}/{N}",
                "pvalue": pval, "padj": q,
                "focus": name == set_name,
            })
    res = pd.DataFrame(rows)
    logger.info(f"ORA tested {len(gmt)} sets x 2 directions; "
                f"focus rows: {int(res['focus'].sum())}")
    return res


def nes_annotation(gsea_csv: str, set_name: str,
                   logger: _logging.Logger) -> str:
    """Build 'NES = .., padj = ..' from the fgsea table (never hand-typed)."""
    fg = pd.read_csv(gsea_csv, sep=None, engine="python")
    row = fg.loc[fg["pathway"] == set_name]
    if row.empty:
        logger.warning(f"{set_name} absent from {gsea_csv} "
                       "(size-filtered by fgsea?); annotating NA")
        return "NES = NA (set not tested)"
    r = row.iloc[0]
    if pd.isna(r.get("NES")) or pd.isna(r.get("padj")):
        return "NES = NA (set not tested)"
    return f"NES = {r['NES']:.3f}, padj = {r['padj']:.3g}"


def ora_annotation(ora: pd.DataFrame, set_name: str,
                   logger: _logging.Logger) -> str:
    """Build 'ORA: k/K, padj = ..' from the focus up-row (never hand-typed)."""
    row = ora[ora["set"].eq(set_name) & ora["direction"].eq("up")
              & ora["focus"].astype(bool)]
    if row.empty:
        logger.warning(f"{set_name} has no focus up-row in the ORA table; "
                       f"annotating NA")
        return "ORA: NA (set not tested)"
    r = row.iloc[0]
    return f"ORA: {int(r['k'])}/{int(r['K'])}, padj = {r['padj']:.3g}"


def rank_genes(deg: pd.DataFrame, gene_col: str,
               value_col: str) -> pd.DataFrame:
    """fgsea/gsea.r ranking convention: average duplicate genes, rank desc.

    Missing ranking values are dropped first. Returns one row per gene
    sorted by ``value_col`` descending with a 1-based ``rank`` column.
    """
    agg_map: Dict[str, Tuple[str, str]] = {}
    for c in ("log2FC", "stat", value_col):
        agg_map[c] = (c, "mean")
    agg_map["pval"] = ("pval", "min")
    agg_map["pval_adj"] = ("pval_adj", "min")
    ranked = (deg.dropna(subset=[value_col])
                 .groupby(gene_col, as_index=False).agg(**agg_map)
                 .sort_values(value_col, ascending=False)
                 .reset_index(drop=True))
    ranked["rank"] = ranked.index + 1
    return ranked


def running_es(ranked: pd.DataFrame, value_col: str,
               geneset: Set[str]) -> Tuple[np.ndarray, int, float, int]:
    """Weighted-KS running enrichment score (gsea.r formula).

    Hit increment = |value| / sum|value| over hits; miss increment =
    -1 / (N - n_hits). Returns (running, peak_index, es, n_hits); raises
    ValueError when the set overlaps the ranked list in fewer than 2 genes.
    """
    hits = ranked["in_set"].values
    w = np.abs(ranked[value_col].values)
    n_hit = int(hits.sum())
    if n_hit < 2:
        raise ValueError(f"set overlaps the ranked list in {n_hit} gene(s); "
                         "need >= 2 for an ES curve")
    running = np.cumsum(
        np.where(hits, w / w[hits].sum(), -1.0 / int((~hits).sum())))
    peak = int(np.argmax(np.abs(running)))
    return running, peak, float(running[peak]), n_hit


def draw_gsea_stack(fig: plt.Figure, ranked: pd.DataFrame,
                    running: np.ndarray, peak: int, es: float,
                    value_col: str,
                    nes_txt: str) -> Tuple[Any, Any, Any, Any]:
    """gsea.r/gseapy-style left stack: ES curve, hit barcode, gradient bar,
    sign-graded rank metric. Returns the four axes (es, hits, bar, rank)."""
    N = len(ranked)
    x = np.arange(1, N + 1)
    hits = ranked["in_set"].values
    gs = fig.add_gridspec(4, 2, width_ratios=[1.35, 1.0],
                          height_ratios=[2.3, 0.55, 0.16, 1.1],
                          hspace=0.10, wspace=0.26,
                          left=0.065, right=0.985, top=0.87, bottom=0.155)
    ax_es = fig.add_subplot(gs[0, 0])
    ax_hit = fig.add_subplot(gs[1, 0], sharex=ax_es)
    ax_bar = fig.add_subplot(gs[2, 0], sharex=ax_es)
    ax_rank = fig.add_subplot(gs[3, 0], sharex=ax_es)

    ax_es.plot(x, running, color="#D62728", lw=1.2, zorder=3)
    ax_es.axhline(0, color="#666666", lw=0.6, ls="--", zorder=1)
    ax_es.axvline(peak, color="#7F7F7F", lw=0.6, ls=":", zorder=1)
    ann_xy, ann_ha = ((0.98, 0.95), "right") if es >= 0 else ((0.02, 0.95), "left")
    ax_es.annotate(nes_txt, xy=ann_xy, xycoords="axes fraction",
                   fontsize=9, color=DARK, ha=ann_ha, va="top")
    ax_es.set_ylabel("Enrichment score")
    ax_es.set_xlim(0, N + 1)
    ax_es.set_ylim(min(running.min() * 1.25, -0.02), es * 1.3 if es >= 0
                   else 0.02, auto=False)
    ax_es.tick_params(labelbottom=False)
    ax_es.spines[["top", "right"]].set_visible(False)

    ax_hit.vlines(ranked.loc[hits, "rank"], 0, 1, color="black", lw=0.6)
    ax_hit.set_ylim(0, 1)
    ax_hit.set_yticks([])
    ax_hit.tick_params(labelbottom=False)
    ax_hit.spines[:].set_visible(False)

    cmap = LinearSegmentedColormap.from_list("gsea_grad", [BLUE, "#E8E8E8", RED])
    grad = np.linspace(1, -1, 512).reshape(1, -1)
    ax_bar.imshow(grad, aspect="auto", cmap=cmap,
                  extent=[0.5, N + 0.5, 0, 1], interpolation="bilinear")
    ax_bar.set_yticks([])
    ax_bar.tick_params(labelbottom=False)
    ax_bar.spines[:].set_visible(False)

    score = ranked[value_col].values
    m = np.abs(score).max()
    norm = TwoSlopeNorm(vmin=-m, vcenter=0, vmax=m)
    segs = [((xi, 0), (xi, yi)) for xi, yi in zip(x, score)]
    ax_rank.add_collection(mcoll.LineCollection(
        segs, colors=cmap(norm(score)), linewidths=1.0, zorder=2))
    ax_rank.axhline(0, color="#666666", lw=0.6, zorder=3)
    ax_rank.set_ylim(score.min() * 1.15, score.max() * 1.35)
    ax_rank.set_ylabel("Rank metric")
    ax_rank.set_xlabel("Rank in ordered dataset")
    ticks = [t for t in (1, 5000, 10000, N) if t <= N]
    ax_rank.set_xticks(ticks)
    ax_rank.set_xticklabels([f"{t:,}" for t in ticks])
    ax_rank.spines[["top", "right"]].set_visible(False)
    ax_rank.annotate("Positive", xy=(0.015, 0.06), xycoords="axes fraction",
                     fontsize=8.5, color=RED, ha="left", va="bottom")
    ax_rank.annotate("Negative", xy=(0.985, 0.06), xycoords="axes fraction",
                     fontsize=8.5, color=BLUE, ha="right", va="bottom")
    return ax_es, ax_hit, ax_bar, ax_rank


def draw_volcano(ax_v: Any, ranked: pd.DataFrame,
                 logger: _logging.Logger) -> None:
    """Volcano (ORA side) with a collision-free label ladder for ORA hits.

    Missing pval_adj values are never drawn; pval_adj=0 (numeric
    underflow) is drawn as a finite lower bound above every real point.
    """
    deg_v = ranked.copy()
    deg_v["y"] = np.nan
    finite = deg_v[deg_v["pval_adj"] > 0]
    y_finite = -np.log10(finite["pval_adj"])
    y_top = float(y_finite.max())
    deg_v.loc[finite.index, "y"] = y_finite
    under = deg_v[deg_v["pval_adj"] == 0]
    deg_v.loc[under.index, "y"] = y_top + 0.25
    v = deg_v.dropna(subset=["y"])
    bg = v[~v["in_set"]]
    ns_set = v[v["in_set"] & ~v["ora_hit"]]
    hi_set = v[v["in_set"] & v["ora_hit"]]
    ax_v.scatter(bg["log2FC"], bg["y"], s=4, color=GREY, lw=0, rasterized=True)
    ax_v.scatter(ns_set["log2FC"], ns_set["y"], s=11, color=BLUE, lw=0)
    ax_v.scatter(hi_set["log2FC"], hi_set["y"], s=30, color=RED, lw=0)
    ax_v.axvline(1.0, color="grey", lw=0.7, ls="--")
    ax_v.axvline(-1.0, color="grey", lw=0.7, ls="--")
    ax_v.axhline(-np.log10(0.05), color="grey", lw=0.7, ls="--")
    ax_v.set_xlabel("log2 fold change")
    ax_v.set_ylabel("-log10(padj)")
    ax_v.set_ylim(-0.3, y_top + 1.3)
    ax_v.spines[["top", "right"]].set_visible(False)

    fig = ax_v.figure
    fig.canvas.draw()
    rend_l = fig.canvas.get_renderer()
    hi = hi_set.sort_values("y", ascending=False).reset_index(drop=True)
    x_data_max = max(v["log2FC"].max(),
                     hi_set["log2FC"].max() if len(hi_set) else 0)
    gutter = 1.15
    ax_v.set_xlim(v["log2FC"].min() - 0.4, x_data_max + gutter)

    ax_h_px = ax_v.get_window_extent(rend_l).height
    gap = 13.0 / ax_h_px
    y_lo, y_hi = ax_v.get_ylim()
    fr = (hi["y"] - y_lo) / (y_hi - y_lo)
    f_lab = list(fr)
    for i in range(1, len(f_lab)):
        if f_lab[i - 1] - f_lab[i] < gap:
            f_lab[i] = f_lab[i - 1] - gap
    if f_lab and f_lab[-1] < 0.02:
        shift = 0.02 - f_lab[-1]
        f_lab = [min(f + shift, 0.98) for f in f_lab]
    for i in range(len(f_lab) - 2, -1, -1):
        if f_lab[i] - f_lab[i + 1] < gap:
            f_lab[i] = f_lab[i + 1] + gap

    x_lab = x_data_max + 0.12
    for (_, r), fl in zip(hi.iterrows(), f_lab):
        ax_v.annotate(
            r["gene"], xy=(r["log2FC"], r["y"]),
            xytext=(x_lab, y_lo + fl * (y_hi - y_lo)),
            fontsize=7.5, color="#8B2620", ha="left", va="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#B08080",
                            shrinkA=1, shrinkB=2))

    fig.canvas.draw()
    rend_l2 = fig.canvas.get_renderer()
    inv = ax_v.transData.inverted()
    widest = 0.0
    for t in ax_v.texts:
        bb = mtext.Text.get_window_extent(t, rend_l2)
        p0 = inv.transform((bb.x0, bb.y0))
        p1 = inv.transform((bb.x1, bb.y1))
        widest = max(widest, p1[0] - p0[0])
    ax_v.set_xlim(v["log2FC"].min() - 0.4, x_lab + widest + 0.12)

    xt = [t for t in range(int(np.floor(v["log2FC"].min())),
                           int(np.floor(v["log2FC"].max())) + 1)
          if t <= x_data_max - 0.3]
    ax_v.set_xticks(xt if xt else [0])


def class_legend_handles(legend_prefix: str) -> List[plt.Line2D]:
    """Shared three-class legend handles (ORA hits / other set / background)."""
    return [
        plt.Line2D([], [], marker="o", ls="", ms=6, color=RED,
                   label=f"{legend_prefix} genes in up-regulated list "
                         f"(ORA hits)"),
        plt.Line2D([], [], marker="o", ls="", ms=5, color=BLUE,
                   label=f"Other {legend_prefix.lower()} set genes"),
        plt.Line2D([], [], marker="o", ls="", ms=4, color=GREY,
                   label="Other genes"),
    ]


def figure_legend(fig: plt.Figure, legend_prefix: str) -> float:
    """Place the shared class legend above the panels.

    Returns the legend's lower edge as a figure fraction, so gridspecs can
    start just below it (no legend-on-data overlap).
    """
    lg = fig.legend(handles=class_legend_handles(legend_prefix),
                    loc="upper center", ncol=3, frameon=False, fontsize=8.5,
                    bbox_to_anchor=(0.5, 1.0))
    fig.canvas.draw()
    bb = lg.get_window_extent(fig.canvas.get_renderer())
    return bb.y0 / fig.bbox.y1


def save_figure(fig: plt.Figure, out_base: str, formats: List[str],
                dpi: int, logger: _logging.Logger) -> None:
    """Save the figure in every requested format and log the products."""
    for fmt in formats:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi)
    logger.info(f"saved figure: {out_base}.{formats[0]}"
                + (f" (+{len(formats) - 1} more)" if len(formats) > 1 else ""))


def hide_strip_axis(ax: Any) -> None:
    """Style a thin shared-x strip: no y ticks, no spines, no x labels."""
    ax.set_autoscale_on(False)
    ax.set_yticks([])
    ax.tick_params(labelbottom=False)
    ax.spines[:].set_visible(False)


def collect_texts(fig: plt.Figure) -> Tuple[List[Tuple[str, Any]], Any]:
    """Visible texts with text-only bboxes; phantom ticks are skipped.

    Annotation extents exclude the leader arrow (unbound Text call). Tick
    labels outside the axis view interval exist as objects but are never
    drawn, so they are filtered out before collision checks.
    """
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    texts: List[Tuple[str, Any]] = []
    for ax in fig.axes:
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        cands = list(ax.texts)
        for t in ax.get_xticklabels():
            if t.get_text() and xlim[0] <= t.get_position()[0] <= xlim[1]:
                cands.append(t)
        for t in ax.get_yticklabels():
            if t.get_text() and ylim[0] <= t.get_position()[1] <= ylim[1]:
                cands.append(t)
        cands += [ax.xaxis.label, ax.yaxis.label]
        for t in cands:
            if t.get_text() and t.get_visible():
                texts.append((t.get_text(),
                              mtext.Text.get_window_extent(t, rend)))
    for lg in fig.legends:
        for t in lg.get_texts():
            texts.append((t.get_text(), mtext.Text.get_window_extent(t, rend)))
    return texts, rend


def verify_texts(fig: plt.Figure, tag: str, gene_labels: List[str],
                 logger: _logging.Logger) -> None:
    """Layout checks for the new variants: collisions, bounds, label counts.

    Every gene label must appear exactly once (duplicate labels are a
    placement leak), and the minimum edge gap between gene labels is
    reported so crowded stacks stay visible in the log.
    """
    texts, _rend = collect_texts(fig)
    fb = fig.bbox
    names = set(gene_labels)
    outside = [s for s, bb in texts
               if not (bb.x0 >= -1 and bb.x1 <= fb.x1 + 1
                       and bb.y0 >= -1 and bb.y1 <= fb.y1 + 1)]
    overlaps = [(s1, s2) for i, (s1, b1) in enumerate(texts)
                for (s2, b2) in texts[i + 1:] if b1.overlaps(b2)]
    gboxes = [(s, bb) for s, bb in texts if s in names]
    bad_counts = {g: sum(1 for s, _ in gboxes if s == g) for g in names}
    bad_counts = {g: c for g, c in bad_counts.items() if c != 1}
    min_gap = float("inf")
    for i, (_s1, b1) in enumerate(gboxes):
        for _s2, b2 in gboxes[i + 1:]:
            dx = max(b2.x0 - b1.x1, b1.x0 - b2.x1, 0.0)
            dy = max(b2.y0 - b1.y1, b1.y0 - b2.y1, 0.0)
            min_gap = min(min_gap, (dx * dx + dy * dy) ** 0.5)
    gap_txt = f"{min_gap:.1f}" if min_gap < float("inf") else "n/a"
    logger.info(
        f"[{tag}] texts={len(texts)} | outside={outside or 'none'} | "
        f"overlaps={overlaps or 'none'} | "
        f"gene_label_count_bad={bad_counts or 'none'} | "
        f"min_gene_label_gap_px={gap_txt}")


def label_hits_gutter(fig: plt.Figure, ax: Any,
                      hit: pd.DataFrame, value_col: str) -> List[Any]:
    """Gutter ladder labels for the ORA hits of the rank panel.

    The hits form one tight monotone diagonal cluster (top ranks of a
    metric-sorted list), so nearest-point offsets always collide. The
    panel's upper-right beyond the hit cluster is empty, so labels stack
    there volcano-gutter style: one vertical column, non-crossing leaders,
    3 px edge gap at 100 dpi draw scale, step auto-shrinks to fit below
    the ORA annotation / legend.

    Returns
    -------
    list of matplotlib.text.Annotation
        The placed labels.
    """
    pts = hit.sort_values("rank").reset_index(drop=True)
    if pts.empty:
        return []
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    inv = ax.transData.inverted()
    x_lab = x0 + 0.205 * (x1 - x0)
    pxy = ax.transData.transform(pts[["rank", value_col]].values)
    probe = ax.text(0, 0, "SERPINE1", fontsize=7.5)
    th = probe.get_window_extent(rend).height
    probe.remove()
    n = len(pts)
    top_lim = ax.transData.transform((0.0, y1))[1] - 2.0 - th / 2
    bot_lim = ax.transData.transform((0.0, max(1.15, y0)))[1] + 4.0 + th / 2
    band = top_lim - bot_lim
    step = th + 3.0
    if (n - 1) * step + th > band:
        step = max((band - th) / (n - 1), th)
    lab_px = [bot_lim + (n - 1 - i) * step for i in range(n)]
    kept = []
    for (_, r), y_lab in zip(pts.iterrows(), lab_px):
        y_lab_data = inv.transform((0.0, y_lab))[1]
        kept.append(ax.annotate(
            r["gene"], xy=(r["rank"], r[value_col]),
            xytext=(x_lab, y_lab_data),
            fontsize=7.5, color="#8B2620", ha="left", va="center", zorder=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#B08080",
                            shrinkA=1, shrinkB=3)))
    return kept


def draw_single_panel(ranked: pd.DataFrame, ora_txt: str,
                      legend_prefix: str, out_base: str,
                      formats: List[str], dpi: int,
                      logger: _logging.Logger) -> None:
    """Volcano + set barcode + log2FC density strips in one panel group.

    The volcano carries the gene-level evidence (draw_volcano); the top
    barcode strip locates every set member on the same log2FC axis and the
    density strip contrasts the set's log2FC distribution against all
    genes (descriptive set-level shift). No GSEA statistic is drawn; the
    ORA result is annotated instead.
    """
    mem = ranked[ranked["in_set"]]
    hit = mem[mem["ora_hit"]]
    oth = mem[~mem["ora_hit"]]
    fig = plt.figure(figsize=(8.6, 6.2))
    top = figure_legend(fig, legend_prefix) - 0.022
    gs = fig.add_gridspec(3, 1, height_ratios=[0.45, 0.125, 1.0], hspace=0.13,
                          left=0.13, right=0.97, top=top, bottom=0.135)
    ax_main = fig.add_subplot(gs[2])
    ax_bc = fig.add_subplot(gs[1], sharex=ax_main)
    ax_den = fig.add_subplot(gs[0], sharex=ax_main)

    draw_volcano(ax_main, ranked, logger)
    ax_main.text(0.02, 0.96, ora_txt, transform=ax_main.transAxes,
                 fontsize=9, color=DARK, ha="left", va="top",
                 bbox=STAT_BBOX, zorder=7)
    for ax in (ax_bc, ax_den):
        hide_strip_axis(ax)
    ax_bc.vlines(oth["log2FC"], 0, 1, color=BLUE, lw=0.8)
    ax_bc.vlines(hit["log2FC"], 0, 1, color=RED, lw=1.4)
    ax_bc.set_ylim(0, 1)

    if len(mem) >= 2:
        x0, x1 = ax_main.get_xlim()
        xg = np.linspace(x0, x1, 800)
        k_all = gaussian_kde(ranked["log2FC"].values)(xg)
        k_set = gaussian_kde(mem["log2FC"].values)(xg)
        ax_den.plot(xg, k_all, color=GREY, lw=1.0)
        ax_den.plot(xg, k_set, color=BLUE, lw=1.0)
        ax_den.set_ylim(0, max(k_all.max(), k_set.max()) * 1.5)
        ig, ib = int(np.argmax(k_all)), int(np.argmax(k_set))
        ax_den.annotate("All genes", xy=(xg[ig], k_all[ig]), xytext=(-8, 7),
                        textcoords="offset points", fontsize=7.5,
                        color="#555555", ha="right", va="bottom")
        ax_den.annotate(f"{legend_prefix} set", xy=(xg[ib], k_set[ib]),
                        xytext=(8, 7), textcoords="offset points",
                        fontsize=7.5, color=BLUE, ha="left", va="bottom")
    else:
        logger.warning(f"set has {len(mem)} ranked member(s); "
                       f"density strip skipped")

    save_figure(fig, out_base, formats, dpi, logger)
    verify_texts(fig, "single_panel", list(hit["gene"]), logger)
    plt.close(fig)


def draw_rank_aligned(ranked: pd.DataFrame, ora_txt: str,
                      legend_prefix: str, value_col: str, out_base: str,
                      formats: List[str], dpi: int,
                      logger: _logging.Logger) -> None:
    """Rank-aligned metric landscape + set barcode on one shared rank axis.

    Top: every gene's ranking metric as thin grey stems with the set
    members overlaid (ORA hits red and gutter-labelled, other members
    blue); bottom: the set-membership barcode at the same ranks. The
    figure locates set members in the ranked transcriptome and carries no
    GSEA statistic; the ORA result is annotated. The +/-1 guides mark the
    log2FC fold-change threshold and are drawn only when the ranking
    metric is log2FC.
    """
    mem = ranked[ranked["in_set"]]
    hit = mem[mem["ora_hit"]]
    oth = mem[~mem["ora_hit"]]
    N = len(ranked)
    score = ranked[value_col].values
    fig = plt.figure(figsize=(8.6, 6.4))
    top = figure_legend(fig, legend_prefix) - 0.022
    gs = fig.add_gridspec(2, 1, height_ratios=[3.0, 0.6], hspace=0.12,
                          left=0.185, right=0.97, top=top, bottom=0.15)
    ax_top = fig.add_subplot(gs[0])
    ax_bc = fig.add_subplot(gs[1], sharex=ax_top)

    x = ranked["rank"].values
    segs = [((xi, 0), (xi, yi)) for xi, yi in zip(x, score)]
    ax_top.add_collection(mcoll.LineCollection(
        segs, colors=GREY, linewidths=0.7, zorder=1))
    ax_top.scatter(oth["rank"], oth[value_col], s=9, color=BLUE, lw=0, zorder=3)
    ax_top.scatter(hit["rank"], hit[value_col], s=26, color=RED, lw=0, zorder=4)
    if value_col == "log2FC":
        ax_top.axhline(1, color="grey", lw=0.7, ls="--", zorder=2)
        ax_top.axhline(-1, color="grey", lw=0.7, ls="--", zorder=2)
    ax_top.set_xlim(0.5, N + 0.5)
    ylo, yhi = float(np.min(score)), float(np.max(score))
    span = yhi - ylo
    ax_top.set_ylim(ylo - 0.06 * span, yhi + 0.16 * span)
    ax_top.set_ylabel(f"Rank metric ({value_col})")
    ax_top.tick_params(labelbottom=False)
    ax_top.spines[["top", "right"]].set_visible(False)
    ax_top.text(0.012, 0.97, ora_txt, transform=ax_top.transAxes,
                fontsize=9, color=DARK, ha="left", va="top",
                bbox=STAT_BBOX, zorder=7)
    label_hits_gutter(fig, ax_top, hit, value_col)

    ax_bc.vlines(oth["rank"], 0, 1, color=BLUE, lw=0.8)
    ax_bc.vlines(hit["rank"], 0, 1, color=RED, lw=1.4)
    ax_bc.set_ylim(0, 1)
    ax_bc.set_yticks([])
    ax_bc.spines[:].set_visible(False)
    ticks = [t for t in (1, 5000, 10000, N) if t <= N]
    ax_bc.set_xticks(ticks)
    ax_bc.set_xticklabels([f"{t:,}" for t in ticks])
    ax_bc.set_xlabel("Rank in ordered dataset")
    ax_bc.annotate("Positive", xy=(0.015, 0.08), xycoords="axes fraction",
                   fontsize=8.5, color=RED, ha="left", va="bottom",
                   bbox=STAT_BBOX, zorder=5)
    ax_bc.annotate("Negative", xy=(0.985, 0.08), xycoords="axes fraction",
                   fontsize=8.5, color=BLUE, ha="right", va="bottom",
                   bbox=STAT_BBOX, zorder=5)

    save_figure(fig, out_base, formats, dpi, logger)
    verify_texts(fig, "rank_aligned", list(hit["gene"]), logger)
    plt.close(fig)


def verify_layout(fig: plt.Figure, ax_es: Any, x: np.ndarray,
                  running: np.ndarray, logger: _logging.Logger) -> None:
    """Programmatic layout checks: text collisions, text-vs-curve overlap
    and edge clipping (labels must not touch the canvas border)."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    fig_bb = fig.bbox
    texts = []
    for ax in fig.axes:
        for t in list(ax.texts) + ax.get_xticklabels() + ax.get_yticklabels() \
                + [ax.xaxis.label, ax.yaxis.label]:
            if t.get_text() and t.get_visible():
                texts.append((t.get_text(), mtext.Text.get_window_extent(t, rend)))
    for lg in fig.legends:
        for t in lg.get_texts():
            texts.append((t.get_text(), mtext.Text.get_window_extent(t, rend)))
    outside = [s for s, bb in texts
               if not (bb.x0 >= -1 and bb.x1 <= fig_bb.x1 + 1
                       and bb.y0 >= -1 and bb.y1 <= fig_bb.y1 + 1)]
    logger.info(f"texts outside canvas: {outside if outside else 'none'}")
    overlaps = [(s1, s2) for i, (s1, b1) in enumerate(texts)
                for (s2, b2) in texts[i + 1:] if b1.overlaps(b2)]
    logger.info(f"text overlaps: {overlaps if overlaps else 'none'}")
    pts_disp = ax_es.transData.transform(np.column_stack([x, running]))
    for t in ax_es.texts:
        bb = t.get_window_extent(rend)
        n_in = int(((pts_disp[:, 0] >= bb.x0) & (pts_disp[:, 0] <= bb.x1)
                    & (pts_disp[:, 1] >= bb.y0)
                    & (pts_disp[:, 1] <= bb.y1)).sum())
        logger.info(f"curve points inside '{t.get_text()}' bbox: {n_in}")


def draw_figure(ranked: pd.DataFrame, running: np.ndarray, peak: int,
                es: float, value_col: str, legend_prefix: str, nes_txt: str,
                out_base: str, formats: List[str], dpi: int,
                logger: _logging.Logger) -> None:
    """Compose the ORA-vs-GSEA figure and save every requested format."""
    N = len(ranked)
    x = np.arange(1, N + 1)
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9.5,
                         "xtick.labelsize": 8, "ytick.labelsize": 8})
    fig = plt.figure(figsize=(12, 5.2))
    ax_es, _ax_hit, _ax_bar, _ax_rank = draw_gsea_stack(
        fig, ranked, running, peak, es, value_col, nes_txt)
    ax_v = fig.add_subplot(fig.axes[0].get_gridspec()[:, 1])
    draw_volcano(ax_v, ranked, logger)

    fig.legend(handles=class_legend_handles(legend_prefix),
               loc="lower center", ncol=3, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.52, 0.925))

    save_figure(fig, out_base, formats, dpi, logger)
    verify_layout(fig, ax_es, x, running, logger)
    plt.close(fig)


def load_unit_inputs(args: argparse.Namespace):
    """Read the DEG table, up/down gene lists and GMT; validate contracts.

    Returns
    -------
    tuple of (pd.DataFrame, set, set, dict)
        DEG table, up list, down list and the parsed GMT.
    """
    deg = pd.read_csv(args.deg)
    required = {args.gene_col, "log2FC", "stat", "pval", "pval_adj"}
    missing = required - set(deg.columns)
    if missing:
        raise ValueError(f"DEG table {args.deg} lacks columns: {sorted(missing)}")
    up = load_gene_list(args.up)
    down = load_gene_list(args.down)
    gmt = load_gmt(args.gmt)
    if args.set_name not in gmt:
        raise ValueError(f"set '{args.set_name}' not found in {args.gmt}")
    return deg, up, down, gmt


def build_ranked(deg: pd.DataFrame, args: argparse.Namespace,
                 geneset: Set[str], up: Set[str]) -> pd.DataFrame:
    """Rank genes and flag set membership / ORA hits."""
    ranked = rank_genes(deg, args.gene_col, args.value_col)
    ranked["in_set"] = ranked[args.gene_col].isin(geneset)
    ranked["ora_hit"] = ranked[args.gene_col].isin(up) & ranked["in_set"]
    return ranked


def write_data_tables(out: str, ranked: pd.DataFrame,
                      running: np.ndarray) -> None:
    """Write the replot data tables beside the figures."""
    ranked[["gene", "rank", "log2FC", "stat", "pval", "pval_adj",
            "in_set", "ora_hit"]].to_csv(
        os.path.join(out, "data_ranked_set_members.tsv"),
        sep="\t", index=False)
    pd.DataFrame({"position": np.arange(1, len(ranked) + 1),
                  "running_es": running}).to_csv(
        os.path.join(out, "data_es_curve.tsv"), sep="\t", index=False)
    logger.info(f"saved data tables under {out}")


def render_figures(figures: List[str], ranked: pd.DataFrame,
                   running: np.ndarray, peak: int, es: float,
                   ora: pd.DataFrame, args: argparse.Namespace,
                   formats: List[str]) -> None:
    """Render each selected figure variant to <out>/<figure>.<fmt>."""
    nes_txt = ""
    if "ora_vs_gsea" in figures:
        nes_txt = nes_annotation(args.gsea_csv, args.set_name, logger)
    ora_txt = ora_annotation(ora, args.set_name, logger)
    for name in figures:
        out_base = os.path.join(args.out, name)
        if name == "ora_vs_gsea":
            draw_figure(ranked, running, peak, es, args.value_col,
                        args.legend_prefix, nes_txt, out_base, formats,
                        args.dpi, logger)
        elif name == "single_panel":
            draw_single_panel(ranked, ora_txt, args.legend_prefix, out_base,
                              formats, args.dpi, logger)
        else:
            draw_rank_aligned(ranked, ora_txt, args.legend_prefix,
                              args.value_col, out_base, formats, args.dpi,
                              logger)


def main() -> None:
    """Load unit inputs, run ORA, render selected figures, write tables."""
    args = parse_args(sys.argv[1:])
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    global logger
    logger = setup_logger("ora_vs_gsea", log_file=args.log or None,
                          stream=sys.stdout)
    formats = args.formats or ["png"]
    os.makedirs(args.out, exist_ok=True)

    deg, up, down, gmt = load_unit_inputs(args)
    ora = compute_ora(gmt, set(deg[args.gene_col]), up, down, args.set_name,
                      logger)
    ora_path = os.path.join(args.out, "ora.tsv")
    ora.to_csv(ora_path, sep="\t", index=False)
    logger.info(f"saved ORA table: {ora_path}")

    ranked = build_ranked(deg, args, gmt[args.set_name], up)
    running, peak, es, n_hit = running_es(ranked, args.value_col,
                                          gmt[args.set_name])
    logger.info(f"N={len(ranked)} set hits={n_hit} "
                f"ORA hits={int(ranked['ora_hit'].sum())} "
                f"peak rank={peak + 1} ES={es:.4f} ({args.value_col} ranking)")

    write_data_tables(args.out, ranked, running)
    render_figures(args.figures, ranked, running, peak, es, ora, args, formats)


if __name__ == "__main__":
    main()
