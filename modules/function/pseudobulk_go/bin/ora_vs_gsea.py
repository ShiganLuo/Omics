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
from scipy.stats import hypergeom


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
LEGAL_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff",
                 "jpg", "jpeg", "pgf", "raw", "rgba")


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
    parser.add_argument("-l", "--log", default="",
                        help="optional log file path (also logs to stdout)")
    args = parser.parse_args(argv)
    bad = [f for f in (args.formats or ["png"]) if f not in LEGAL_FORMATS]
    if bad:
        parser.error(f"illegal format(s) {bad}; legal values: "
                     f"{' '.join(LEGAL_FORMATS)}")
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

    handles = [
        plt.Line2D([], [], marker="o", ls="", ms=6, color=RED,
                   label=f"{legend_prefix} genes in up-regulated list "
                         f"(ORA hits)"),
        plt.Line2D([], [], marker="o", ls="", ms=5, color=BLUE,
                   label=f"Other {legend_prefix.lower()} set genes"),
        plt.Line2D([], [], marker="o", ls="", ms=4, color=GREY,
                   label="Other genes"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3,
               frameon=False, fontsize=8.5, bbox_to_anchor=(0.52, 0.925))

    for fmt in formats:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi)
    logger.info(f"saved figure: {out_base}.{formats[0]}"
                + (f" (+{len(formats) - 1} more)" if len(formats) > 1 else ""))
    verify_layout(fig, ax_es, x, running, logger)
    plt.close(fig)


def main() -> None:
    """Load unit inputs, run ORA, draw the figure, write data tables."""
    args = parse_args(sys.argv[1:])
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    global logger
    logger = setup_logger("ora_vs_gsea", log_file=args.log or None,
                          stream=sys.stdout)
    formats = args.formats or ["png"]
    os.makedirs(args.out, exist_ok=True)

    deg = pd.read_csv(args.deg)
    required = {args.gene_col, "log2FC", "stat", "pval", "pval_adj"}
    missing = required - set(deg.columns)
    if missing:
        raise ValueError(f"DEG table {args.deg} lacks columns: "
                         f"{sorted(missing)}")
    up = load_gene_list(args.up)
    down = load_gene_list(args.down)
    gmt = load_gmt(args.gmt)
    if args.set_name not in gmt:
        raise ValueError(f"set '{args.set_name}' not found in {args.gmt}")
    geneset = gmt[args.set_name]
    universe = set(deg[args.gene_col])

    ora = compute_ora(gmt, universe, up, down, args.set_name, logger)
    ora_path = os.path.join(args.out, "ora.tsv")
    ora.to_csv(ora_path, sep="\t", index=False)
    logger.info(f"saved ORA table: {ora_path}")

    nes_txt = nes_annotation(args.gsea_csv, args.set_name, logger)

    ranked = rank_genes(deg, args.gene_col, args.value_col)
    ranked["in_set"] = ranked[args.gene_col].isin(geneset)
    ranked["ora_hit"] = ranked[args.gene_col].isin(up) & ranked["in_set"]
    running, peak, es, n_hit = running_es(ranked, args.value_col, geneset)
    logger.info(f"N={len(ranked)} set hits={n_hit} "
                f"ORA hits={int(ranked['ora_hit'].sum())} "
                f"peak rank={peak + 1} ES={es:.4f} ({args.value_col} ranking)")

    out_base = os.path.join(args.out, "ora_vs_gsea")
    draw_figure(ranked, running, peak, es, args.value_col,
                args.legend_prefix, nes_txt, out_base, formats, args.dpi,
                logger)

    ranked[["gene", "rank", "log2FC", "stat", "pval", "pval_adj",
            "in_set", "ora_hit"]].to_csv(
        os.path.join(args.out, "data_ranked_set_members.tsv"),
        sep="\t", index=False)
    pd.DataFrame({"position": np.arange(1, len(ranked) + 1),
                  "running_es": running}).to_csv(
        os.path.join(args.out, "data_es_curve.tsv"), sep="\t", index=False)
    logger.info(f"saved data tables under {args.out}")


if __name__ == "__main__":
    main()
