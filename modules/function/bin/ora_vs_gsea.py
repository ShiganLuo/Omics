#!/usr/bin/env python3
"""ORA vs GSEA focus figure for one pseudobulk DEG unit and one gene set.

Combines three products for a configured focus gene set:
  1. ORA (hypergeometric) of the set against the unit's up/down gene lists
     (lists produced by go-kegg.r via pseudobulk_ora_gsea_go_kegg), tested for
     every GMT set with BH per direction;
  2. a gsea.r/gseapy-style GSEA stack (running weighted-KS ES, hit barcode,
     gradient bar, sign-graded rank metric) drawn in the SAME ranking
     convention as gsea.r/--value-col, annotated with the NES/padj read
     from the unit's fgsea table (gsea.csv of pseudobulk_ora_gsea_gsea);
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
``src/download/LogUtil`` (module bin scripts are self-contained,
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
import time
from typing import Any, Dict, List, Optional as _Optional, Set, TextIO as _TextIO, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.collections as mcoll
import matplotlib.pyplot as plt
import matplotlib.text as mtext

import set_locus_chain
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
    if "none" in items:
        if len(items) > 1:
            raise ValueError("'none' (tables only) cannot be combined with figure names")
        return []
    seen: List[str] = []
    for x in items:
        if x not in FIGURE_NAMES:
            raise ValueError(
                f"unknown figure {x!r}; legal values: {' '.join(FIGURE_NAMES)}")
        if x not in seen:
            seen.append(x)
    if not seen:
        raise ValueError(
            f"--figures must name at least one of: {' '.join(FIGURE_NAMES)} "
            f"(or 'none' for tables only)")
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
    parser.add_argument("-s", "--set", required=False, default=None,
                        dest="set_name",
                        help="focus gene-set name inside the GMT (single-set "
                             "mode; batch mode uses --sets-roster)")
    parser.add_argument("-c", "--gsea-csv", required=True,
                        help="fgsea result table (GSEA/gsea.csv of "
                             "pseudobulk_ora_gsea_gsea) for NES/padj")
    parser.add_argument("--ora-up", action="append", dest="ora_up",
                        default=None, metavar="ORA_CSV",
                        help="go-kegg.r up-side ORA table (go_up.csv / "
                             "kegg_up.csv / gset_up.csv); repeatable. ORA "
                             "statistics are extracted from these tables "
                             "(single source)")
    parser.add_argument("--ora-down", action="append", dest="ora_down",
                        default=None, metavar="ORA_CSV",
                        help="go-kegg.r down-side ORA table (go_down.csv / "
                             "kegg_down.csv / gset_down.csv); repeatable")
    parser.add_argument("--gene-col", default="gene",
                        help="gene column of the DEG table (default: gene)")
    parser.add_argument("--value-col", default="stat",
                        help="ranking column; must match the fgsea run's "
                             "gsea.value_col (default: stat)")
    parser.add_argument("--logfc-col", default="log2FC",
                        help="log2 fold-change column of the DEG table; "
                             "renamed to log2FC internally (default: log2FC)")
    parser.add_argument("--stat-col", default="stat",
                        help="test-statistic column of the DEG table; "
                             "renamed to stat internally (default: stat)")
    parser.add_argument("--p-col", default="pval",
                        help="raw p-value column of the DEG table; renamed "
                             "to pval internally (default: pval)")
    parser.add_argument("--padj-col", default="pval_adj",
                        help="adjusted p-value column of the DEG table; "
                             "renamed to pval_adj internally "
                             "(default: pval_adj)")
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
                             " (default: all three; 'none' = tables only)")
    parser.add_argument("-m", "--max-labels", type=int, default=5,
                        help="cap on gutter-labelled genes in rank_aligned")
    parser.add_argument("--skip-tables", action="store_true", default=False,
                        help="render figures only: do not write ora.tsv / "
                             "data tables (the table pass already did)")
    parser.add_argument("-l", "--log", default="",
                        help="optional log file path (also logs to stdout)")
    parser.add_argument("--sets-roster", default="",
                        help="batch mode: sig_sets.tsv roster; process every "
                             "set_token rostered for --unit")
    parser.add_argument("--unit", default="",
                        help="batch mode unit: "
                             "counter/mode/tissue/contrast/cell_type")
    parser.add_argument("--force-rerun", action="store_true", default=False,
                        help="batch mode: ignore the per-set mtime cache")
    parser.add_argument("--done-file", default="",
                        help="batch mode: marker file written after every set "
                             "succeeded")
    args = parser.parse_args(argv)
    if args.sets_roster:
        if not args.unit:
            parser.error("--sets-roster requires --unit")
        if args.skip_tables:
            parser.error("--sets-roster cannot be combined with --skip-tables")
    elif not args.set_name:
        parser.error("one of --set / --sets-roster is required")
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


def resolve_set_name(token_or_name: str, candidates: List[str]) -> str:
    """Resolve a path token or name against known set names.

    The .smk passes the path token (path_set(name)); lookups and labels use
    the official name, so accept either form.
    """
    if token_or_name in candidates:
        return token_or_name
    import re as _re
    suffix = _re.compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$")
    tok = str(token_or_name).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")
    hits = [c for c in candidates
            if str(c).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "") == tok]
    if len(hits) == 1:
        return hits[0]
    import re as _re
    tok = _re.sub(r"[ _]\((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$", "",
                  tok)
    hits = [c for c in candidates
            if _re.sub(r"[ _]\((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$", "",
                       str(c)).replace(" ", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "") == tok.replace(" ", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")]
    return hits[0] if len(hits) == 1 else token_or_name


def load_gmt_ids(path: str) -> Dict[str, str]:
    """Parse a GMT into {set_name: term ID} (description column)."""
    out: Dict[str, str] = {}
    with open(path) as fh:
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0]:
                out[parts[0]] = parts[1]
    return out


def load_ora_frames(args: argparse.Namespace,
                    logger: _logging.Logger) -> List[Tuple[str, pd.DataFrame]]:
    """Read the go-kegg.r ORA tables once (direction, frame) in CLI order."""
    frames: List[Tuple[str, pd.DataFrame]] = []
    for direction, files in (("up", args.ora_up or []),
                             ("down", args.ora_down or [])):
        for f in files:
            if not os.path.isfile(f):
                logger.warning(f"ORA table not found: {f}")
                continue
            frames.append((direction, pd.read_csv(f, sep=None, engine="python")))
    return frames


def extract_ora(args: argparse.Namespace, universe: Set[str], up: Set[str],
                down: Set[str], set_name: str, set_id: str,
                logger: _logging.Logger,
                ora_frames: _Optional[List[Tuple[str, pd.DataFrame]]] = None
                ) -> pd.DataFrame:
    """Focus-set ORA rows extracted from the go-kegg.r tables.

    Single source of truth: the hypergeometric statistics of the six ORA
    tables (k/K/n/N, pvalue, BH padj per table) are read verbatim; a
    direction the tables lack gets a padj=1 padding row so downstream pair
    lookups always find both directions.  Schema unchanged.
    """
    sides = {"up": (args.ora_up or [], up),
             "down": (args.ora_down or [], down)}
    if ora_frames is None:
        ora_frames = load_ora_frames(args, logger)
    table_rows = {}
    n_den = None
    for direction, df in ora_frames:
        hit = df[df["ID"].astype(str) == str(set_id)]
        if not hit.empty:
            table_rows[direction] = hit.iloc[0]
        for bg in df.get("BgRatio", pd.Series(dtype=str)).astype(str):
            try:
                n_den = int(bg.split("/")[1])
            except (IndexError, ValueError):
                continue
            break
    rows: List[Dict[str, Any]] = []
    for direction, (files, lst) in sides.items():
        src = table_rows.get(direction)
        if src is not None:
            bg = str(src.get("BgRatio", ""))
            gr = str(src.get("GeneRatio", ""))
            rows.append({
                "set": set_name, "direction": direction,
                "k": int(src.get("Count", 0)),
                "K": int(bg.split("/")[0]) if "/" in bg else 0,
                "n": int(gr.split("/")[1]) if "/" in gr else len(lst & universe),
                "N": int(bg.split("/")[1]) if "/" in bg else 0,
                "GeneRatio": gr, "BgRatio": bg,
                "pvalue": float(src.get("pvalue", 1.0)),
                "padj": float(src.get("p.adjust", 1.0)),
                "focus": True,
            })
        else:
            n = len(lst & universe)
            N = n_den if n_den else len(universe)
            rows.append({
                "set": set_name, "direction": direction,
                "k": 0, "K": 0, "n": n, "N": N,
                "GeneRatio": f"0/{n}", "BgRatio": f"0/{N}",
                "pvalue": 1.0, "padj": 1.0,
                "focus": True,
            })
    res = pd.DataFrame(rows)
    logger.info(f"ORA extracted from {sum(len(f) for f, _ in sides.values())} "
                f"go-kegg.r tables; rows: {len(res)}")
    return res


def load_fgsea(gsea_csv: str) -> pd.DataFrame:
    """Read the unit's fgsea table once."""
    return pd.read_csv(gsea_csv, sep=None, engine="python")


def nes_annotation(gsea_csv: str, set_name: str,
                   logger: _logging.Logger,
                   fgsea: _Optional[pd.DataFrame] = None) -> str:
    """Build 'NES = .., padj = ..' from the fgsea table (never hand-typed)."""
    fg = fgsea if fgsea is not None else load_fgsea(gsea_csv)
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
    -1 / (N - n_hits). Returns (running, peak_index, es, n_hits). A single
    hit draws a degenerate one-step curve; zero usable hits (or zero total
    hit weight) draws a flat zero curve with a warning instead of failing,
    so the ORA rows are still delivered.
    """
    hits = ranked["in_set"].values
    w = np.abs(ranked[value_col].values)
    n_hit = int(hits.sum())
    if n_hit < 1 or float(w[hits].sum()) <= 0:
        print(f"[ora_vs_gsea] warning: set has {n_hit} usable gene(s) in the "
              "ranked list; drawing a zero ES curve (ORA rows still written)",
              file=sys.stderr)
        return np.zeros(len(ranked)), 0, 0.0, n_hit
    misses = max(int((~hits).sum()), 1)
    running = np.cumsum(
        np.where(hits, w / w[hits].sum(), -1.0 / misses))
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
    q = max(len(running) // 4, 1)
    if float(running[:q].max()) < float(running[-q:].max()):
        ann_xy, ann_ha = (0.02, 0.95), "left"
    else:
        ann_xy, ann_ha = (0.98, 0.95), "right"
    ax_es.annotate(nes_txt, xy=ann_xy, xycoords="axes fraction",
                   fontsize=9, color=DARK, ha=ann_ha, va="top")
    ax_es.set_ylabel("Enrichment score")
    ax_es.set_xlim(0, N + 1)
    lo = float(min(running.min(), es, 0.0))
    hi = float(max(running.max(), es, 0.0))
    pad = (hi - lo) * 0.15
    ax_es.set_ylim(lo - pad, hi + pad, auto=False)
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
                 logger: _logging.Logger, *, font_scale: float = 1.0,
                 max_labels: int = 5) -> List[str]:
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
    ax_v.set_xlabel("log2 fold change", fontsize=10 * font_scale)
    ax_v.set_ylabel("-log10(padj)", fontsize=10 * font_scale)
    ax_v.tick_params(labelsize=8 * font_scale, pad=4 * font_scale)
    ax_v.set_ylim(-0.3, y_top + 1.3)
    ax_v.spines[["top", "right"]].set_visible(False)

    fig = ax_v.figure
    fig.canvas.draw()
    rend_l = fig.canvas.get_renderer()
    hi = hi_set.sort_values("y", ascending=False).head(max_labels).reset_index(drop=True)
    x_data_max = max(v["log2FC"].max(),
                     hi_set["log2FC"].max() if len(hi_set) else 0)
    gutter = 1.15
    ax_v.set_xlim(v["log2FC"].min() - 0.4, x_data_max + gutter)

    ax_h_px = ax_v.get_window_extent(rend_l).height
    lab_scale = font_scale
    if len(hi) > 1:
        fit = (ax_h_px / len(hi) - 4.0) / (7.5 * 1.39)
        lab_scale = max(min(font_scale, fit), 1.0)
    gap = (7.5 * lab_scale * 1.39 + 4.0) / ax_h_px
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
            fontsize=7.5 * lab_scale, color="#8B2620", ha="left", va="center",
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
    if len(xt) > 6:
        step = int(np.ceil(len(xt) / 6))
        xt = xt[::step]
    ax_v.set_xticks(xt if xt else [0])
    return list(hi["gene"])


def class_legend_handles(legend_prefix: str) -> List[plt.Line2D]:
    """Shared three-class legend handles (ORA hits / other set / background)."""
    return [
        plt.Line2D([], [], marker="o", ls="", ms=6, color=RED,
                   label=f"{legend_prefix} genes in up-regulated list "
                         f"(ORA hits)"),
        plt.Line2D([], [], marker="o", ls="", ms=5, color=BLUE,
                   label=f"Other {legend_prefix.lower()} genes"),
        plt.Line2D([], [], marker="o", ls="", ms=4, color=GREY,
                   label="Other genes"),
    ]


def figure_legend(fig: plt.Figure, legend_prefix: str) -> float:
    """Place the shared class legend above the panels.

    Returns the legend's lower edge as a figure fraction, so gridspecs can
    start just below it (no legend-on-data overlap).
    """
    lg = fig.legend(handles=class_legend_handles(legend_prefix),
                    loc="upper center", ncol=2, frameon=False, fontsize=14,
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




def draw_single_panel(ranked: pd.DataFrame, ora_txt: str,
                      legend_prefix: str, out_base: str,
                      formats: List[str], dpi: int,
                      logger: _logging.Logger, *, max_labels: int = 5) -> None:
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

    labelled = draw_volcano(ax_main, ranked, logger,
                           font_scale=1.7, max_labels=max_labels)
    ax_main.text(0.02, 0.96, ora_txt, transform=ax_main.transAxes,
                 fontsize=15, color=DARK, ha="left", va="top",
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
        base = legend_prefix.removesuffix("-set").removesuffix(" set")
        ax_den.text(0.015, 0.93, "All genes", transform=ax_den.transAxes,
                    fontsize=13, color="#555555", ha="left", va="top")
        ax_den.text(0.985, 0.93, f"{base} set", transform=ax_den.transAxes,
                    fontsize=13, color=BLUE, ha="right", va="top")
    else:
        logger.warning(f"set has {len(mem)} ranked member(s); "
                       f"density strip skipped")

    save_figure(fig, out_base, formats, dpi, logger)
    verify_texts(fig, "single_panel", labelled, logger)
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
               bbox_to_anchor=(0.5, 0.925))

    save_figure(fig, out_base, formats, dpi, logger)
    verify_layout(fig, ax_es, x, running, logger)
    plt.close(fig)


def load_deg(args: argparse.Namespace) -> pd.DataFrame:
    """Read the DEG table and rename columns to the canonical schema."""
    deg = (pd.read_csv(args.deg, sep="\t")
           if str(args.deg).endswith(".tsv") else pd.read_csv(args.deg))
    required = {args.gene_col, args.logfc_col, args.stat_col,
                args.p_col, args.padj_col}
    missing = required - set(deg.columns)
    if missing:
        raise ValueError(f"DEG table {args.deg} lacks columns: {sorted(missing)}")
    # Boundary rename to the canonical internal schema (gene/log2FC/stat/
    # pval/pval_adj): the data tables always carry canonical names, so
    # downstream chain engines are schema-agnostic.  Identity mappings
    # (pseudobulk DEG.csv) are a no-op.
    rename = {args.logfc_col: "log2FC", args.stat_col: "stat",
              args.p_col: "pval", args.padj_col: "pval_adj",
              args.gene_col: "gene"}
    deg = deg.rename(columns={k: v for k, v in rename.items() if k != v})
    args.gene_col = "gene"
    args.value_col = rename.get(args.value_col, args.value_col)
    return deg


def load_unit_inputs(args: argparse.Namespace):
    """Read the DEG table, up/down gene lists and GMT; validate contracts.

    Returns
    -------
    tuple of (pd.DataFrame, set, set, dict)
        DEG table, up list, down list and the parsed GMT.
    """
    deg = load_deg(args)
    up = load_gene_list(args.up)
    down = load_gene_list(args.down)
    gmt = load_gmt(args.gmt)
    if args.set_name not in gmt:
        print(f"[ora_vs_gsea] warning: set '{args.set_name}' absent from "
              f"{args.gmt} (stale GMT?); drawing without set membership",
              file=sys.stderr)
        gmt[args.set_name] = set()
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
                   formats: List[str],
                   fgsea: _Optional[pd.DataFrame] = None) -> None:
    """Render each selected figure variant to <out>/<figure>.<fmt>."""
    nes_txt = ""
    if "ora_vs_gsea" in figures:
        nes_txt = nes_annotation(args.gsea_csv, args.set_name, logger,
                                 fgsea=fgsea)
    ora_txt = ora_annotation(ora, args.set_name, logger)
    for name in figures:
        out_base = os.path.join(args.out, name)
        if name == "ora_vs_gsea":
            draw_figure(ranked, running, peak, es, args.value_col,
                        args.legend_prefix, nes_txt, out_base, formats,
                        args.dpi, logger)
        elif name == "single_panel":
            draw_single_panel(ranked, ora_txt, args.legend_prefix, out_base,
                              formats, args.dpi, logger,
                              max_labels=args.max_labels)
        else:
            set_locus_chain.render_single(
                ranked, running, ora, args.set_name, args.gsea_csv,
                args.legend_prefix, out_base, formats, args.dpi,
                args.max_labels, logger, args.value_col)


def process_set(args: argparse.Namespace, set_name: str, out_dir: str,
                deg: pd.DataFrame, up: Set[str], down: Set[str],
                geneset: Set[str], gmt_ids: Dict[str, str],
                ora_frames: _Optional[List[Tuple[str, pd.DataFrame]]],
                fgsea: _Optional[pd.DataFrame], formats: List[str],
                skip_tables: bool) -> None:
    """Run ORA/GSEA focus analysis for one gene set into out_dir."""
    args.set_name = set_name
    args.out = out_dir
    os.makedirs(out_dir, exist_ok=True)
    ora = extract_ora(args, set(deg[args.gene_col]), up, down, set_name,
                      gmt_ids.get(set_name, ""), logger, ora_frames=ora_frames)
    if skip_tables:
        ranked = build_ranked(deg, args, geneset, up)
        running, peak, es, _n_hit = running_es(ranked, args.value_col, geneset)
        render_figures(args.figures, ranked, running, peak, es, ora, args,
                       formats, fgsea=fgsea)
        return
    ora_path = os.path.join(out_dir, "ora.tsv")
    ora.to_csv(ora_path, sep="\t", index=False)
    logger.info(f"saved ORA table: {ora_path}")

    ranked = build_ranked(deg, args, geneset, up)
    running, peak, es, n_hit = running_es(ranked, args.value_col, geneset)
    logger.info(f"N={len(ranked)} set hits={n_hit} "
                f"ORA hits={int(ranked['ora_hit'].sum())} "
                f"peak rank={peak + 1} ES={es:.4f} ({args.value_col} ranking)")

    write_data_tables(out_dir, ranked, running)
    render_figures(args.figures, ranked, running, peak, es, ora, args, formats,
                   fgsea=fgsea)


def run_single(args: argparse.Namespace, formats: List[str]) -> None:
    """Single-set mode: resolve --set and process one output directory."""
    os.makedirs(args.out, exist_ok=True)
    args.set_name = resolve_set_name(args.set_name, list(load_gmt(args.gmt)))
    deg, up, down, gmt = load_unit_inputs(args)
    gmt_ids = load_gmt_ids(args.gmt)
    process_set(args, args.set_name, args.out, deg, up, down,
                gmt[args.set_name], gmt_ids, None, None, formats,
                args.skip_tables)


def read_roster_tokens(roster_path: str, unit: str,
                       logger: _logging.Logger) -> List[str]:
    """Collect set tokens rostered for one unit from sig_sets.tsv."""
    parts = unit.split("/")
    if len(parts) != 5:
        raise ValueError(
            f"--unit must be counter/mode/tissue/contrast/cell_type, got {unit!r}")
    key = tuple(parts[:4])
    cell = parts[4]
    tokens: List[str] = []
    seen: Set[str] = set()
    with open(roster_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        needed = {"counter", "mode", "tissue", "contrast", "set_token",
                  "sig_cells"}
        if not needed.issubset(idx):
            raise ValueError(
                f"roster {roster_path} lacks columns {sorted(needed - set(idx))}")
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            row_key = (row[idx["counter"]], row[idx["mode"]],
                       row[idx["tissue"]], row[idx["contrast"]])
            if row_key != key:
                continue
            cells = row[idx["sig_cells"]].split(",") if idx["sig_cells"] < len(row) else []
            if cell not in cells:
                continue
            token = row[idx["set_token"]]
            if token and token not in seen:
                seen.add(token)
                tokens.append(token)
    logger.info(f"batch unit {unit}: {len(tokens)} rostered set token(s)")
    return tokens


def batch_input_mtime(args: argparse.Namespace) -> float:
    """Newest mtime among the batch unit's input files."""
    paths = [args.deg, args.up, args.down, args.gmt, args.gsea_csv]
    paths += list(args.ora_up or []) + list(args.ora_down or [])
    return max((os.path.getmtime(p) for p in paths if p and os.path.exists(p)),
               default=0.0)


def expected_set_outputs(args: argparse.Namespace, formats: List[str]) -> List[str]:
    """Relative output filenames expected inside each set directory."""
    names = ["ora.tsv", "data_es_curve.tsv", "data_ranked_set_members.tsv"]
    names += [f"{fig}.{fmt}" for fig in args.figures for fmt in formats]
    return names


def cached_set_complete(out_dir: str, names: List[str],
                        newest_input: float) -> bool:
    """True when every expected output exists and is newer than the inputs."""
    if not names:
        return False
    for name in names:
        path = os.path.join(out_dir, name)
        if not os.path.isfile(path):
            return False
        if os.path.getmtime(path) < newest_input:
            return False
    return True


def run_batch(args: argparse.Namespace, formats: List[str]) -> None:
    """Batch mode: process every set rostered for one unit."""
    os.makedirs(args.out, exist_ok=True)
    tokens = read_roster_tokens(args.sets_roster, args.unit, logger)
    deg = load_deg(args)
    up = load_gene_list(args.up)
    down = load_gene_list(args.down)
    gmt = load_gmt(args.gmt)
    candidates = list(gmt)
    gmt_ids = load_gmt_ids(args.gmt)
    ora_frames = load_ora_frames(args, logger)
    fgsea = (load_fgsea(args.gsea_csv)
             if "ora_vs_gsea" in (args.figures or []) else None)
    newest_input = batch_input_mtime(args)
    names = expected_set_outputs(args, formats)
    processed = skipped = 0
    for token in tokens:
        out_dir = os.path.join(args.out, token)
        if (not args.force_rerun
                and cached_set_complete(out_dir, names, newest_input)):
            skipped += 1
            continue
        set_name = resolve_set_name(token, candidates)
        geneset = gmt.get(set_name)
        if geneset is None:
            print(f"[ora_vs_gsea] warning: set '{set_name}' absent from "
                  f"{args.gmt} (stale GMT?); drawing without set membership",
                  file=sys.stderr)
            geneset = set()
        process_set(args, set_name, out_dir, deg, up, down, geneset,
                    gmt_ids, ora_frames, fgsea, formats, False)
        processed += 1
    logger.info(f"batch unit {args.unit}: processed={processed} "
                f"cached={skipped} total={len(tokens)}")
    if args.done_file:
        done_path = os.path.abspath(args.done_file)
        os.makedirs(os.path.dirname(done_path), exist_ok=True)
        with open(done_path, "w") as fh:
            fh.write(time.strftime("%Y%m%d_%H%M%S", time.localtime()) + "\n")


def main() -> None:
    """Load unit inputs, run ORA, render selected figures, write tables."""
    args = parse_args(sys.argv[1:])
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    global logger
    logger = setup_logger("ora_vs_gsea", log_file=args.log or None,
                          stream=sys.stdout)
    formats = args.formats or ["png"]
    if args.sets_roster:
        run_batch(args, formats)
    else:
        run_single(args, formats)


if __name__ == "__main__":
    main()
