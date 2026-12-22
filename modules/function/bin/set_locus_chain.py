#!/usr/bin/env python3
"""Set-locus enrichment figure: rank metric + running ES + barcode per contrast.

Single rendering implementation for both shapes:
- CLI: one figure per design comparison chain, N panels stacked vertically
  (N = consecutive contrasts of one comparison; consumes compare_design.json
  written by the pseudobulk step plus each contrast's set_focus data tables
  and fgsea table).
- render_single(): in-memory API used by ora_vs_gsea.py for the
  rank_aligned variant (single contrast).

Style contract: transparent annotation text (no white bbox), black
positive/negative side texts pinned to the left/right ends of the rank
axis, one-row legend, GSEA statistic carries NES + padj only, ES panel has
no gene rug (the barcode layer locates set members).
"""
import argparse
import json
import os
import sys
import typing as _t

import numpy as np
from scipy.stats import gaussian_kde
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from matplotlib.collections import LineCollection

RED = "#D73027"
BLUE = "#4575B4"
GREY = "#C4C4C4"
DARK = "#333333"
LABEL_RED = "#8B2620"
LFC_CUT = 1.0
PADJ_CUT = 0.05


def fmt_p(p: float) -> str:
    return f"{p:.2e}" if p < 0.01 else f"{p:.3g}"


def load_gsea_table(path: str):
    """fgsea result table (csv or tsv); None when absent."""
    if not path or not os.path.exists(path):
        return None
    return pd.read_csv(path, sep=None, engine="python")


def gsea_row(table, set_name: str):
    """Row of one set, or None when the set was not tested."""
    if table is None or "pathway" not in table.columns:
        return None
    row = table[table["pathway"].map(norm_set) == norm_set(set_name)]
    if row.empty or pd.isna(row.iloc[0].get("NES")):
        return None
    return row.iloc[0]


def gsea_stat_text(row) -> str:
    if row is None:
        return "GSEA: NES = NA (set not tested)"
    return f"GSEA: NES = {row['NES']:+.2f}, padj = {fmt_p(row['padj'])}"


def load_ranked(path: str) -> pd.DataFrame:
    ranked = pd.read_csv(path, sep="\t")
    for col in ("in_set", "ora_hit"):
        ranked[col] = ranked[col].astype(str).str.lower() == "true"
    ranked["frac"] = ranked["rank"] / len(ranked)
    ranked["down_sig"] = (ranked["in_set"]
                          & (ranked["log2FC"] <= -LFC_CUT)
                          & (ranked["pval_adj"] < PADJ_CUT))
    return ranked


def dominant_ora(ora: pd.DataFrame, set_name: str) -> _t.Tuple[str, _t.Any]:
    """Focus rows of the set; direction with the smaller padj wins."""
    focus = ora["focus"].astype(str).str.lower() == "true"
    rows = ora[(ora["set"].map(norm_set) == norm_set(set_name)) & focus]
    if rows.empty:
        return "up", None
    up = rows[rows["direction"] == "up"].iloc[0]
    down = rows[rows["direction"] == "down"].iloc[0]
    return ("up", up) if up["padj"] <= down["padj"] else ("down", down)


def ora_stat_text(ora: pd.DataFrame, set_name: str, n_genes: int,
                  direction: str = None) -> str:
    if direction is None:
        direction, row = dominant_ora(ora, set_name)
    else:
        rows = ora[(ora["set"] == set_name)
                   & (ora["focus"].astype(str).str.lower() == "true")]
        row = (rows[rows["direction"] == direction].iloc[0]
               if not rows.empty else None)
    if row is None:
        return f"ORA: not tested | N = {n_genes:,} genes"
    return (f"ORA {direction}: {int(row['k'])}/{int(row['K'])}, "
            f"padj = {fmt_p(row['padj'])} | N = {n_genes:,} genes")


def chain_from_design(design: dict, tissue: str, comparison: str
                      ) -> _t.List[dict]:
    """Ordered consecutive contrasts of one comparison (chain walk).

    Each item: {contrast, control, experimental}; the chain starts at the
    contrast whose control group is nobody else's experimental group and
    follows experimental[i] == control[i+1].
    """
    contrasts = design.get(tissue, {})
    items = []
    for name in contrasts:
        if "." not in name:
            continue
        comp, _pair = name.split(".", 1)
        if comp != comparison:
            continue
        info = contrasts[name]
        items.append(dict(contrast=name,
                          unit_contrast=f"{tissue}_{name}",
                          control=info["control_group_name"],
                          experimental=info["experimental_group_name"]))
    if len(items) < 2:
        return items
    heads = [i for i, it in enumerate(items)
             if not any(j != i and items[j]["experimental"] == it["control"]
                        for j in range(len(items)))]
    if len(heads) != 1:
        raise ValueError(
            f"comparison {comparison!r} in {tissue!r} has no unique chain "
            f"head (candidates: {[items[h]['contrast'] for h in heads]})")
    chain = [items[heads[0]]]
    used = {heads[0]}
    while True:
        nxt = [i for i, it in enumerate(items)
               if i not in used and it["control"] == chain[-1]["experimental"]]
        if not nxt:
            break
        chain.append(items[nxt[0]])
        used.add(nxt[0])
    if len(chain) != len(items):
        missing = [it["contrast"] for i, it in enumerate(items) if i not in used]
        raise ValueError(
            f"comparison {comparison!r} in {tissue!r} has contrasts outside "
            f"the walk: {missing}")
    return chain


def ladder_labels(fig, ax, pts: pd.DataFrame, x_frac: float,
                  value_col: str, top_margin: float = 0.18):
    """Vertical label ladder at x_frac (axis-width fraction) for pts rows."""
    pts = pts.sort_values(value_col, ascending=False).reset_index(drop=True)
    if pts.empty:
        return
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    probe = ax.text(0, 0, "SERPINE1", fontsize=7.5)
    th = probe.get_window_extent(rend).height
    probe.remove()
    inv = ax.transData.inverted()
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    x_lab = x0 + x_frac * (x1 - x0)
    top_px = ax.transData.transform(
        (0.0, y0 + (1 - top_margin) * (y1 - y0)))[1] - 2.0 - th / 2
    bot_px = ax.transData.transform((0.0, y0))[1] + 4.0 + th / 2
    n = len(pts)
    step = th + 3.0
    if (n - 1) * step + th > top_px - bot_px:
        step = max((top_px - bot_px - th) / max(n - 1, 1), th)
    for (_, r), y_px in zip(pts.iterrows(),
                            [top_px - i * step for i in range(n)]):
        y_lab = inv.transform((0.0, y_px))[1]
        ax.annotate(
            r["gene"], xy=(r["frac"], r[value_col]),
            xytext=(x_lab, y_lab), fontsize=7.5, color=LABEL_RED,
            ha="left", va="center", zorder=6,
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#B08080",
                            shrinkA=1, shrinkB=3))


def wrap_side_text(pole: str, verb: str, group: str) -> str:
    """'positive = higher in <group>', wrapped when the group name is long."""
    if len(group) > 24:
        return f"{pole} = {verb} in\n{group}"
    return f"{pole} = {verb} in {group}"


def draw_metric(fig, ax, ranked: pd.DataFrame, tag: str, side_pos: str,
                side_neg: str, ora_txt: str, hit_col: str, value_col: str):
    """Rank-metric landscape + set-member dots for one contrast."""
    score = ranked[value_col].values
    segs = [((xi, 0), (xi, yi)) for xi, yi in zip(ranked["frac"], score)]
    ax.add_collection(LineCollection(segs, colors=GREY, linewidths=0.7, zorder=1))
    mem = ranked[ranked["in_set"]]
    hit = mem[mem[hit_col]]
    oth = mem[~mem[hit_col]]
    ax.scatter(oth["frac"], oth[value_col], s=9, color=BLUE, lw=0, zorder=3)
    ax.scatter(hit["frac"], hit[value_col], s=26, color=RED, lw=0, zorder=4)
    ax.axhline(0, color="#666666", lw=0.6, zorder=2)
    if value_col == "log2FC":
        ax.axhline(LFC_CUT, color="grey", lw=0.7, ls="--", zorder=2)
        ax.axhline(-LFC_CUT, color="grey", lw=0.7, ls="--", zorder=2)
    ax.set_xlim(0, 1)
    ylo, yhi = float(np.min(score)), float(np.max(score))
    span = yhi - ylo
    ax.set_ylim(ylo - 0.12 * span, yhi + 0.30 * span)
    ax.set_ylabel(f"Rank metric ({value_col})")
    ax.tick_params(labelbottom=False)
    ax.spines[["top", "right"]].set_visible(False)
    head = f"{tag}   {ora_txt}" if tag else ora_txt
    ax.text(0.012, 0.985, head, transform=ax.transAxes,
            fontsize=8.6, color=DARK, ha="left", va="top", zorder=7)
    pos_txt = wrap_side_text("positive", "higher", side_pos)
    neg_txt = wrap_side_text("negative", "lower", side_neg)
    ax.text(0.01, 0.06, pos_txt, transform=ax.transAxes,
            fontsize=8, color=DARK, ha="left", va="bottom", zorder=5,
            linespacing=1.25)
    ax.text(0.99, 0.06, neg_txt, transform=ax.transAxes,
            fontsize=8, color=DARK, ha="right", va="bottom", zorder=5,
            linespacing=1.25)


def draw_es(fig, ax, running: np.ndarray, ranked: pd.DataFrame,
            gsea_txt: str):
    """Running-ES curve (classic GSEA middle panel) for one contrast."""
    x = np.arange(1, len(running) + 1) / len(ranked)
    ax.plot(x, running, color=DARK, lw=1.0, zorder=3)
    ax.axhline(0, color="#666666", lw=0.6, ls="--", zorder=1)
    pk = int(np.argmax(np.abs(running)))
    ax.scatter([x[pk]], [running[pk]], s=22, color=RED, lw=0, zorder=4)
    anchor_right = x[pk] <= 0.5
    ax.annotate(f"ES = {running[pk]:+.2f}", xy=(x[pk], running[pk]),
                xytext=(8 if anchor_right else -8,
                        -14 if running[pk] > 0 else 10),
                textcoords="offset points",
                ha="left" if anchor_right else "right",
                fontsize=7.5, color=DARK, zorder=6)
    ax.text(0.988, 0.95, gsea_txt, transform=ax.transAxes, fontsize=8.6,
            color=DARK, ha="right", va="top", zorder=7)
    ax.set_xlim(0, 1)
    ax.margins(y=0.18)
    ax.set_ylabel("Running ES")
    ax.tick_params(labelbottom=False)
    ax.spines[["top", "right"]].set_visible(False)


def draw_barcode(ax, ranked: pd.DataFrame, hit_col: str, label_x: bool):
    """Set-membership barcode strip on the shared rank-fraction axis."""
    mem = ranked[ranked["in_set"]]
    hit = mem[mem[hit_col]]
    oth = mem[~mem[hit_col]]
    ax.vlines(oth["frac"], 0, 1, color=BLUE, lw=0.8)
    ax.vlines(hit["frac"], 0, 1, color=RED, lw=1.4)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlim(0, 1)
    ax.spines[:].set_visible(False)
    if label_x:
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xlabel("Rank in ordered dataset (fraction of genes)")
    else:
        ax.tick_params(labelbottom=False)


def verify_texts(fig, logger) -> None:
    """Text-only bbox probe: no clipping, no overlaps (arrows excluded)."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    texts = []
    for ax in fig.axes:
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        cands = list(ax.texts) + [ax.xaxis.label, ax.yaxis.label]
        for t in ax.get_xticklabels():
            if t.get_text() and xlim[0] <= t.get_position()[0] <= xlim[1]:
                cands.append(t)
        for t in ax.get_yticklabels():
            if t.get_text() and ylim[0] <= t.get_position()[1] <= ylim[1]:
                cands.append(t)
        for t in cands:
            if t.get_text() and t.get_visible():
                texts.append((t.get_text(),
                              mtext.Text.get_window_extent(t, rend)))
    for lg in fig.legends:
        for t in lg.get_texts():
            texts.append((t.get_text(), t.get_window_extent(rend)))
    fb = fig.bbox
    outside = [s for s, bb in texts
               if not (bb.x0 >= -1 and bb.x1 <= fb.x1 + 1
                       and bb.y0 >= -1 and bb.y1 <= fb.y1 + 1)]
    overlaps = [(s1, s2) for i, (s1, b1) in enumerate(texts)
                for (s2, b2) in texts[i + 1:] if b1.overlaps(b2)]
    logger.warning(f"[set_locus] texts={len(texts)} "
                   f"outside={outside or 'none'} "
                   f"overlaps={overlaps or 'none'}")
    if outside:
        logger.warning(
            f"[set_locus] degrading: text clipped at canvas edge: {outside}")


def shrink_legend(fig, lg, logger=None) -> None:
    """Step the legend font down until the row fits inside the canvas.

    Long gene-set names can exhaust the shrink range; that is a cosmetic
    defect, so the last resort is a warning, never a failed job."""
    texts = lg.get_texts()
    size = texts[0].get_fontsize() if texts else 8.5
    for _ in range(16):
        fig.canvas.draw()
        bb = lg.get_window_extent(fig.canvas.get_renderer())
        if bb.x0 >= -1 and bb.x1 <= fig.bbox.x1 + 1:
            return
        size = max(4.0, size - 0.7)
        for t in texts:
            t.set_fontsize(size)
    if logger is not None:
        logger.warning("[set_locus] degrading: legend does not fit the canvas: "
                       + (texts[0].get_text() if texts else "?"))


def render_set_locus(panels, legend_prefix: str, out_base: str,
                     formats: _t.List[str], dpi: int, logger) -> None:
    """Compose N vertically stacked set-locus panel groups and save them.

    Each panel dict: ranked, running, ora_txt, gsea_txt, tag, side_pos,
    side_neg, hit_col, label_df (gutter-labelled genes, may be None).
    """
    n = len(panels)
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9.5,
                         "xtick.labelsize": 8, "ytick.labelsize": 8})
    fig = plt.figure(figsize=(9.2, 1.2 + 4.55 * n))
    handles = [
        plt.Line2D([], [], marker="o", ls="", ms=6, color=RED,
                   label=f"{legend_prefix} genes: ORA hits"),
        plt.Line2D([], [], marker="o", ls="", ms=5, color=BLUE,
                   label="Other set genes"),
        plt.Line2D([], [], marker="o", ls="", ms=4, color=GREY,
                   label="Other genes"),
    ]
    lg = fig.legend(handles=handles, loc="upper center", ncol=3,
                    frameon=False, fontsize=8.5,
                    columnspacing=1.6, handlelength=1.2,
                    bbox_to_anchor=(0.5, 1.0))
    shrink_legend(fig, lg)
    fig.canvas.draw()
    top = lg.get_window_extent(fig.canvas.get_renderer()).y0 / fig.bbox.y1 - 0.012

    outer = fig.add_gridspec(n, 1, height_ratios=[1] * n, hspace=0.26,
                             left=0.135, right=0.975, top=top, bottom=0.085)
    for i, panel in enumerate(panels):
        gs = outer[i].subgridspec(3, 1, height_ratios=[3.1, 1.35, 0.45],
                                  hspace=0.22)
        ax_m = fig.add_subplot(gs[0])
        ax_e = fig.add_subplot(gs[1])
        ax_b = fig.add_subplot(gs[2])
        draw_metric(fig, ax_m, panel["ranked"], panel["tag"],
                    panel["side_pos"], panel["side_neg"],
                    panel["ora_txt"], panel["hit_col"],
                    panel.get("value_col", "log2FC"))
        draw_es(fig, ax_e, panel["running"], panel["ranked"],
                panel["gsea_txt"])
        draw_barcode(ax_b, panel["ranked"], panel["hit_col"],
                     label_x=(i == n - 1))
        label_df = panel.get("label_df")
        if label_df is not None and not label_df.empty:
            hit = panel["ranked"][panel["ranked"]["in_set"]]
            med = float(hit[hit[panel["hit_col"]]]["frac"].median()) \
                if hit[panel["hit_col"]].shape[0] else 0.5
            ladder_labels(fig, ax_m, label_df,
                          0.60 if med < 0.5 else 0.46,
                          panel.get("value_col", "log2FC"))
    verify_texts(fig, logger)
    for fmt in formats:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi, format=fmt)
    logger.info(f"saved figure: {out_base}.{formats[0]}"
                + (f" (+{len(formats) - 1} more)" if len(formats) > 1 else ""))
    plt.close(fig)


def reversal_core(panels, max_labels: int, direction: str = None):
    """Genes significant in the first panel's ORA direction and significant
    with the opposite sign in the last panel (endpoint reversal); labelled.
    Red marks = each panel's own dominant-direction ORA hits."""
    first, last = panels[0], panels[-1]
    if direction is None:
        direction, _row = dominant_ora(first["ora"], first["set_name"])
    first_col = "ora_hit" if direction == "up" else "down_sig"
    last_col = "down_sig" if direction == "up" else "ora_hit"
    for panel in panels:
        d, _r = dominant_ora(panel["ora"], panel["set_name"])
        panel["hit_col"] = "ora_hit" if d == "up" else "down_sig"
    f_hit = set(first["ranked"][first["ranked"][first_col]]["gene"])
    l_opp = set(last["ranked"][last["ranked"][last_col]]["gene"])
    core = f_hit & l_opp
    for panel in panels:
        mem = panel["ranked"][panel["ranked"]["in_set"]]
        sub = mem[mem["gene"].isin(core)].copy()
        if len(sub) > max_labels:
            vc = panel.get("value_col", "log2FC")
            sub = (sub.nlargest(max_labels, vc, keep="all")
                   if direction == "up"
                   else sub.nsmallest(max_labels, vc, keep="all"))
        panel["label_df"] = sub
    return core, direction


def build_panel(ranked: pd.DataFrame, running: np.ndarray,
                ora: pd.DataFrame, set_name: str, gsea_row, tag: str,
                side_pos: str, side_neg: str, hit_col: str,
                value_col: str = "log2FC",
                ora_direction: str = None) -> dict:
    return dict(ranked=ranked, running=running, ora=ora, set_name=set_name,
                gsea_row=gsea_row, tag=tag, side_pos=side_pos,
                side_neg=side_neg, hit_col=hit_col, label_df=None,
                value_col=value_col,
                ora_txt=ora_stat_text(ora, set_name, len(ranked),
                                      ora_direction),
                gsea_txt=gsea_stat_text(gsea_row))


def render_concordance(deg_paths, up_lists, down_lists, ora_tables,
                       members_tables, chain, set_name: str,
                       legend_prefix: str, out_base: str,
                       formats: _t.List[str], dpi: int, max_labels: int,
                       logger, value_col: str = "log2FC",
                       gene_col: str = "gene", logfc_col: str = "log2FC",
                       padj_col: str = "pval_adj") -> None:
    """Concordance chain figure for ORA-only pathways (single coordinate
    system): x = log2FC of the first contrast, y = log2FC of the second;
    rescue behaviour lands in the anti-diagonal quadrants. Marginal density
    panels per axis; ORA (over-representation) statistics only — designed
    for sets whose GSEA is not significant. Hit provenance is encoded by
    marker shape (circle = first contrast, triangle = second, star = both).
    """
    frames = []
    rename = {logfc_col: "log2FC", padj_col: "pval_adj", gene_col: "gene"}
    value_col = rename.get(value_col, value_col)
    for path in deg_paths:
        d = (pd.read_csv(path, sep="\t") if str(path).endswith(".tsv")
             else pd.read_csv(path))
        d = d.rename(columns={k: v for k, v in rename.items() if k != v})
        frames.append(d.dropna(subset=[value_col, "pval_adj"]))
    members = set()
    for mt in members_tables:
        tab = pd.read_csv(mt, sep="\t")
        if "in_set" in tab.columns:
            mask = tab["in_set"].astype(str).str.lower().eq("true")
            tab = tab[mask]
        members |= set(tab["gene"])
    hit_sets = []
    for up, down in zip(up_lists, down_lists):
        hit_sets.append(members
                        & (set(open(up).read().split())
                           | set(open(down).read().split())))

    a = frames[0][["gene", value_col, "pval_adj"]]
    b = frames[1][["gene", value_col, "pval_adj"]]
    m = a.merge(b, on="gene", suffixes=("_A", "_B"))
    xcol, ycol = f"{value_col}_A", f"{value_col}_B"
    m["mem"] = m["gene"].isin(members)
    m["hitA"] = m["gene"].isin(hit_sets[0])
    m["hitB"] = m["gene"].isin(hit_sets[1])
    hit_m, mem_m = m["hitA"] | m["hitB"], m["mem"]
    lo = min(m[xcol].min(), m[ycol].min())
    hi = max(m[xcol].max(), m[ycol].max())
    pad = 0.05 * (hi - lo)
    lim = (lo - pad, hi + pad)
    neg, pos = [], []
    for item in chain:
        neg.append(item["control"])
        pos.append(item["experimental"])

    fig = plt.figure(figsize=(8.8, 8.0))
    handles = [
        plt.Line2D([], [], marker="o", ls="", ms=6, color=RED,
                   label=f"ORA hits in A only"),
        plt.Line2D([], [], marker="^", ls="", ms=6, color=RED,
                   label=f"ORA hits in B only"),
        plt.Line2D([], [], marker="*", ls="", ms=8, color=RED,
                   label="ORA hits in both"),
        plt.Line2D([], [], marker="o", ls="", ms=5, color=BLUE,
                   label=f"{legend_prefix} genes"),
        plt.Line2D([], [], marker="o", ls="", ms=4, color=GREY,
                   label="Other genes"),
    ]
    lg = fig.legend(handles=handles, loc="upper center", ncol=5,
                    frameon=False, fontsize=7.5, columnspacing=1.1,
                    handlelength=1.2, bbox_to_anchor=(0.5, 1.0))
    shrink_legend(fig, lg)
    fig.canvas.draw()
    top = (lg.get_window_extent(fig.canvas.get_renderer()).y0
           / fig.bbox.y1 - 0.012)
    gs = fig.add_gridspec(2, 2, width_ratios=[6, 1.15],
                          height_ratios=[1.15, 6], wspace=0.05, hspace=0.05,
                          left=0.125, right=0.875, top=top, bottom=0.115)
    ax_top = fig.add_subplot(gs[0, 0])
    ax_r = fig.add_subplot(gs[1, 1])
    ax_m = fig.add_subplot(gs[1, 0])
    ax_s = fig.add_subplot(gs[0, 1])
    ax_top.sharex(ax_m)
    ax_r.sharey(ax_m)

    xs = np.linspace(lim[0], lim[1], 300)
    for arr, col, lw in ((m[xcol], GREY, 1.2),
                         (m.loc[mem_m, xcol], BLUE, 1.4)):
        if len(arr) > 1 and np.std(arr) > 0:
            dens = gaussian_kde(arr)(xs)
            ax_top.plot(xs, dens / dens.max(), color=col, lw=lw)
    rng = ax_top.get_ylim()
    ax_top.scatter(m.loc[hit_m, xcol], np.full(int(hit_m.sum()), rng[0]),
                   marker="|", s=26, color=RED, lw=1.0, clip_on=False)
    ax_top.scatter(m.loc[mem_m & ~hit_m, xcol],
                   np.full(int((mem_m & ~hit_m).sum()), rng[0]),
                   marker="|", s=18, color=BLUE, lw=0.9, clip_on=False)
    ax_top.set_ylim(rng[0] * 1.25, rng[1] * 1.15)
    ax_top.set_yticks([])
    ax_top.tick_params(labelbottom=False)
    ax_top.legend(handles=[plt.Line2D([], [], color=GREY, lw=1.2),
                           plt.Line2D([], [], color=BLUE, lw=1.4)],
                  labels=["All genes", "Set genes"], loc="upper left",
                  frameon=False, fontsize=7.5, handlelength=1.4,
                  borderaxespad=0.15)

    for arr, col, lw in ((m[ycol], GREY, 1.2),
                         (m.loc[mem_m, ycol], BLUE, 1.4)):
        if len(arr) > 1 and np.std(arr) > 0:
            dens = gaussian_kde(arr)(xs)
            ax_r.plot(dens / dens.max(), xs, color=col, lw=lw)
    rngx = ax_r.get_xlim()
    ax_r.scatter(np.full(int(hit_m.sum()), rngx[0]), m.loc[hit_m, ycol],
                 marker="_", s=26, color=RED, lw=1.0, clip_on=False)
    ax_r.scatter(np.full(int((mem_m & ~hit_m).sum()), rngx[0]),
                 m.loc[mem_m & ~hit_m, ycol],
                 marker="_", s=18, color=BLUE, lw=0.9, clip_on=False)
    ax_r.set_xlim(rngx[0] * 1.25, rngx[1] * 1.15)
    ax_r.set_xticks([])
    ax_r.tick_params(labelleft=False)

    ax_m.scatter(m.loc[~mem_m, xcol], m.loc[~mem_m, ycol],
                 s=4, color=GREY, alpha=0.55, linewidths=0)
    ax_m.scatter(m.loc[mem_m & ~hit_m, xcol], m.loc[mem_m & ~hit_m, ycol],
                 s=9, color=BLUE, alpha=0.8, linewidths=0)
    both_m = m["hitA"] & m["hitB"]
    for mask, mk, sz in ((m["hitA"] & ~m["hitB"], "o", 15),
                         (m["hitB"] & ~m["hitA"], "^", 15),
                         (both_m, "*", 22)):
        ax_m.scatter(m.loc[mask, xcol], m.loc[mask, ycol],
                     s=sz, color=RED, alpha=0.9, linewidths=0, marker=mk)
    ax_m.axhline(0, color=DARK, ls="--", lw=0.7, alpha=0.6)
    ax_m.axvline(0, color=DARK, ls="--", lw=0.7, alpha=0.6)
    for v in (-1, 1):
        ax_m.axhline(v, color=DARK, ls=":", lw=0.5, alpha=0.4)
        ax_m.axvline(v, color=DARK, ls=":", lw=0.5, alpha=0.4)
    ax_m.set_xlim(lim)
    ax_m.set_ylim(lim)
    ax_m.set_xlabel("A: log2 fold change")
    ax_m.set_ylabel("B: log2 fold change")

    lab = m[hit_m].reindex(
        (m.loc[hit_m, xcol].abs() + m.loc[hit_m, ycol].abs())
        .sort_values(ascending=False).index
    ).head(max_labels)
    half = (max_labels + 1) // 2
    for side, grp in ((1, lab[lab[xcol] >= 0]), (-1, lab[lab[xcol] < 0])):
        for k, (_, r) in enumerate(grp.head(half).iterrows()):
            yk = 0.82 - 0.13 * k
            ax_m.annotate(r["gene"], (r[xcol], r[ycol]),
                          textcoords="axes fraction",
                          xytext=(0.985 if side > 0 else 0.015, yk),
                          fontsize=7, color=LABEL_RED,
                          ha="right" if side > 0 else "left", va="center",
                          arrowprops=dict(arrowstyle="-", lw=0.5,
                                          color=LABEL_RED, alpha=0.55,
                                          shrinkA=2, shrinkB=3))

    stat_lines = []
    for i, ora in enumerate(
            (pd.read_csv(t, sep="\t") for t in ora_tables)):
        direction, row = dominant_ora(ora, set_name)
        stat_lines.append(
            f"{'AB'[i]} over-representation (ORA) {direction}: "
            f"{int(row['k'])}/{int(row['K'])}, padj = {row['padj']:.3g}")
    stat_lines.append(f"N = {len(m):,} genes (both contrasts)")
    quad = {"TR": (m[xcol] > 0) & (m[ycol] > 0),
            "TL": (m[xcol] <= 0) & (m[ycol] > 0),
            "BL": (m[xcol] <= 0) & (m[ycol] <= 0),
            "BR": (m[xcol] > 0) & (m[ycol] <= 0)}
    spot = {"TR": (0.98, 0.98, "right", "top"),
            "TL": (0.02, 0.98, "left", "top"),
            "BL": (0.02, 0.02, "left", "bottom"),
            "BR": (0.98, 0.02, "right", "bottom"),
            "TC": (0.5, 0.98, "center", "top"),
            "BC": (0.5, 0.02, "center", "bottom")}
    order = (sorted(quad, key=lambda q: int(quad[q].sum())) + ["TC", "BC"])
    stats = ax_m.text(0, 0, "\n".join(stat_lines), transform=ax_m.transAxes,
                      fontsize=8.0, color=DARK)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    def text_box(t):
        if isinstance(t, matplotlib.text.Annotation):
            return matplotlib.text.Text.get_window_extent(t, renderer)
        return t.get_window_extent(renderer=renderer)

    others = [text_box(t) for t in fig.findobj(matplotlib.text.Text)
              if t is not stats and t.get_visible() and t.get_text().strip()]

    def clashes(bb):
        return any(min(bb.x1, b.x1) - max(bb.x0, b.x0) > 1
                   and min(bb.y1, b.y1) - max(bb.y0, b.y0) > 1
                   for b in others)

    chosen = order[-1]
    for q in order:
        x, y, ha, va = spot[q]
        stats.set_position((x, y))
        stats.set_ha(ha)
        stats.set_va(va)
        fig.canvas.draw()
        if not clashes(text_box(stats)):
            chosen = q
            break
    logger.info(f"concordance ORA annotation placed at spot {chosen}")
    ax_s.axis("off")

    fig.text(0.5, 0.012,
             f"A: positive = {pos[0]} \u00b7 negative = {neg[0]}",
             color=DARK, fontsize=8.6, ha="center", va="bottom")
    fig.text(0.012, 0.5,
             f"B: positive = {pos[1]} \u00b7 negative = {neg[1]}",
             color=DARK, fontsize=8.6, rotation=90, ha="left", va="center")

    verify_texts(fig, logger)
    for fmt in formats:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi, format=fmt)
    logger.info(f"saved concordance figure: {out_base}.{formats[0]}"
                + (f" (+{len(formats) - 1} more)" if len(formats) > 1 else ""))
    plt.close(fig)


def render_single(ranked: pd.DataFrame, running: np.ndarray,
                  ora: pd.DataFrame, set_name: str, gsea_csv: str,
                  legend_prefix: str, out_base: str, formats: _t.List[str],
                  dpi: int, max_labels: int, logger,
                  value_col: str = "log2FC") -> None:
    """Single-contrast set-locus figure (rank_aligned replacement)."""
    if "frac" not in ranked.columns or "down_sig" not in ranked.columns:
        ranked = ranked.copy()
        if "frac" not in ranked.columns:
            ranked["frac"] = ranked["rank"] / len(ranked)
        if "down_sig" not in ranked.columns:
            ranked["down_sig"] = (ranked["in_set"]
                                  & (ranked["log2FC"] <= -LFC_CUT)
                                  & (ranked["pval_adj"] < PADJ_CUT))
    table = load_gsea_table(gsea_csv)
    row = gsea_row(table, set_name)
    direction, _r = dominant_ora(ora, set_name)
    hit_col = "ora_hit" if direction == "up" else "down_sig"
    panel = build_panel(ranked, running, ora, set_name, row, "",
                        "the up-regulated side", "the down-regulated side",
                        hit_col)
    mem = ranked[ranked["in_set"]]
    sub = mem[mem[hit_col]].copy()
    if len(sub) > max_labels:
        sub = (sub.nlargest(max_labels, value_col, keep="all")
               if direction == "up"
               else sub.nsmallest(max_labels, value_col, keep="all"))
    panel["label_df"] = sub
    render_set_locus([panel], legend_prefix, out_base, formats, dpi,
                     logger)


def parse_args(argv: _t.List[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", required=False, default="",
                        help="compare_design.json of the tissue/counter "
                             "(pseudobulk layout; alternative to --chain-json)")
    parser.add_argument("--tissue", required=False, default="")
    parser.add_argument("--comparison", required=False, default="",
                        help="design comparison name (contrast prefix)")
    parser.add_argument("--chain-json", required=False, default="",
                        help='JSON list of chain items '
                             '[{"contrast": ..., "control": ..., '
                             '"experimental": ...}, ...] in chain order; '
                             'when given, --design/--tissue/--comparison '
                             'are unused (RNAseq layout)')
    parser.add_argument("--set", required=False, default=None, dest="set_name")
    parser.add_argument("--sets-roster", default="",
                        help="batch mode: chains.tsv policy roster; process "
                             "every selected set of --unit and --stem")
    parser.add_argument("--unit", default="",
                        help="batch mode unit: "
                             "counter/mode/tissue/comparison/cell_type")
    parser.add_argument("--stem", default="",
                        help="batch mode stem: set_locus_chain | "
                             "set_locus_concordance")
    parser.add_argument("--focus-root", default="",
                        help="batch mode: function/go_kegg/<counter>/<mode>/<tissue>")
    parser.add_argument("--force-rerun", action="store_true", default=False)
    parser.add_argument("--done-file", default="")
    parser.add_argument("--legend-prefix", default="Gene-set")
    parser.add_argument("--members", nargs="+", required=False, default=None,
                        help="data_ranked_set_members.tsv per contrast (chain order)")
    parser.add_argument("--es-curves", nargs="+", required=False, default=None)
    parser.add_argument("--ora-tables", nargs="+", required=False, default=None)
    parser.add_argument("--focus-dirs", nargs="+", required=False, default=None,
                        help="per-contrast set_focus dirs (chain order); "
                             "alternative to --members/--es-curves/--ora-tables")
    parser.add_argument("--gsea-tables", nargs="+", required=True)
    parser.add_argument("--value-col", default="log2FC")
    parser.add_argument("--gene-col", default="gene",
                        help="gene column of the DEG tables (concordance); "
                             "renamed to gene internally (default: gene)")
    parser.add_argument("--logfc-col", default="log2FC",
                        help="log2 fold-change column of the DEG tables; "
                             "renamed to log2FC internally (default: log2FC)")
    parser.add_argument("--padj-col", default="pval_adj",
                        help="adjusted p-value column of the DEG tables; "
                             "renamed to pval_adj internally "
                             "(default: pval_adj)")
    parser.add_argument("--pattern", default="auto",
                        choices=["auto", "A_up_B_down", "A_down_B_up"],
                        help="reversal direction; auto = first panel's "
                             "dominant ORA side (override for bimodal sets)")
    parser.add_argument("--figures", nargs="+", default=["set_locus"],
                        choices=["set_locus", "concordance"],
                        help="figure methods to render; concordance = "
                             "single-coordinate-system A x B log2FC chain "
                             "for ORA-only pathways")
    parser.add_argument("--degs", nargs="+", default=None,
                        help="DEG tables per contrast (concordance)")
    parser.add_argument("--up-lists", nargs="+", default=None,
                        help="up_genes.txt per contrast (concordance)")
    parser.add_argument("--down-lists", nargs="+", default=None,
                        help="down_genes.txt per contrast (concordance)")
    parser.add_argument("--concordance-out", default="",
                        help="output base for the concordance figure")
    parser.add_argument("--max-labels", type=int, default=5)
    parser.add_argument("-o", "--out", required=True)
    parser.add_argument("-f", "--format", action="append", dest="formats")
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("-l", "--log", default="")
    return parser.parse_args(argv)


_ID_SUFFIX = __import__("re").compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+|gset(?::[0-9]+)?)\)$")


def norm_set(name):
    """Comparison key that ignores the per-unit '(ID)' collision suffix."""
    return _ID_SUFFIX.sub("", str(name))

_PATHWAY_CACHE = {}


def _resolve_set(token_or_name: str, gsea_tables) -> str:
    """Accept the .smk's path token as well as the official set name."""
    import csv as _csv
    candidates = None
    if gsea_tables:
        path = gsea_tables[0]
        try:
            key = (path, os.path.getmtime(path))
            cached = _PATHWAY_CACHE.get(path)
            if cached is not None and cached[0] == key[1]:
                candidates = cached[1]
        except OSError:
            pass
        if candidates is None:
            candidates = []
            try:
                with open(path, newline="") as fh:
                    for row in _csv.DictReader(fh):
                        name = row.get("pathway")
                        if name and name not in candidates:
                            candidates.append(name)
                _PATHWAY_CACHE[path] = (os.path.getmtime(path), candidates)
            except OSError:
                pass
    candidates = candidates or []
    if token_or_name in candidates:
        return token_or_name
    if token_or_name in candidates:
        return token_or_name
    tok = str(token_or_name).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")
    hits = [c for c in candidates
            if str(c).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "") == tok]
    if len(hits) == 1:
        return hits[0]
    import re as _re
    tok = _re.sub(r"[ _]\((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$", "",
                  str(token_or_name))
    hits = [c for c in candidates
            if _re.sub(r"[ _]\((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$", "",
                       str(c)).replace(" ", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "") == tok.replace(" ", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")]
    return hits[0] if len(hits) == 1 else token_or_name


def _path_token(name: str) -> str:
    return (str(name).replace(" ", "_").replace("/", "_")
            .replace(",", "_").replace(chr(39), "").replace(chr(34), ""))


def _setup_logger():
    import logging
    logger = logging.getLogger("set_locus_chain")
    if not logger.handlers:
        handler = logging.StreamHandler(sys.stdout)
        handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s "
                                               "| %(name)s | %(message)s"))
        logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    return logger


def _load_chain(args: argparse.Namespace) -> list:
    if args.chain_json:
        chain = json.loads(args.chain_json)
        for item in chain:
            item.setdefault("unit_contrast", item["contrast"])
        return chain
    if not (args.design and args.tissue and args.comparison):
        raise ValueError(
            "either --chain-json or all of --design/--tissue/--comparison "
            "must be given")
    with open(args.design) as fh:
        design = json.load(fh)
    chain = chain_from_design(design, args.tissue, args.comparison)
    if not chain:
        raise ValueError(
            f"comparison {args.comparison!r} not found in {args.design} "
            f"tissue {args.tissue!r}")
    return chain


def render_one(args: argparse.Namespace, chain: list, logger,
               gsea_cache: _t.Optional[dict] = None) -> None:
    """Render the selected figure method for the current args.set_name."""
    n = len(chain)
    if not (len(args.members) == len(args.es_curves)
            == len(args.ora_tables) == len(args.gsea_tables) == n):
        raise ValueError(
            f"chain has {n} contrasts but got {len(args.members)} members / "
            f"{len(args.es_curves)} ES curves / {len(args.ora_tables)} ORA "
            f"tables / {len(args.gsea_tables)} GSEA tables")
    for item, members in zip(chain, args.members):
        if not (item["unit_contrast"] in members
                or item["contrast"] in members):
            raise ValueError(
                f"members file {members} does not belong to contrast "
                f"{item['unit_contrast']!r}")

    panels = []
    for i, item in enumerate(chain):
        ranked = load_ranked(args.members[i])
        es = pd.read_csv(args.es_curves[i], sep="\t")
        running = es["running_es"].values
        if len(running) != len(ranked):
            raise ValueError(
                f"ES curve length {len(running)} != ranked list length "
                f"{len(ranked)} for {item['contrast']}")
        ora = pd.read_csv(args.ora_tables[i], sep="\t")
        if gsea_cache is not None and args.gsea_tables[i] in gsea_cache:
            table = gsea_cache[args.gsea_tables[i]]
        else:
            table = load_gsea_table(args.gsea_tables[i])
            if gsea_cache is not None:
                gsea_cache[args.gsea_tables[i]] = table
        row = gsea_row(table, args.set_name)
        letter = chr(ord("A") + i) if n > 1 else ""
        tag = letter
        side_pos = item["experimental"]
        side_neg = item["experimental"]
        panels.append(build_panel(ranked, running, ora, args.set_name, row,
                                  tag, side_pos, side_neg, "ora_hit",
                                  args.value_col))
    if n == 1 and "set_locus" in args.figures:
        render_single(panels[0]["ranked"], panels[0]["running"],
                      panels[0]["ora"], args.set_name, args.gsea_tables[0],
                      args.legend_prefix, args.out,
                      args.formats or ["png"], args.dpi, args.max_labels,
                      logger)
    elif n > 1 and "set_locus" in args.figures:
        if args.pattern == "auto":
            pattern_dir = None
        else:
            pattern_dir = "up" if args.pattern == "A_up_B_down" else "down"
            first_col = "ora_hit" if pattern_dir == "up" else "down_sig"
            panels[0]["hit_col"] = first_col
            panels[-1]["hit_col"] = ("down_sig" if pattern_dir == "up"
                                     else "ora_hit")
            panels[0]["ora_txt"] = ora_stat_text(
                panels[0]["ora"], args.set_name, len(panels[0]["ranked"]),
                pattern_dir)
            last_dir = "down" if pattern_dir == "up" else "up"
            panels[-1]["ora_txt"] = ora_stat_text(
                panels[-1]["ora"], args.set_name, len(panels[-1]["ranked"]),
                last_dir)
        core, direction = reversal_core(panels, args.max_labels, pattern_dir)
        logger.info(f"comparison {args.comparison or chain[0]['contrast']}: "
                    f"{n} panels "
                    f"({[c['contrast'] for c in chain]}), first-dominant "
                    f"direction {direction}, reversal core {len(core)} genes")
        render_set_locus(panels, args.legend_prefix, args.out,
                         args.formats or ["png"], args.dpi, logger)
    if "concordance" in args.figures:
        if not (args.degs and args.up_lists and args.down_lists
                and args.concordance_out):
            raise ValueError(
                "concordance figure requires --degs, --up-lists, "
                "--down-lists and --concordance-out")
        if not (len(args.degs) == len(args.up_lists)
                == len(args.down_lists) == n):
            raise ValueError(
                f"chain has {n} contrasts but got {len(args.degs)} DEG / "
                f"{len(args.up_lists)} up lists / {len(args.down_lists)} "
                f"down lists")
        render_concordance(args.degs, args.up_lists, args.down_lists,
                           args.ora_tables, args.members, chain,
                           args.set_name, args.legend_prefix,
                           args.concordance_out,
                           args.formats or ["png"], args.dpi,
                           args.max_labels, logger,
                           value_col=args.value_col,
                           gene_col=args.gene_col,
                           logfc_col=args.logfc_col,
                           padj_col=args.padj_col)


def _files_newest_mtime(paths: _t.List[str]) -> float:
    return max((os.path.getmtime(p) for p in paths if p and os.path.exists(p)),
               default=0.0)


def run_batch(args: argparse.Namespace, chain: list, logger) -> None:
    """Batch one comparison/cell/stem: walk rostered sets, render + cache."""
    if args.stem not in ("set_locus_chain", "set_locus_concordance"):
        raise ValueError(f"unknown --stem {args.stem!r}")
    figure = "set_locus" if args.stem == "set_locus_chain" else "concordance"
    args.figures = [figure]
    parts = args.unit.split("/")
    if len(parts) != 5:
        raise ValueError(
            f"--unit must be counter/mode/tissue/comparison/cell_type: "
            f"{args.unit!r}")
    counter, mode, tissue, comparison, cell_type = parts
    rows = []
    with open(args.sets_roster) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            r = ln.rstrip("\n").split("\t")
            if (r[0] == counter and r[1] == mode and r[2] == tissue
                    and r[3] == comparison and r[4] == cell_type
                    and r[7] == figure):
                rows.append(r)
    seen = set()
    tokens = []
    for r in rows:
        tok = _path_token(r[5])
        if tok not in seen:
            seen.add(tok)
            tokens.append((tok, r[5], r[6].split(",")))
    logger.info(f"batch {args.unit} [{args.stem}]: {len(tokens)} set(s)")
    os.makedirs(args.out, exist_ok=True)
    out_root = args.out
    formats = args.formats or ["png"]
    force = bool(args.force_rerun)
    default_legend = args.legend_prefix == "Gene-set"
    gsea_cache = {}
    shared_inputs = [args.design, args.sets_roster] + list(args.gsea_tables or [])
    if figure == "concordance":
        shared_inputs += list(args.degs or []) + list(args.up_lists or []) + list(args.down_lists or [])
    processed = skipped = 0
    for token, set_name, contrasts in tokens:
        focus_dirs = [os.path.join(args.focus_root, c, cell_type,
                                   "set_focus", token) for c in contrasts]
        args.members = [os.path.join(d, "data_ranked_set_members.tsv") for d in focus_dirs]
        args.es_curves = [os.path.join(d, "data_es_curve.tsv") for d in focus_dirs]
        args.ora_tables = [os.path.join(d, "ora.tsv") for d in focus_dirs]
        for p in args.members + args.es_curves + args.ora_tables:
            if not os.path.isfile(p):
                raise FileNotFoundError(f"set_focus input missing: {p}")
        out_base = os.path.join(args.out, token, args.stem)
        os.makedirs(os.path.dirname(out_base), exist_ok=True)
        expected = [f"{out_base}.{fmt}" for fmt in formats]
        newest = _files_newest_mtime(shared_inputs + args.members + args.es_curves + args.ora_tables)
        if (not force and expected
                and all(os.path.isfile(p) and os.path.getmtime(p) >= newest
                        for p in expected)):
            skipped += 1
            continue
        args.set_name = _resolve_set(set_name, args.gsea_tables)
        args.legend_prefix = args.set_name if default_legend else args.legend_prefix
        args.out = out_base
        args.concordance_out = out_base
        render_one(args, chain, logger, gsea_cache=gsea_cache)
        args.out = out_root
        args.legend_prefix = "Gene-set" if default_legend else args.legend_prefix
        processed += 1
    logger.info(f"batch {args.unit} [{args.stem}]: processed={processed} "
                f"cached={skipped} total={len(tokens)}")
    if args.done_file:
        done_path = os.path.abspath(args.done_file)
        os.makedirs(os.path.dirname(done_path), exist_ok=True)
        with open(done_path, "w") as fh:
            fh.write(__import__("time").strftime("%Y%m%d_%H%M%S") + "\n")


def main() -> None:
    args = parse_args(sys.argv[1:])
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    import logging
    logger = _setup_logger()
    chain = _load_chain(args)
    if args.sets_roster:
        run_batch(args, chain, logger)
        return
    if args.focus_dirs:
        args.members = [os.path.join(d, "data_ranked_set_members.tsv")
                        for d in args.focus_dirs]
        args.es_curves = [os.path.join(d, "data_es_curve.tsv")
                          for d in args.focus_dirs]
        args.ora_tables = [os.path.join(d, "ora.tsv")
                           for d in args.focus_dirs]
    if not (args.members and args.es_curves and args.ora_tables):
        raise ValueError(
            "either --members/--es-curves/--ora-tables or --focus-dirs "
            "must be given")
    if not args.set_name:
        raise ValueError("--set is required outside batch mode")
    args.set_name = _resolve_set(args.set_name, args.gsea_tables)
    if args.legend_prefix == "Gene-set":
        args.legend_prefix = args.set_name
    render_one(args, chain, logger)


if __name__ == "__main__":
    main()
