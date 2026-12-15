#!/usr/bin/env python3
"""Chain response-pattern overview of one RNAseq chain across gene sets.

The RNAseq analog of bin/overview_patterns.py (pseudobulk version: one
gene set across cell types).  Bulk RNAseq has no cell-type dimension, so
the row dimension is the gene set: one figure per chain, one row per
selected gene set, every row sharing the chain's contrast steps.

Two views over the selected chain rows (chains.tsv figure in
set_locus|concordance):

  nes_slope_matrix  NES trajectory slope panel + ORA padj matrix panel

plus summary.tsv with the plotted statistics.  Response classes follow
the dominant-direction rule documented in
modules/function/rnaseq_ora_gsea/README.md; the class is decided from the
NES signs of the FIRST and LAST chain contrasts (identical to the
pseudobulk two-contrast rule for chains of two).  Legend entries render
only categories present; formal figures carry no title.  The renderer
hard-fails on text overlap or clipping (墨迹级自检拒图).
"""
import argparse
import json
import logging
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from discover_chains import norm_set, path_set, read_stats
from overview_patterns import SIG, GROUP_ORDER, fmt_p, step_nature, cell_paint

RED, BLUE, GREY = "#D73027", "#4575B4", "#EBEBEB"


def parse_args(argv):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--chain", required=True,
                    help="chain name or its path token")
    ap.add_argument("--chains", required=True,
                    help="annotated set_locus_chains.tsv")
    ap.add_argument("--stat-manifest", required=True)
    ap.add_argument("--comparisons", required=True,
                    help="JSON dict contrast -> {control_group_name, "
                         "experimental_group_name} for this genome")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--format", action="append", default=None, metavar="FMT",
                    help="figure format, repeatable (default: png)")
    ap.add_argument("--dpi", type=int, default=300)
    return ap.parse_args(argv)


def collect(args, rows, contrasts, labels):
    """One record per (set, contrast) of the chain's selected rows."""
    stats = read_stats(args.stat_manifest)
    out = []
    for r in rows:
        set_name = r[2]
        for contrast in contrasts:
            unit = f"{args.genome}/{contrast}"
            entry = stats.get(unit)
            if entry is None:
                raise SystemExit(f"missing stats manifest entry for {unit}")
            pair = entry.stats(set_name)
            g = pd.read_csv(entry.gsea_csv)
            match = g[g["pathway"] == set_name]
            if match.empty:
                match = g[g["pathway"].map(norm_set) == norm_set(set_name)]
            if match.empty:
                raise SystemExit(
                    f"set {set_name!r} absent from {entry.gsea_csv}")
            g = match.iloc[0]
            rec = {"set": set_name, "contrast": contrast,
                   "contrast_label": labels[contrast]}
            for d in ("up", "down"):
                rec[f"ora_{d}_k"] = pair[d]["k"]
                rec[f"ora_{d}_K"] = pair[d]["K"]
                rec[f"ora_{d}_padj"] = pair[d]["padj"]
            rec["nes"] = float(g["NES"])
            rec["gsea_padj"] = float(g["padj"])
            out.append(rec)
    df = pd.DataFrame(out)
    labs, traj = {}, {}
    for name, sub in df.groupby("set"):
        a = dict(zip(sub["contrast"], sub["ora_up_padj"]))
        b = dict(zip(sub["contrast"], sub["ora_down_padj"]))
        nes = dict(zip(sub["contrast"], sub["nes"]))
        bal = any(max(a[t], b[t]) < SIG
                  and abs(-np.log10(a[t]) + np.log10(b[t])) < 2
                  for t in a)
        da = np.sign(nes[contrasts[0]])
        db = np.sign(nes[contrasts[-1]])
        if bal:
            labs[name] = "Bidirectional dysregulation"
            traj[name] = "split"
        elif da != db:
            labs[name] = "Reversible"
            traj[name] = ("rescue (up->down)" if da > 0
                          else "recovery (down->up)")
        elif da < 0:
            labs[name] = "Sustained down-regulation"
            traj[name] = "sustained down (down->down)"
        else:
            labs[name] = "Sustained up-regulation"
            traj[name] = "sustained up (up->up)"
    df["group"] = df["set"].map(labs)
    df["trajectory"] = df["set"].map(traj)
    df["response_nature"] = [step_nature(r.ora_up_padj, r.ora_down_padj,
                                         r.nes, r.gsea_padj)
                             for _, r in df.iterrows()]
    conflict = []
    for _, r in df.iterrows():
        dom = None
        if r.ora_up_padj < SIG and r.ora_down_padj >= SIG:
            dom = 1
        elif r.ora_down_padj < SIG and r.ora_up_padj >= SIG:
            dom = -1
        elif r.ora_up_padj < SIG and r.ora_down_padj < SIG:
            dom = 1 if r.ora_up_padj <= r.ora_down_padj else -1
        conflict.append("conflict" if dom is not None
                        and dom != np.sign(r.nes) else "")
    df["conflict"] = conflict
    df["contrast_tag"] = df["contrast"].map(
        {c: chr(ord("A") + i) for i, c in enumerate(contrasts)})
    return df


def ordered_sets(df):
    return [s for g in GROUP_ORDER
            for s in sorted(df[df["group"] == g]["set"].unique())]


def assert_no_text_overlaps(fig, tag):
    """Hard gate: text bboxes must neither overlap nor leave the canvas."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    items = []
    for ax in fig.axes:
        cands = list(ax.texts) + [ax.xaxis.label, ax.yaxis.label]
        cands += [t for t in ax.get_xticklabels() if t.get_text()]
        cands += [t for t in ax.get_yticklabels() if t.get_text()]
        for t in cands:
            if t.get_text() and t.get_visible():
                items.append((t.get_text()[:46],
                              t.get_window_extent(renderer=rend)))
        lg = ax.get_legend()
        if lg is not None:
            for t in lg.get_texts():
                if t.get_text() and t.get_visible():
                    items.append((t.get_text()[:46],
                                  t.get_window_extent(renderer=rend)))
    fb = fig.bbox
    problems = []
    for name, b in items:
        if (b.x0 < -1 or b.y0 < -1 or b.x1 > fb.x1 + 1 or b.y1 > fb.y1 + 1):
            problems.append(f"OUT_OF_CANVAS [{name}] "
                            f"bbox=({b.x0:.0f},{b.y0:.0f},"
                            f"{b.x1:.0f},{b.y1:.0f})")
    for i, (n1, b1) in enumerate(items):
        for n2, b2 in items[i + 1:]:
            if b1.overlaps(b2):
                problems.append(f"TEXT_OVERLAP [{n1}] x [{n2}]")
    if problems:
        raise RuntimeError(
            f"{tag} text-layout self-check failed ({len(problems)}): "
            + "; ".join(problems[:12]))


def draw(df, contrasts, labels, out_base, fmts, dpi, tag):
    sets = ordered_sets(df)
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(11.2, max(7.6, 3.6 + 0.46 * len(sets))),
        gridspec_kw={"height_ratios": [2.1, 1.0], "hspace": 0.18})
    gcol = {g: plt.cm.Set2(i / 3) for i, g in enumerate(GROUP_ORDER)}
    labs = []
    for name in sets:
        sub = df[df["set"] == name].set_index("contrast_tag")
        tags = [chr(ord("A") + i) for i in range(len(contrasts))]
        nes = [sub.loc[t, "nes"] for t in tags]
        ps = [sub.loc[t, "gsea_padj"] for t in tags]
        grp = sub.iloc[0]["group"]
        ax1.plot(range(len(contrasts)), nes, "-", color=gcol[grp], lw=1.8)
        ax1.scatter(range(len(contrasts)), nes, s=32, zorder=3,
                    c=[gcol[grp] if p < SIG else "white" for p in ps],
                    edgecolors=gcol[grp], linewidths=1.4)
        labs.append((nes[-1], name, gcol[grp]))
    labs.sort(key=lambda t: t[0])
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    probe = ax1.text(0, 0, "probe", fontsize=6.8)
    h_px = probe.get_window_extent(renderer=rend).height
    probe.remove()
    inv = ax1.transData.inverted()
    y_px = inv.transform((0, 0))[1] - inv.transform((0, h_px))[1]
    min_gap = max(0.26, abs(y_px) * 1.25)
    prev = -99.0
    for y0, name, col in labs:
        y2 = max(y0, prev + min_gap)
        ax1.plot([len(contrasts) - 1 + 0.015, len(contrasts) - 1 + 0.05],
                 [y0, y2], color=col, lw=0.6)
        ax1.text(len(contrasts) - 1 + 0.065, y2, name, fontsize=6.8,
                 va="center", color=col)
        prev = y2
    ax1.axhline(0, color="#999999", lw=0.8, ls="--")
    ax1.set_xticks(range(len(contrasts)))
    ax1.set_xticklabels([labels[c].replace(" vs ", "\nvs\n")
                         for c in contrasts], fontsize=8.5)
    ax1.set_ylabel("GSEA NES", fontsize=9)
    ax1.set_xlim(-0.25, len(contrasts) - 0.4 + 1.95)
    ax1.tick_params(labelsize=8)
    present = [g for g in GROUP_ORDER if g in set(df["group"])]
    grp_handles = [plt.Line2D([], [], color=gcol[g], lw=2) for g in present]
    lg_grp = ax1.legend(grp_handles, present, loc="lower left",
                        bbox_to_anchor=(0, 1.005), ncol=3, frameon=False,
                        fontsize=7.5, handlelength=1.6, columnspacing=1.4)
    ax1.add_artist(lg_grp)
    mk, mlab = [], []
    if (df["gsea_padj"] < SIG).any():
        mk.append(plt.Line2D([], [], marker="o", ls="", ms=6, mfc="#888888",
                             mec="#888888"))
        mlab.append("GSEA padj < 0.05 (filled)")
    if (df["gsea_padj"] >= SIG).any():
        mk.append(plt.Line2D([], [], marker="o", ls="", ms=6, mfc="white",
                             mec="#888888", mew=1.2))
        mlab.append("GSEA padj >= 0.05, ns (hollow)")
    if mk:
        ax1.legend(mk, mlab, loc="lower right", fontsize=6.8, framealpha=0.9,
                   frameon=False)
    ax1.spines[["top", "right"]].set_visible(False)

    y = 0
    yticks, ylabels = [], []
    for grp in GROUP_ORDER:
        for name in [s for s in sets
                     if df[df["set"] == s]["group"].iloc[0] == grp]:
            sub = df[df["set"] == name].set_index("contrast_tag")
            for j, (t, kind) in enumerate([(tt, kk) for tt in
                                           [chr(ord("A") + i) for i in
                                            range(len(contrasts))]
                                           for kk in ("up", "down")]):
                p = sub.loc[t, f"ora_{kind}_padj"]
                fc, tc, _ = cell_paint(p, direction=kind)
                ax2.add_patch(Rectangle((j, y - 0.42), 0.96, 0.84,
                                        facecolor=fc, edgecolor="white",
                                        lw=1.0))
                ax2.text(j + 0.48, y, fmt_p(p) + (" ns" if p >= SIG else ""),
                         ha="center", va="center", fontsize=5.8, color=tc)
            yticks.append(y)
            ylabels.append(name)
            y -= 1
    ax2.set_yticks(yticks)
    ax2.set_yticklabels(ylabels, fontsize=7.5)
    ncols = 2 * len(contrasts)
    ax2.set_xticks([i + 0.48 for i in range(ncols)])
    ax2.set_xticklabels([f"{chr(ord('A') + i // 2)} ORA "
                         f"{'up' if i % 2 == 0 else 'down'}"
                         for i in range(ncols)], fontsize=8)
    ax2.set_xlim(-0.1, ncols + 0.1)
    ax2.set_ylim(y - 0.3, 0.7)
    ax2.tick_params(length=0)
    for sp in ax2.spines.values():
        sp.set_visible(False)
    ora_handles, ora_labels = [], []
    if (df["ora_up_padj"] < SIG).any():
        ora_handles.append(Rectangle((0, 0), 1, 1, facecolor=RED,
                                     edgecolor="none"))
        ora_labels.append("ORA up (padj < 0.05)")
    if (df["ora_down_padj"] < SIG).any():
        ora_handles.append(Rectangle((0, 0), 1, 1, facecolor=BLUE,
                                     edgecolor="none"))
        ora_labels.append("ORA down (padj < 0.05)")
    if (df[["ora_up_padj", "ora_down_padj"]] >= SIG).any().any():
        ora_handles.append(Rectangle((0, 0), 1, 1, facecolor=GREY,
                                     edgecolor="none"))
        ora_labels.append("ns (padj >= 0.05)")
    if ora_handles:
        ax2.legend(ora_handles, ora_labels,
                   loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=3,
                   frameon=False, fontsize=7.5, handlelength=1.4)
    fig.subplots_adjust(left=0.28, right=0.985, top=0.93, bottom=0.09)
    assert_no_text_overlaps(fig, tag)
    for fmt in fmts:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi if fmt == "png" else None,
                    bbox_inches="tight")
    plt.close(fig)


def main():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s")
    logger = logging.getLogger("rnaseq_chain_overview")
    args = parse_args(sys.argv[1:])
    comparisons = json.loads(args.comparisons)
    with open(args.chains) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    rows = [r for r in rows
            if r[0] == args.genome
            and (r[1] == args.chain or path_set(r[1]) == args.chain)
            and r[4] in ("set_locus", "concordance")]
    if not rows:
        raise SystemExit(
            f"no selected chain rows for {args.genome}/{args.chain}")
    chain_name = rows[0][1]
    sets = {r[2] for r in rows}
    if len(sets) < 2:
        raise SystemExit(
            f"selected chain rows of {args.genome}/{chain_name} cover "
            f"{len(sets)} gene set(s) ({', '.join(sorted(sets))}); "
            "a chain response-pattern overview needs >= 2 gene sets "
            "(same skip semantics as the pseudobulk >= 2 cell types gate)")
    contrasts = rows[0][3].split(",")
    labels = {}
    for c in contrasts:
        info = comparisons.get(c)
        if not info:
            raise SystemExit(
                f"contrast {c!r} missing from --comparisons for {args.genome}")
        labels[c] = (f"{info['control_group_name']} vs "
                     f"{info['experimental_group_name']}")
    df = collect(args, rows, contrasts, labels)
    df = df.sort_values(
        ["group", "set", "contrast_tag"],
        key=lambda s: (s.map({g: i for i, g in enumerate(GROUP_ORDER)})
                       if s.name == "group" else s))
    os.makedirs(args.outdir, exist_ok=True)
    df.to_csv(os.path.join(args.outdir, "summary.tsv"), sep="\t", index=False)
    fmts = args.format or ["png"]
    tag = f"{args.genome}/{chain_name}"
    logger.info(f"chain overview {tag}: {len(sets)} sets x "
                f"{len(contrasts)} contrasts")
    draw(df, contrasts, labels,
         os.path.join(args.outdir, "nes_slope_matrix"), fmts, args.dpi, tag)


if __name__ == "__main__":
    main()
