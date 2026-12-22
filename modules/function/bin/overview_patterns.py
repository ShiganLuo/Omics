#!/usr/bin/env python
"""Chain response-pattern overview of one gene set across cell types.

Two views over the selected chain rows (chains.tsv figure in
set_locus|concordance):

  nes_slope_matrix NES trajectory slope panel + ORA padj matrix panel

plus summary.tsv with the plotted statistics. Group labels follow the
dominant-direction rule documented in modules/function/pseudobulk_ora_gsea/README.md.
"""
import argparse
import json
import os

import ora_source
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from discover_chains import path_set  # noqa: E402

RED, BLUE, GREY = "#D73027", "#4575B4", "#EBEBEB"
SIG = 0.05
GROUP_ORDER = ["Reversible", "Sustained up-regulation",
               "Sustained down-regulation", "Bidirectional dysregulation"]


def fmt_p(p):
    return f"{p:.3f}" if p >= 1e-3 else f"{p:.1e}"


def step_nature(up, down, nes, gp):
    """Per-step response nature (six classes; module README 分类方法)."""
    both = up < SIG and down < SIG
    if both and abs(-np.log10(up) + np.log10(down)) < 2:
        return "bidirectional"
    up_sig, down_sig = up < SIG, down < SIG
    g_sig = gp < SIG
    if g_sig and nes > 0 and up_sig:
        return "coherent_up"
    if g_sig and nes < 0 and down_sig:
        return "coherent_down"
    if both:
        return "mixed"
    if g_sig and not up_sig and not down_sig:
        return "shifted_up" if nes > 0 else "shifted_down"
    if not g_sig and up_sig:
        return "local_up"
    if not g_sig and down_sig:
        return "local_down"
    if g_sig:
        return "discordant"
    return "none"


def load_stats(path):
    stats = {}
    with open(path) as fh:
        fh.readline()
        for ln in fh:
            (unit, gsea, gmt, go_up, go_down, kegg_up, kegg_down,
             gset_up, gset_down) = ln.rstrip("\n").split("\t")
            stats[unit] = ora_source.UnitOra(
                gmt, gsea, [go_up, kegg_up, gset_up],
                [go_down, kegg_down, gset_down])
    return stats


def collect(args, rows_cache=None, stats=None, gsea_cache=None):
    if rows_cache is None:
        with open(args.chains) as fh:
            fh.readline()
            rows_cache = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    rows = [r for r in rows_cache
            if r[0] == args.counter and r[1] == args.mode
            and r[2] == args.tissue and r[3] == args.comparison
            and r[5] == args.set_name and r[7] in ("set_locus", "concordance")]
    if not rows:
        raise SystemExit(f"no selected chain rows for {args.comparison}/{args.set_name}")
    cell_types = {r[4] for r in rows}
    if len(cell_types) < 2:
        raise SystemExit(
            f"selected chain rows of {args.comparison}/{args.set_name} cover "
            f"{len(cell_types)} cell type(s) ({', '.join(sorted(cell_types))}); "
            "a chain response-pattern overview needs >= 2 cell types "
            "(matches the cross_cell single_significant_cell skip)")
    if stats is None:
        stats = load_stats(args.stat_manifest)
    contrasts = rows[0][6].split(",")
    with open(args.design) as fh:
        design = json.load(fh)[args.tissue]
    labels = {}
    for c in contrasts:
        entry = design[c[len(args.tissue) + 1:]]
        labels[c] = (f"{entry['control_group_name']} vs "
                     f"{entry['experimental_group_name']}")
    out = []
    for r in rows:
        cell_type = r[4]
        for contrast in contrasts:
            unit = f"{args.counter}/{args.mode}/{args.tissue}/{contrast}/{cell_type}"
            entry = stats[unit]
            pair = entry.stats(args.set_name)
            if gsea_cache is not None:
                g_all = gsea_cache.get(entry.gsea_csv)
                if g_all is None:
                    g_all = pd.read_csv(entry.gsea_csv)
                    gsea_cache[entry.gsea_csv] = g_all
            else:
                g_all = pd.read_csv(entry.gsea_csv)
            g = g_all[g_all["pathway"] == args.set_name].iloc[0]
            rec = {"cell_type": cell_type, "contrast": contrast,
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
    for ct, sub in df.groupby("cell_type"):
        a = dict(zip(sub["contrast"], sub["ora_up_padj"]))
        b = dict(zip(sub["contrast"], sub["ora_down_padj"]))
        nes = dict(zip(sub["contrast"], sub["nes"]))
        bal = any(max(a[t], b[t]) < SIG
                  and abs(-np.log10(a[t]) + np.log10(b[t])) < 2
                  for t in a)
        da = np.sign(nes[contrasts[0]])
        db = np.sign(nes[contrasts[1]])
        if bal:
            labs[ct] = "Bidirectional dysregulation"
            traj[ct] = "split"
        elif da != db:
            labs[ct] = "Reversible"
            traj[ct] = ("rescue (up->down)" if da > 0
                        else "recovery (down->up)")
        elif da < 0:
            labs[ct] = "Sustained down-regulation"
            traj[ct] = "sustained down (down->down)"
        else:
            labs[ct] = "Sustained up-regulation"
            traj[ct] = "sustained up (up->up)"
    df["group"] = df["cell_type"].map(labs)
    df["trajectory"] = df["cell_type"].map(traj)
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
    return df, contrasts, labels


def cell_paint(padj, nes=None, direction=None):
    if padj >= SIG:
        return GREY, "#333333", 0.0
    t = min(-np.log10(padj) / 20.0, 1.0)
    base = RED if (nes is not None and nes > 0 or direction == "up") else BLUE
    rgb = np.array([int(base[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    face = 1 - (1 - rgb) * (0.25 + 0.75 * t)
    return tuple(face), ("white" if t > 0.55 else "#222222"), t


def ordered_cells(df):
    return [c for g in GROUP_ORDER
            for c in sorted(df[df["group"] == g]["cell_type"].unique())]


def draw_slope(df, contrasts, labels, out_base, fmts, dpi):
    cells = ordered_cells(df)
    disp = {c: c.replace("_", " ") for c in cells}
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(11.2, 7.6),
        gridspec_kw={"height_ratios": [2.1, 1.0], "hspace": 0.18})
    gcol = {g: plt.cm.Set2(i / 3) for i, g in enumerate(GROUP_ORDER)}
    labs = []
    for ct in cells:
        sub = df[df["cell_type"] == ct].set_index("contrast_tag")
        tags = [chr(ord("A") + i) for i in range(len(contrasts))]
        nes = [sub.loc[t, "nes"] for t in tags]
        ps = [sub.loc[t, "gsea_padj"] for t in tags]
        grp = sub.iloc[0]["group"]
        ax1.plot(range(len(contrasts)), nes, "-", color=gcol[grp], lw=1.8)
        ax1.scatter(range(len(contrasts)), nes, s=32, zorder=3,
                    c=[gcol[grp] if p < SIG else "white" for p in ps],
                    edgecolors=gcol[grp], linewidths=1.4)
        labs.append((nes[-1], disp[ct], gcol[grp]))
    labs.sort(key=lambda t: t[0])
    prev, min_gap = -99.0, 0.26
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
        ax1.legend(mk, mlab, loc="lower right", fontsize=6.8, framealpha=0.9)
    ax1.spines[["top", "right"]].set_visible(False)

    y = 0
    yticks, ylabels = [], []
    for grp in GROUP_ORDER:
        for ct in [c for c in cells
                   if df[df["cell_type"] == c]["group"].iloc[0] == grp]:
            sub = df[df["cell_type"] == ct].set_index("contrast_tag")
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
            ylabels.append(disp[ct])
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
    ax1.set_title(f"{args_set_name}: NES trajectory and ORA significance",
                  fontsize=10, loc="left", pad=26)
    for fmt in fmts:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi if fmt == "png" else None,
                    bbox_inches="tight")
    plt.close(fig)


args_set_name = ""


def run_batch(args, fmts):
    global args_set_name
    with open(args.chains) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    stats = load_stats(args.stat_manifest)
    sets = {}
    for r in rows:
        if (r[0] == args.counter and r[1] == args.mode
                and r[2] == args.tissue and r[3] == args.comparison
                and r[7] in ("set_locus", "concordance")):
            sets.setdefault(r[5], set()).add(r[4])
    names = sorted([n for n, cells in sets.items() if len(cells) >= 2],
                   key=lambda s: path_set(s))
    print(f"[overview] batch {args.comparison}: {len(names)} set(s) with >=2 cell types")
    os.makedirs(args.outdir, exist_ok=True)
    shared_paths = [args.chains, args.stat_manifest, args.design]
    seen_units = set()
    for r in rows:
        if (r[0] == args.counter and r[1] == args.mode
                and r[2] == args.tissue and r[3] == args.comparison
                and r[7] in ("set_locus", "concordance")):
            for c in r[6].split(","):
                unit = f"{r[0]}/{r[1]}/{r[2]}/{c}/{r[4]}"
                if unit in seen_units or unit not in stats:
                    continue
                seen_units.add(unit)
                e = stats[unit]
                shared_paths += [e.gmt, e.gsea_csv] + e.up_files + e.down_files
    newest = max((os.path.getmtime(p) for p in shared_paths
                  if p and os.path.exists(p)), default=0.0)
    gsea_cache = {}
    processed = skipped = 0
    for set_name in names:
        out_dir = os.path.join(args.outdir, path_set(set_name))
        expected = [os.path.join(out_dir, "summary.tsv"),
                    os.path.join(out_dir, "nes_slope_matrix." + fmts[0])]
        expected += [os.path.join(out_dir, "nes_slope_matrix." + f) for f in fmts[1:]]
        if (not args.force_rerun and expected
                and all(os.path.isfile(p) and os.path.getmtime(p) >= newest
                        for p in expected)):
            skipped += 1
            continue
        args.set_name = set_name
        args_set_name = set_name
        os.makedirs(out_dir, exist_ok=True)
        df, contrasts, labels = collect(args, rows_cache=rows, stats=stats,
                                        gsea_cache=gsea_cache)
        df = df.sort_values(
            ["group", "cell_type", "contrast_tag"],
            key=lambda s: (s.map({g: i for i, g in enumerate(GROUP_ORDER)})
                           if s.name == "group" else s))
        df.to_csv(os.path.join(out_dir, "summary.tsv"), sep="\t", index=False)
        draw_slope(df, contrasts, labels,
                   os.path.join(out_dir, "nes_slope_matrix"), fmts, args.dpi)
        processed += 1
    print(f"[overview] batch {args.comparison}: processed={processed} cached={skipped} total={len(names)}")
    if args.done_file:
        done = os.path.abspath(args.done_file)
        os.makedirs(os.path.dirname(done), exist_ok=True)
        with open(done, "w") as fh:
            fh.write(__import__("time").strftime("%Y%m%d_%H%M%S") + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=False, default=None, dest="set_name")
    ap.add_argument("--batch", action="store_true", default=False)
    ap.add_argument("--done-file", default="")
    ap.add_argument("--force-rerun", action="store_true", default=False)
    ap.add_argument("--chains", required=True)
    ap.add_argument("--stat-manifest", required=True)
    ap.add_argument("--design", required=True)
    ap.add_argument("--comparison", required=True)
    ap.add_argument("--counter", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--format", action="append", default=None,
                    metavar="FMT",
                    help="figure format, repeatable (default: png pdf)")
    ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args()
    fmts = args.format or ["png", "pdf"]
    if args.batch:
        run_batch(args, fmts)
        return
    with open(args.chains) as fh:
        fh.readline()
        names = []
        for ln in fh:
            if not ln.strip():
                continue
            r = ln.rstrip("\n").split("\t")
            if (r[0] == args.counter and r[1] == args.mode
                    and r[2] == args.tissue and r[3] == args.comparison
                    and (r[5] == args.set_name
                         or path_set(r[5]) == args.set_name)
                    and r[5] not in names):
                names.append(r[5])
    if names:
        # .smk passes the path token as --set; chains.tsv keeps the official
        # name verbatim, and every lookup below keys on that name.
        args.set_name = names[0]
    global args_set_name
    args_set_name = args.set_name
    os.makedirs(args.outdir, exist_ok=True)
    df, contrasts, labels = collect(args)
    df = df.sort_values(
        ["group", "cell_type", "contrast_tag"],
        key=lambda s: (s.map({g: i for i, g in enumerate(GROUP_ORDER)})
                       if s.name == "group" else s))
    df.to_csv(os.path.join(args.outdir, "summary.tsv"), sep="\t", index=False)
    draw_slope(df, contrasts, labels,
               os.path.join(args.outdir, "nes_slope_matrix"), fmts, args.dpi)


if __name__ == "__main__":
    main()
