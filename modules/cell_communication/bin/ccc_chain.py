#!/usr/bin/env python
"""Comparison-level chain table, sender/receiver scores and figures.

Consumes the per-contrast lr_diff_*.tsv tables of one comparison, classifies
each ligand-receptor edge's trajectory across the comparison's contrasts
(same semantics as the set_locus chain overview: opposite signs = reversible
recovery/rescue, equal signs = sustained), and renders the two figures plus
the analysis README (方法口径).
"""

import argparse
import math
import os
import sys
import warnings


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--diff-dir", required=True,
                   help="comparison dir holding lr_diff_<token>.tsv files")
    p.add_argument("--contrasts-tsv", required=True)
    p.add_argument("--comparison", required=True)
    p.add_argument("--counter", required=True)
    p.add_argument("--tissue", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--resource-annotation", default="",
                   help="LR resource TSV carrying evidence/PMID columns")
    p.add_argument("--resource-name", default="custom LR resource")
    p.add_argument("--resource-url", default="")
    p.add_argument("--p-cut", type=float, default=0.05)
    p.add_argument("--eps", type=float, default=0.1)
    p.add_argument("--top-edges", type=int, default=14)
    p.add_argument("--focus-cell-types", default="",
                   help="comma-separated cell types limiting figure-2 rows")
    p.add_argument("--formats", default="png")
    p.add_argument("--dpi", type=int, default=300)
    return p.parse_args()


def trajectory(signs):
    """Classify delta_magnitude signs across consecutive contrasts."""
    vals = [s for s in signs if s != 0]
    if len(vals) < 2:
        return "single_contrast"
    if all(s == vals[0] for s in vals):
        return "sustained_up" if vals[0] > 0 else "sustained_down"
    first, second = vals[0], vals[-1]
    if first < 0 < second:
        return "recovery (down->up)"
    if first > 0 > second:
        return "rescue (up->down)"
    return "mixed"


def load_resource_annotations(path):
    """Pair-keyed annotation columns from the LR resource TSV (best-effort).

    Keeps evidence/provenance columns (interaction_id, evidence, protein
    locations, human aliases, PMIDs) so every delivered edge can be traced
    to its primary literature; returns None when the file lacks the pair
    columns.
    """
    import pandas as pd
    df = pd.read_csv(path, sep=None, engine="python")
    rename = {}
    for col in df.columns:
        low = col.strip().lower()
        if low in ("ligand", "ligand_symbol", "ligand_gene"):
            rename[col] = "ligand"
        elif low in ("receptor", "receptor_symbol", "receptor_gene"):
            rename[col] = "receptor"
    df = df.rename(columns=rename)
    if "ligand" not in df.columns or "receptor" not in df.columns:
        return None
    keep = [c for c in ("interaction_id", "evidence", "human_ligand",
                        "human_receptor", "ligand_location",
                        "receptor_location", "pmids") if c in df.columns]
    if not keep:
        return None
    out = df[["ligand", "receptor"] + keep].copy()
    for c in keep:
        out[c] = out[c].fillna("").astype(str)
    return out.groupby(["ligand", "receptor"], as_index=False).agg(
        {c: (lambda s: ";".join(sorted({x for x in s if x}))) for c in keep})


def assert_no_text_overlaps(fig, named_artists):
    """Ink-based layout gate: no two named elements may share rendered pixels.

    图面验收以几何/像素检测为准(可视化检查不可靠):逐个元素单独渲染取
    墨迹掩码,掩码相交即真重叠(旋转标签的外接矩形相交但墨迹不撞不算),
    任何真重叠或墨迹触边直接使规则失败。
    """
    import numpy as np
    fig.set_dpi(100)
    fig.canvas.draw()
    all_arts = [a for a in fig.findobj()
                if a is not fig and a is not getattr(fig, "patch", None)]
    masks = {}
    keep_sets = {}
    for name, art in named_artists:
        keep = {id(art)}
        if hasattr(art, "findobj"):
            keep |= {id(k) for k in art.findobj()}
        keep_sets[name] = keep
    leaves = [a for a in all_arts if not a.get_children()]
    for name, art in named_artists:
        states = [(a, a.get_alpha()) for a in leaves]
        for a, _ in states:
            a.set_alpha(None if id(a) in keep_sets[name] else 0.0)
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        masks[name] = buf.min(axis=2) < 243
        for a, v in states:
            a.set_alpha(v)
    bad = []
    names = sorted(masks)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            if (keep_sets[names[i]] & keep_sets[names[j]]):
                continue  # ancestor/descendant pair
            if (masks[names[i]] & masks[names[j]]).any():
                bad.append(f"{names[i]} ink-overlaps {names[j]}")
    for name in names:
        ys, xs = np.nonzero(masks[name])
        if len(xs) == 0:
            continue
        box = (int(xs.min()), int(ys.min()), int(xs.max()), int(ys.max()))
        shape = masks[name].shape
        if (box[0] <= 1 or box[1] <= 1
                or box[2] >= shape[1] - 2 or box[3] >= shape[0] - 2):
            bad.append(f"{name} ink touches canvas edge "
                       f"(ink={box}, canvas={shape[1]}x{shape[0]})")
    if bad:
        raise RuntimeError(
            "figure layout overlap check failed: " + "; ".join(bad))


def main():
    args = parse_args()
    warnings.filterwarnings("ignore")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    keys = ["source", "target", "ligand_complex", "receptor_complex"]
    formats = [f.strip() for f in args.formats.split(",") if f.strip()]
    os.makedirs(args.outdir, exist_ok=True)

    contrasts = pd.read_csv(args.contrasts_tsv, sep="\t", dtype=str)
    rows = contrasts[(contrasts["counter"] == args.counter)
                     & (contrasts["tissue"] == args.tissue)
                     & (contrasts["comparison"] == args.comparison)]
    if rows.empty:
        raise ValueError(
            f"contrasts.tsv has no row for counter={args.counter} "
            f"tissue={args.tissue} comparison={args.comparison}")
    tokens = list(rows["contrast_token"])
    labels = {r["contrast_token"]: r["label"] for _, r in rows.iterrows()}

    diff_frames = {}
    for token in tokens:
        path = os.path.join(args.diff_dir, f"lr_diff_{token}.tsv")
        if not os.path.isfile(path):
            raise ValueError(
                f"missing per-contrast diff table {path} — run the "
                "cell_communication_diff rule first")
        diff_frames[token] = pd.read_csv(path, sep="\t")

    # ---- chain table ----
    pieces = []
    for token, both in diff_frames.items():
        cols = keys + ["delta_magnitude", "delta_specificity", "significant"]
        piece = both[cols].rename(columns={
            "delta_magnitude": f"delta_magnitude::{token}",
            "delta_specificity": f"delta_specificity::{token}",
            "significant": f"significant::{token}",
        })
        pieces.append(piece)
    chain = pieces[0]
    for piece in pieces[1:]:
        chain = chain.merge(piece, on=keys, how="outer")
    sign_cols = [f"delta_magnitude::{t}" for t in tokens]
    sig_cols = [f"significant::{t}" for t in tokens]
    chain[sign_cols] = chain[sign_cols].fillna(0.0)
    for c in sig_cols:
        chain[c] = chain[c].fillna(False).astype(bool)
    chain["trajectory"] = chain.apply(
        lambda r: trajectory([1 if r[c] > 0 else (-1 if r[c] < 0 else 0)
                              for c in sign_cols]), axis=1)
    chain["n_significant"] = chain[sig_cols].sum(axis=1)
    chain["sum_abs_delta"] = chain[sign_cols].abs().sum(axis=1)
    if args.resource_annotation:
        annot = load_resource_annotations(args.resource_annotation)
        if annot is not None:
            chain = chain.merge(
                annot,
                left_on=["ligand_complex", "receptor_complex"],
                right_on=["ligand", "receptor"], how="left").drop(
                columns=["ligand", "receptor"])
    chain = chain.sort_values(
        ["n_significant", "sum_abs_delta"],
        ascending=False).reset_index(drop=True)
    chain.to_csv(os.path.join(args.outdir, "lr_chain.tsv"), sep="\t",
                 index=False)

    # ---- sender / receiver scores per contrast ----
    score_rows = []
    for token, both in diff_frames.items():
        sig = both[both["significant"]]
        for cell_type in sorted(set(both["source"]) | set(both["target"])):
            out_edges = sig[sig["source"] == cell_type]
            in_edges = sig[sig["target"] == cell_type]
            for role, frame in (("sender", out_edges), ("receiver", in_edges)):
                score_rows.append({
                    "contrast": token,
                    "contrast_label": labels[token],
                    "cell_type": cell_type,
                    "role": role,
                    "n_significant_edges": len(frame),
                    "sum_delta_magnitude": float(frame["delta_magnitude"].sum()),
                    "mean_abs_delta_specificity":
                        float(frame["delta_specificity"].abs().mean())
                        if len(frame) else 0.0,
                })
    pd.DataFrame(score_rows).to_csv(
        os.path.join(args.outdir, "sender_receiver_score.tsv"),
        sep="\t", index=False)

    # ---- figure 1: sender x receiver bubble matrix ----
    # size = number of significant edges; color = mean delta_magnitude per
    # edge (one visual channel per variable, no in-cell numbers).
    dir_note = {r["contrast_token"]: {"ctrl": r["control_group"],
                                      "exp": r["experimental_group"]}
                for _, r in rows.iterrows()}
    panels = []
    for token in tokens:
        sig = diff_frames[token]
        sig = sig[sig["significant"]]
        if sig.empty:
            panels.append(None)
            continue
        agg = (sig.groupby(["source", "target"], as_index=False)
               .agg(n=("delta_magnitude", "size"),
                    net=("delta_magnitude", "sum")))
        agg["mean_delta"] = agg["net"] / agg["n"]
        panels.append(agg)
    all_types = sorted(set().union(
        *[set(df["source"]) | set(df["target"])
          for df in diff_frames.values()]))
    bound = 0.5
    for agg in panels:
        if agg is not None and len(agg):
            bound = max(bound, float(agg["mean_delta"].abs().max()))
    n_panels = max(1, len(tokens))
    fig, axes = plt.subplots(1, n_panels, figsize=(7.5 * n_panels, 6.5),
                             squeeze=False)
    pos = {ct: i for i, ct in enumerate(all_types)}
    size_scale = 0.6
    im = None
    for idx, (ax, token) in enumerate(zip(axes[0], tokens)):
        agg = panels[idx]
        if agg is None:
            ax.set_axis_off()
            continue
        im = ax.scatter(agg["target"].map(pos), agg["source"].map(pos),
                        s=agg["n"] * size_scale,
                        c=agg["mean_delta"], cmap="RdBu_r",
                        vmin=-bound, vmax=bound,
                        linewidths=0.5, edgecolors="black", alpha=0.9)
        ax.set_xticks(range(len(all_types)))
        ax.set_xticklabels(all_types, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(all_types)))
        ax.set_yticklabels(all_types, fontsize=8)
        ax.set_xlim(-0.5, len(all_types) - 0.5)
        ax.set_ylim(len(all_types) - 0.5, -0.5)
        ax.set_xlabel(
            "receiver\npositive = stronger in "
            f"{dir_note[token]['exp']}\n"
            f"negative = stronger in {dir_note[token]['ctrl']}",
            fontsize=8)
        ax.set_ylabel("sender", fontsize=9)
        for n_ref in (50, 150, 250):
            ax.scatter([], [], s=n_ref * size_scale, c="#8c8c8c",
                       edgecolors="black", linewidths=0.5,
                       label=f"{n_ref} edges")
    handles, lbl = axes[0][0].get_legend_handles_labels()
    legend = fig.legend(handles, lbl, title="significant edges per pair",
                        loc="lower center", ncol=3, fontsize=8,
                        title_fontsize=8, frameon=False,
                        bbox_to_anchor=(0.5, 0.005))
    cbar = None
    if im is not None:
        cax = fig.add_axes([0.885, 0.44, 0.02, 0.42])
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label("mean delta_magnitude per edge (log2)", fontsize=8)
    fig.subplots_adjust(left=0.19, right=0.855, top=0.95, bottom=0.42,
                        wspace=0.75)
    check_items = []
    for i in range(n_panels):
        if panels[i] is None:
            continue
        ax = axes[0][i]
        check_items.append((f"panel{i}-axes", ax))
        for tl in ax.get_xticklabels():
            check_items.append((f"panel{i}-xtick:{tl.get_text()}", tl))
        for tl in ax.get_yticklabels():
            check_items.append((f"panel{i}-ytick:{tl.get_text()}", tl))
        check_items.append((f"panel{i}-xlabel", ax.xaxis.label))
        check_items.append((f"panel{i}-ylabel", ax.yaxis.label))
    if cbar is not None:
        check_items.append(("colorbar-axes", cbar.ax))
    check_items.append(("legend", legend))
    if fig._suptitle is not None:
        check_items.append(("suptitle", fig._suptitle))
    assert_no_text_overlaps(fig, check_items)
    for fmt in formats:
        fig.savefig(os.path.join(
            args.outdir, f"sender_receiver_diff_dot.{fmt}"), dpi=args.dpi)
    plt.close(fig)

    # ---- figure 2: dumbbell chart, one row per edge ----
    focus = {s.strip() for s in args.focus_cell_types.split(",") if s.strip()}
    sub = chain
    if focus:
        sub = sub[sub["source"].isin(focus) & sub["target"].isin(focus)]
    top = sub[sub["n_significant"] > 0].head(args.top_edges).iloc[::-1]
    if top.empty:
        raise RuntimeError(
            "figure 2 has no edges left after --focus-cell-types filtering")
    colors = {"recovery (down->up)": "#2c7bb6",
              "rescue (up->down)": "#d7191c",
              "sustained_up": "#fdae61",
              "sustained_down": "#abdda4",
              "mixed": "#636363",
              "single_contrast": "#bdbdbd"}
    markers = ["o", "^"]
    fig, ax = plt.subplots(
        figsize=(11, max(4.5, 0.5 * len(top) + 1.6)))
    for yi, (_, r) in enumerate(top.iterrows()):
        ys = [r[f"delta_magnitude::{t}"] for t in tokens]
        sigs = [bool(r[f"significant::{t}"]) for t in tokens]
        col = colors.get(r["trajectory"], "#636363")
        ax.plot(ys, [yi] * len(ys), "-", color=col, lw=1.2, alpha=0.85)
        for xi, (y, s) in enumerate(zip(ys, sigs)):
            ax.plot([y], [yi], marker=markers[xi % len(markers)],
                    color=col, mfc=col if s else "white", ms=6)
    row_labels = [
        f"{r['ligand_complex']}→{r['receptor_complex']} · "
        f"{r['source']}→{r['target']}" for _, r in top.iterrows()]
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(row_labels, fontsize=7.5)
    ax.axvline(0, color="#C4C4C4", lw=1)
    ax.set_xlabel("delta_magnitude (log2)\npositive = stronger in the "
                  "experimental group of that contrast", fontsize=8)
    ax.set_ylabel("ligand→receptor · sender→receiver", fontsize=9)
    from matplotlib.lines import Line2D
    contrast_handles = [
        Line2D([], [], marker=markers[i % len(markers)], color="#8c8c8c",
               ls="none", ms=6, label=labels[t].replace(" vs ", " vs\n"))
        for i, t in enumerate(tokens)]
    traj_used = [t for t in colors if t in set(top["trajectory"])]
    traj_handles = [
        Line2D([], [], marker="o", color=colors[t], ls="-", ms=6, label=t)
        for t in traj_used]
    leg1 = ax.legend(handles=contrast_handles, title="contrast",
                     fontsize=7.5, title_fontsize=7.5, loc="lower left",
                     frameon=False, bbox_to_anchor=(1.01, 0.55))
    ax.add_artist(leg1)
    leg2 = ax.legend(handles=traj_handles, title="trajectory",
                     fontsize=7.5, title_fontsize=7.5, loc="lower left",
                     frameon=False, bbox_to_anchor=(1.01, 0.0))
    fig.subplots_adjust(left=0.34, right=0.70, top=0.95, bottom=0.22)
    check2 = []
    for tl in ax.get_yticklabels():
        check2.append((f"rowlabel:{tl.get_text()}", tl))
    check2.append(("xlabel", ax.xaxis.label))
    check2.append(("ylabel", ax.yaxis.label))
    check2.append(("legend-contrast", leg1))
    check2.append(("legend-trajectory", leg2))
    assert_no_text_overlaps(fig, check2)
    for fmt in formats:
        fig.savefig(os.path.join(args.outdir, f"lr_top_edges_dumbbell.{fmt}"),
                    dpi=args.dpi)
    plt.close(fig)

    # ---- analysis README (方法口径) ----
    n_sig = {t: int(diff_frames[t]["significant"].sum()) for t in tokens}
    with open(os.path.join(args.outdir, "README.md"), "w") as fh:
        fh.write(
            "# 细胞通讯差异分析 — 方法口径\n\n"
            f"对象:`{args.resource_name}` 配体-受体资源"
            f"({args.resource_url or 'no url'}),\n"
            f"counter=`{args.counter}`、tissue=`{args.tissue}`、"
            f"comparison=`{args.comparison}`。\n\n"
            "对比(对照组 vs 实验组,原名;图 1 面板自左向右按此顺序):"
            + "; ".join(f"面板 {i + 1} = `{labels[t]}`"
                        for i, t in enumerate(tokens)) + "。\n\n"
            "## 统计量定义(均出自 LIANA 1.8.1 rank_aggregate 输出列)\n\n"
            "- **lr_means**:配体与受体在 sender/receiver 群体表达的均值度量"
            "(LIANA magnitude),组内多样本时取均值;\n"
            "- **lrscore**:LIANA 共识特异性评分(0~1,越大越特异);\n"
            "- **specificity_rank / magnitude_rank**:LIANA 共识排序"
            "(0~1,越小越强),仅用于样本内排序,不跨样本比较;\n"
            "- **cellphone_pvals**:CellPhoneDB 式置换检验 p 值"
            "(表达特异性),用于显著性过滤,不作组间统计;\n"
            "- **delta_magnitude**:log2((lr_means_实验组+ε)/(lr_means_对照组+ε)),"
            f"ε={args.eps};\n"
            "- **delta_specificity**:lrscore_实验组 − lrscore_对照组;\n"
            "- **trajectory**:同一 LR 边沿对比序列的 delta_magnitude 方向分型"
            "(recovery/rescue/sustained_up/sustained_down/mixed),语义与 "
            "set_locus 链总览一致。\n\n"
            "## 操作化选择\n\n"
            "- 表达宇宙 = h5ad 的 `.raw`(全基因),与 pseudobulk DEG 基因宇宙一致;\n"
            "- lr_diff / lr_chain 表附资源注释列(interaction_id、evidence、"
            "human_ligand/human_receptor 别名、ligand/receptor_location、pmids):"
            "每条边的原始证据文献可经 pmids 溯源(资源证据均为 Evidence=Inferred,"
            "人源同源投影);\n"
            f"- 显著性阈值 p <= {args.p_cut}(组内样本最小 p);不显著的边不进图;\n"
            "- 图 1(sender_receiver_diff_dot):每对 sender→receiver 一个气泡,"
            "点大小 = 显著边条数(图例参照圆),点颜色 = 显著边 delta_magnitude "
            "的均值(发散色,红 = 实验组增强、蓝 = 对照组增强);面板顺序即"
            "对比顺序,方向语义见各面板 x 轴注释;图例一律无边框;精确计数"
            "与求和见 sender_receiver_score.tsv 与 lr_diff 表;\n"
            f"- 图 2(lr_top_edges_dumbbell):每行一条边(行标 = 配受体对 · "
            "sender→receiver),x = delta_magnitude;一行两点 = 两个对比"
            "(标记形状区分,见 contrast 图例),连线颜色 = trajectory 分型,"
            "空心点 = 该步不显著;行集 = 显著边数>0 的前 "
            f"{args.top_edges} 条"
            + (",且两端都在 focus_cell_types 内" if focus else "")
            + ";\n"
            "- 每组 1 个样本(无生物学重复):跨组差异只出效应量 + 样本内置换"
            "显著性,不出组间 p 值。\n\n"
            "## 口径边界\n\n"
            "- 本分析推断的是**潜在通讯**(配体-受体共表达 + 特异性),"
            "不证明蛋白分泌、结合或因果;无空间数据,不涉及邻近关系;\n"
            "- 恒河猴无实验验证的配受体库,资源为人源实验证据的直系同源投影"
            "(映射率见模块 qc 统计);\n"
            + ", ".join(f"`{t}`: 显著边 {n_sig[t]} 条" for t in tokens)
            + "。\n\n"
            "产出:流程规则 `cell_communication_chain`(bin/ccc_chain.py),"
            "回执 .sh 见本目录。\n")

    print(f"comparison {args.comparison}: "
          + ", ".join(f"{t} sig={n_sig[t]}" for t in tokens), file=sys.stderr)


if __name__ == "__main__":
    main()
