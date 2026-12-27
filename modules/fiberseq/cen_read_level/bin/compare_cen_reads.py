#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""无比对 alphaSat 单分子比较:两组(如 youth vs aged,读 alphasat_read_scan 输出)。

统计量定义(先定义后引用):
- alphaSat 分子:alphasat_density ≥ --density-min(默认 0.05)的 read(背景期望
  ~1.5e-5,分离充分;面板 = canonical 17-mer 集,见 panel_alphasat_k*.npz)。
- 可及性:m6a_per_kb = 修饰码 a(Hia5 沉积的 6mA,= 开放染色质标记)计数/read 长度×1000。
- 甲基化:mcpg_frac = 修饰码 m(5mC)计数 / read 内 CG 二核苷酸数。
- 组间比较:Mann-Whitney U(分子层)——分子不是生物学重复,只作描述性,
  n=1/组不构成样本层显著性。
- 流失量化:比对 BAM 中与 alphaSat 阵列相交的 read 数(collect_known_aligned)
  对照无比对筛查出的分子数。
- 多样本/组时分子跨样本合并(池化)后比较。

输出:<outdir>/cen_read_level_stats.tsv + fig1_attrition_abundance / 
fig2_accessibility / fig3_mcpg(各 --format 一份)。
"""
import argparse
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2_contingency, mannwhitneyu

_FAMILY_BIN = os.path.abspath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
sys.path.append(_FAMILY_BIN)
from _fiberlib import setup_logger  # noqa: E402

COLORS = ("#4878cf", "#d65f5f")


def parse_groups(text):
    val = json.loads(text)
    if not isinstance(val, dict):
        raise ValueError(f"--groups expects a JSON object, got {type(val).__name__}")
    if len(val) != 2 or not all(val.values()):
        raise ValueError(f"exactly 2 groups required (got {len(val)})")
    return val


def load(sample, outdir, thresh):
    rows = []
    with open(os.path.join(outdir, f"{sample}_alphasat_reads.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if float(r["alphasat_density"]) >= thresh:
                rows.append({
                    "length": int(r["length"]),
                    "density": float(r["alphasat_density"]),
                    "m6a_per_kb": float(r["m6a_per_kb"]),
                    "mcpg_frac": float(r["mcpg_frac"]),
                    "known": r["known_aligned"] == "1",
                })
    with open(os.path.join(outdir, f"{sample}_scan_summary.json")) as fh:
        s = json.load(fh)
    return rows, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--groups", required=True,
                    help='JSON {"labelA": ["s1"], "labelB": ["s2"]} '
                         "(顺序:基线组在前)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--format", action="append", dest="formats", default=None)
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--density-min", type=float, default=0.05)
    ap.add_argument("-l", "--log", default=None)
    args = ap.parse_args()

    logger = setup_logger("cen_read_level_compare", log_file=args.log)
    logger.info("Command: " + " ".join(sys.argv))
    groups = parse_groups(args.groups)
    labels = list(groups)
    label_a, label_b = labels
    formats = args.formats or ["png"]
    fmts = [str(f).lower().lstrip(".") for f in formats]
    valid = {"png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg",
             "pgf", "raw", "rgba"}
    bad = [f for f in fmts if f not in valid]
    if bad:
        raise ValueError(f"unsupported format(s): {bad}; allowed: {sorted(valid)}")
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    data, summ = {}, {}
    for label in labels:
        data[label], summ[label] = [], {}
        for s in groups[label]:
            rows, sm = load(s, outdir, args.density_min)
            data[label] += rows
            summ[label]["floor"] = sm["floor"]
            for key in ("total_reads", "known_aligned_reads",
                        "known_seen", "known_captured_at_floor"):
                summ[label][key] = summ[label].get(key, 0) + sm[key]

    # ---------------- 流失与丰度
    n_screened = {lb: len(data[lb]) for lb in labels}
    frac = {lb: n_screened[lb] / summ[lb]["total_reads"] for lb in labels}
    known_n = {lb: summ[lb]["known_aligned_reads"] for lb in labels}
    for lb in labels:
        logger.info(f"[{lb}] 总 reads {summ[lb]['total_reads']:,} | "
                    f"无比对筛查 alphaSat 分子 {n_screened[lb]:,} ({frac[lb]:.2%}) | "
                    f"比对到阵列的 reads {known_n[lb]:,} | "
                    f"已知比对 reads 被筛查捕获(floor {summ[lb]['floor']}): "
                    f"{summ[lb]['known_captured_at_floor']}/{summ[lb]['known_seen']}")

    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    x = np.arange(2)
    w = 0.32
    ax.bar(x - w / 2, [n_screened[label_a], n_screened[label_b]], w,
           color=COLORS[0], label="alignment-free screened")
    ax.bar(x + w / 2, [known_n[label_a], known_n[label_b]], w,
           color=COLORS[1], label="aligned, overlapping arrays")
    for xi, lb in zip(x, labels):
        ax.text(xi - w / 2, n_screened[lb], f"{n_screened[lb]:,}", ha="center",
                va="bottom", fontsize=8)
        ax.text(xi + w / 2, known_n[lb], f"{known_n[lb]:,}", ha="center",
                va="bottom", fontsize=8)
    # 检验:alphaSat 分子占比(分子数/总 reads)两组 2×2 卡方
    tab = [[n_screened[label_a], summ[label_a]["total_reads"] - n_screened[label_a]],
           [n_screened[label_b], summ[label_b]["total_reads"] - n_screened[label_b]]]
    chi2, p1, _, _ = chi2_contingency(tab, correction=False)
    st1 = ("***" if p1 < 0.001 else "**" if p1 < 0.01 else "*" if p1 < 0.05
           else "ns")
    logger.info(f"molecule fraction chi-square (read-level): chi2={chi2:.1f}, "
                f"p={p1:.4g} {st1}")
    msd = max(list(n_screened.values()) + list(known_n.values()))
    ax.set_ylim(0, msd * 1.42)   # 顶空:数值标签 + 括号 + 图例外置
    yl = ax.get_ylim()[1]
    ax.plot([0 - w / 2, 0 - w / 2, 1 - w / 2, 1 - w / 2],
            [yl * 0.84, yl * 0.89, yl * 0.89, yl * 0.84], color="#333333", lw=1.1)
    ax.text(0.5 - w / 2, yl * 0.90, st1, ha="center", va="bottom", fontsize=10)
    ptxt1 = "p<1e-16" if p1 < 1e-16 else f"p={p1:.3g}"
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("alphaSat molecules (reads)")
    ax.legend(frameon=False, fontsize=8, loc="lower center",
              bbox_to_anchor=(0.5, 1.02), ncol=2)   # 图例置于图框上方
    ax.set_title(f"chi-square, molecule fraction (read-level, descriptive), "
                 f"{ptxt1} {st1}", fontsize=9, pad=30)   # 标题抬高避让图例
    fig.tight_layout()
    for fmt in fmts:
        fig.savefig(os.path.join(outdir, f"fig1_attrition_abundance.{fmt}"),
                    dpi=args.dpi)
    plt.close(fig)

    # ---------------- 可及性 / mCpG(分子层描述)
    out_rows = []
    for metric, fname, ylab in [
            ("m6a_per_kb", "fig2_accessibility", "m6A per kb (accessibility)"),
            ("mcpg_frac", "fig3_mcpg", "mCpG fraction")]:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0),
                                       gridspec_kw={"width_ratios": [1.5, 1]})
        vals = {}
        for lb, color in zip(labels, COLORS):
            v = np.array([r[metric] for r in data[lb]])
            vals[lb] = v
            xs = np.sort(v)
            ys = np.arange(1, len(xs) + 1) / len(xs)
            ax1.plot(xs, ys, color=color, lw=1.6, label=lb)
        ax1.set_xlabel(ylab)
        ax1.set_ylabel("cumulative fraction")
        ax1.legend(frameon=False, fontsize=8)
        u, p = mannwhitneyu(vals[label_a], vals[label_b])
        st = ("***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns")
        for j, (lb, color) in enumerate(zip(labels, COLORS)):
            v = vals[lb]
            m, sd = v.mean(), v.std()
            ax2.bar(j, m, yerr=sd, color=color, width=0.55, edgecolor="none",
                    error_kw=dict(lw=1.2, capsize=5))
            ax2.text(j, m + sd * 1.05, f"{m:.2f}", ha="center", va="bottom",
                     fontsize=8)
        msd_max = max(v.mean() + v.std() for v in vals.values())
        ax2.set_ylim(0, msd_max * 1.42)   # 给误差棒+标签+括号留足顶空
        yl = ax2.get_ylim()[1]
        ax2.plot([0, 0, 1, 1], [yl * 0.82, yl * 0.87, yl * 0.87, yl * 0.82],
                 color="#333333", lw=1.1)
        ax2.text(0.5, yl * 0.88, st, ha="center", va="bottom", fontsize=10)
        ax2.set_xticks([0, 1])
        ax2.set_xticklabels(labels)
        ax2.set_ylabel(ylab)
        ptxt = "p<1e-16" if p < 1e-16 else f"p={p:.3g}"
        ax2.set_title(f"Mann-Whitney U (molecule-level), {ptxt} {st}",
                      fontsize=9)
        fig.tight_layout()
        for fmt in fmts:
            fig.savefig(os.path.join(outdir, f"{fname}.{fmt}"), dpi=args.dpi)
        plt.close(fig)
        q = {lb: {p2: float(np.percentile(vals[lb], p2)) for p2 in (25, 50, 75)}
             for lb in vals}
        out_rows.append({"metric": metric,
                         f"{label_a}_n": len(vals[label_a]),
                         f"{label_b}_n": len(vals[label_b]),
                         f"{label_a}_median": q[label_a][50], f"{label_b}_median": q[label_b][50],
                         f"{label_a}_q25": q[label_a][25], f"{label_b}_q25": q[label_b][25],
                         f"{label_a}_q75": q[label_a][75], f"{label_b}_q75": q[label_b][75],
                         "mw_p": f"{p:.4g}"})
        logger.info(f"{metric}: {label_a} median {q[label_a][50]:.3f} vs "
                    f"{label_b} median {q[label_b][50]:.3f}, MW p={p:.4g} "
                    f"(molecule-level)")

    with open(os.path.join(outdir, "cen_read_level_stats.tsv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    logger.info("figures -> " + outdir)


if __name__ == "__main__":
    main()
