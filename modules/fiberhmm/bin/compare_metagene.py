#!/usr/bin/env python3
"""Two-group comparison of TSS metagene footprint size classes + figure.

Reads per-sample outputs of tss_metagene.py:
  {indir}/{sample}/metagene/{sample}.fiberhmm_metagene.tsv
  {indir}/{sample}/metagene/{sample}.fiberhmm_tss_proximal.tsv
Writes (outdir):
  metagene_compare.tsv       bin-level profiles of both groups (pooled chroms)
  proximal_class_tests.tsv   TSS +/- proximal-window tests per class
  tss_metagene.<fmt>         figures

Effect direction everywhere: group2 - group1 (experimental minus control).
"""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import norm, wilcoxon

CLASS_ORDER = ["tf_1_10", "tf_11_20", "tf_21_30", "tf_31_50", "tf_51_90",
               "tf_gt90", "nuc_85_250", "long_gt250"]


def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    q = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def read_lines(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh]
    return hdr, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--g1-label", required=True)
    ap.add_argument("--g1-sample", required=True)
    ap.add_argument("--g2-label", required=True)
    ap.add_argument("--g2-sample", required=True)
    ap.add_argument("--formats", nargs="+", default=["png", "pdf"])
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--min-exposure", type=float, default=100.0)
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)

    g1, g2 = a.g1_label, a.g2_label
    samples = {g1: a.g1_sample, g2: a.g2_sample}
    hits = {}
    exps = {}
    fold = {}
    for g, s in samples.items():
        path = a.indir / s / "metagene" / f"{s}.fiberhmm_metagene.tsv"
        hdr, rows = read_lines(path)
        ix = {k: i for i, k in enumerate(hdr)}
        hits[g] = defaultdict(lambda: defaultdict(float))
        exps[g] = defaultdict(lambda: defaultdict(float))
        fold[g] = defaultdict(dict)
        for r in rows:
            cls = r[ix["class"]]
            b = int(r[ix["bin_start_offset"]])
            hits[g][cls][b] += float(r[ix["n_hits"]])
            exps[g][cls][b] += float(r[ix["exposure_bp"]])
            fv = float(r[ix["fold_vs_genome"]])
            fold[g][cls][b] = fv
    classes = [c for c in CLASS_ORDER
               if c in hits[g1] or c in hits[g2]]
    with open(a.outdir / "metagene_compare.tsv", "w") as out:
        out.write(f"class\tbin_start_offset\thits_{g1}\texposure_{g1}\t"
                  f"density_{g1}\tfold_{g1}\thits_{g2}\texposure_{g2}\t"
                  f"density_{g2}\tfold_{g2}\tlog2_fold_ratio_{g2}_over_{g1}\n")
        for cls in CLASS_ORDER:
            if cls not in classes:
                continue
            bins = sorted(set(hits[g1].get(cls, {})) |
                          set(hits[g2].get(cls, {})))
            for b in bins:
                h1, e1 = hits[g1][cls][b], exps[g1][cls][b]
                h2, e2 = hits[g2][cls][b], exps[g2][cls][b]
                d1 = h1 / (e1 / 1000) if e1 else 0.0
                d2 = h2 / (e2 / 1000) if e2 else 0.0
                f1, f2 = fold[g1][cls].get(b, 0.0), fold[g2][cls].get(b, 0.0)
                l2 = np.log2(f2 / f1) if f1 > 0 and f2 > 0 else np.nan
                out.write("\t".join([
                    cls, str(b), str(int(h1)), str(int(e1)), f"{d1:.6g}",
                    f"{f1:.4g}", str(int(h2)), str(int(e2)), f"{d2:.6g}",
                    f"{f2:.4g}", f"{l2:.4f}" if np.isfinite(l2) else "NA"]) + "\n")

    # per-anchor proximal densities
    data = {}
    for g, s in samples.items():
        path = a.indir / s / "metagene" / f"{s}.fiberhmm_tss_proximal.tsv"
        hdr, rows = read_lines(path)
        ix = {k: i for i, k in enumerate(hdr)}
        data[g] = defaultdict(dict)
        for r in rows:
            key = (r[ix["chrom"]], r[ix["tss"]], r[ix["name"]],
                   r[ix["strand"]])
            data[g][r[ix["class"]]][key] = (
                float(r[ix["n_hits_win"]]), float(r[ix["exposure_win"]]))

    rows_out = []
    for cls in CLASS_ORDER:
        if cls not in data[g1] or cls not in data[g2]:
            continue
        keys = sorted(set(data[g1][cls]) & set(data[g2][cls]))
        v1, v2 = [], []
        h1t = h2t = e1t = e2t = 0.0
        for k in keys:
            ha, ea = data[g1][cls][k]
            hb, eb = data[g2][cls][k]
            if ea < a.min_exposure or eb < a.min_exposure:
                continue
            h1t += ha; e1t += ea; h2t += hb; e2t += eb
            v1.append(ha / (ea / 1000))
            v2.append(hb / (eb / 1000))
        v1, v2 = np.array(v1), np.array(v2)
        if len(v1) < 10:
            continue
        d = v2 - v1
        nz = d[d != 0]
        try:
            stat, p = wilcoxon(v2, v1) if len(nz) > 10 else (np.nan, 1.0)
        except ValueError:
            stat, p = np.nan, 1.0
        p1, p2 = h1t / e1t, h2t / e2t
        pb = (h1t + h2t) / (e1t + e2t)
        se = np.sqrt(pb * (1 - pb) * (1 / e1t + 1 / e2t))
        z = (p2 - p1) / se if se > 0 else 0.0
        pz = 2 * norm.sf(abs(z))
        rows_out.append(dict(cls=cls, n=len(v1), m1=float(np.median(v1)),
                             m2=float(np.median(v2)),
                             med_diff=float(np.median(d)),
                             mean_diff=float(np.mean(d)),
                             p1=p1 * 1000, p2=p2 * 1000, z=z, pz=pz,
                             pw=p, stat=stat))
    q_pool = bh_fdr([r["pz"] for r in rows_out]) if rows_out else []
    q_wil = bh_fdr([r["pw"] for r in rows_out]) if rows_out else []
    with open(a.outdir / "proximal_class_tests.tsv", "w") as out:
        out.write(f"class\tn_anchors\tmedian_density_{g1}\tmedian_density_{g2}\t"
                  f"median_diff_{g2}_minus_{g1}\tmean_diff\t"
                  f"pooled_density_{g1}\tpooled_density_{g2}\tz\tp_pooled\t"
                  f"q_pooled\tp_wilcoxon\tq_wilcoxon\twilcoxon_stat\n")
        for r, qp, qw in zip(rows_out, q_pool, q_wil):
            out.write("\t".join([
                r["cls"], str(r["n"]), f"{r['m1']:.4f}",
                f"{r['m2']:.4f}", f"{r['med_diff']:.4f}",
                f"{r['mean_diff']:.4f}", f"{r['p1']:.5f}",
                f"{r['p2']:.5f}", f"{r['z']:.3f}", f"{r['pz']:.4g}",
                f"{qp:.4g}", f"{r['pw']:.4g}", f"{qw:.4g}",
                f"{r['stat']:.1f}"]) + "\n")

    _plot(a, g1, g2, rows_out, q_pool)


def _plot(a, g1, g2, rows_out, q_pool):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    c1, c2 = "#2c3e50", "#c0392b"   # group1 (control) / group2 (experimental)
    prof = defaultdict(lambda: defaultdict(dict))
    hdr, rows = read_lines(a.outdir / "metagene_compare.tsv")
    ix = {k: i for i, k in enumerate(hdr)}
    for r in rows:
        cls = r[ix["class"]]
        b = int(r[ix["bin_start_offset"]])
        prof[cls][b] = (float(r[ix[f"fold_{g1}"]]),
                        float(r[ix[f"fold_{g2}"]]))
    classes = [c for c in CLASS_ORDER if c in prof]
    # dynamic layout: one curve panel per present class + one bar panel
    n_panels = len(classes) + 1
    ncols = 4
    nrows = max(1, int(np.ceil(n_panels / ncols)))
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4 * ncols, 3.2 * nrows + 0.8),
                             squeeze=False)
    flat = axes.ravel()
    curve_last_row = ((len(classes) - 1) // ncols) if classes else 0
    for i, cls in enumerate(classes):
        ax = flat[i]
        bs = sorted(prof[cls])
        x = np.array(bs)
        ax.plot(x, [prof[cls][b][0] for b in bs], color=c1, lw=1.1,
                ls="--", label=g1)
        ax.plot(x, [prof[cls][b][1] for b in bs], color=c2, lw=1.3,
                label=g2)
        ax.axvline(0, color="grey", lw=0.6, ls=":")
        ax.axhline(1, color="grey", lw=0.6, ls=":")
        ax.set_title(cls, fontsize=9)
        ax.tick_params(labelsize=7)
        if i == 0:
            ax.legend(frameon=False, fontsize=7)
            ax.set_ylabel("fold vs genome-wide density")
        if i // ncols == curve_last_row:
            ax.set_xlabel("distance from TSS (bp)")

    ax = flat[len(classes)]
    ax.set_title("TSS-proximal class occupancy", fontsize=9)
    order = [r["cls"] for r in rows_out]
    if order:
        rel = [(r["p2"] - r["p1"]) / r["p1"] * 100 if r["p1"] > 0 else 0.0
               for r in rows_out]
        cols = [c2 if v > 0 else c1 for v in rel]
        ax.barh(range(len(order)), rel, color=cols, alpha=0.8)
        for i, (v, qq) in enumerate(zip(rel, q_pool)):
            star = "***" if qq < 1e-10 else ("**" if qq < 1e-4 else
                                              ("*" if qq < 0.05 else "ns"))
            ax.text(v + (0.4 if v >= 0 else -0.4), i,
                    f"{v:+.1f}% {star}", va="center",
                    ha="left" if v >= 0 else "right", fontsize=6)
        ax.axvline(0, color="k", lw=0.7)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order, fontsize=7)
        ax.set_xlabel(f"pooled density change {g2} vs {g1} (%)\n"
                      "TSS +/- proximal window, per kb exposure")
        lim = max(30, np.nanmax(np.abs(rel)) * 1.4)
        ax.set_xlim(-lim, lim)
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "no testable classes\n(n_anchors < 10 or "
                "min_exposure not met)", ha="center", va="center",
                transform=ax.transAxes, fontsize=8)
    for j in range(n_panels, len(flat)):
        flat[j].axis("off")
    fig.suptitle(f"FiberHMM footprint size classes around TSS ({g2} vs {g1})",
                 fontsize=11)
    fig.tight_layout()
    for fmt in a.formats:
        fig.savefig(a.outdir / f"tss_metagene.{fmt}", dpi=a.dpi,
                    bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
