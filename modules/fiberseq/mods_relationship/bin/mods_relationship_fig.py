#!/usr/bin/env python
"""Compute relationship statistics and conclusion figures from the
mods_relationship summary tables.

Reads ``summary/global_stats.tsv``, ``summary/window_rates.tsv`` and
``summary/context_stats_long.tsv`` (products of mods_relationship_run.py)
and writes ``summary/stats_summary.tsv`` plus the conclusion figures
fig1-fig6 under ``conclusion_figures/``. Every rendered figure passes the
ink-level ``assert_no_text_overlaps`` gate before it is written: the rule
fails instead of shipping an overlapping/clipped figure.

Comparison direction: group2 (experimental) minus group1 (control), where
the group order is the insertion order of --groups. Significance stars come
from a paired Wilcoxon signed-rank test over chromosomes (region-level
consistency only; one sample per group carries no sample-level inference).

Usage:
  python mods_relationship_fig.py \
      -g '{"youth":["s2"],"aged":["s1"]}' \
      -d /data/.../fiberseq_analysis/mods_relationship \
      -F png -D 200 --win 10000 --min-obs 50 --min-fibers 20 --min-cond-fibers 10 -l fig.log
"""
import argparse
import collections
import csv
import io
import json
import os
import sys

import numpy as np
from scipy import stats as sps

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
from _modrel_util import setup_logger

C_G1 = "#2E86C1"
C_G2 = "#C0392B"
WIN_COLS = ["n_obs", "n_m", "n_h", "sum_pm", "sum_ph",
            "n_fibers", "n_mfib", "n_hfib", "n_bothfib", "sum_m", "sum_h"]


# ---------------- ink-level figure gate ----------------
def _text_artists(fig):
    """Collect every text artist (titles, labels, ticks, legends, texts)."""
    out = []
    for t in fig.texts:
        out.append(t)
    for ax in fig.axes:
        out.append(ax.title)
        out.append(ax.xaxis.label)
        out.append(ax.yaxis.label)
        out.extend(ax.get_xticklabels())
        out.extend(ax.get_yticklabels())
        out.extend(ax.texts)
        leg = ax.get_legend()
        if leg is not None:
            out.extend(leg.get_texts())
    return [t for t in out if t.get_text() != ""]


def _target_mask(fig, target, dpi):
    """Ink mask of one text artist via an on/off render differential.

    The figure layout is left fully intact (all artists stay visible) and
    only the target itself is toggled between the two renders, so the
    differential isolates the target's own glyph ink. This matters because
    matplotlib re-positions axis labels against the tick-label extents on
    every draw: hiding the ticks in an isolated render moves the label into
    the ticks' space and fabricates overlaps that the real figure does not
    have. Antialiasing tails cancel identically; a shared pixel in two
    masks is a real glyph-on-glyph contact.
    """
    state = target.get_visible()
    target.set_visible(True)
    buf_on = io.BytesIO()
    fig.savefig(buf_on, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    buf_on.seek(0)
    target.set_visible(False)
    buf_off = io.BytesIO()
    fig.savefig(buf_off, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    buf_off.seek(0)
    target.set_visible(state)
    import matplotlib.image as mpimg
    on = mpimg.imread(buf_on)
    off = mpimg.imread(buf_off)
    diff = np.abs(on.astype(np.float32) - off.astype(np.float32))
    if diff.ndim == 3:
        return diff.sum(axis=2) > 0.05
    return diff > 0.05


def assert_no_text_overlaps(fig, dpi=100):
    """Fail when two text elements' ink masks intersect or ink touches the
    canvas edge. Ink masks (not AABBs) are compared, so rotated labels do
    not produce false positives.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to gate (checked before savefig; the gate renders the
        pre-save canvas, so layouts must leave margins explicitly).
    dpi : int
        Gate rendering resolution.

    Raises
    ------
    RuntimeError
        On text-text ink overlap or canvas-edge ink contact.
    """
    texts = _text_artists(fig)
    masks = []
    for t in texts:
        masks.append(_target_mask(fig, t, dpi))
    for i in range(len(texts)):
        m = masks[i]
        if m[0, :].any() or m[-1, :].any() or m[:, 0].any() or m[:, -1].any():
            raise RuntimeError(
                f"figure gate: text ink touches the canvas edge: {texts[i].get_text()!r}")
        for j in range(i + 1, len(texts)):
            if (m & masks[j]).any():
                raise RuntimeError(
                    f"figure gate: text ink overlap between "
                    f"{texts[i].get_text()!r} and {texts[j].get_text()!r}")


# ---------------- stats helpers ----------------
def fmt_p(p):
    """Format a p-value compactly (machine underflow shown as bound)."""
    if not np.isfinite(p):
        return "p=NA"
    return "p<2.2e-300" if p < 1e-300 else f"p={p:.2g}"


def star(p):
    """Significance stars for a p-value (ns is drawn as 'ns')."""
    return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))


def win_label(win):
    """Human-readable window size label for axis/title text."""
    if win >= 1000:
        kb = win / 1000
        return f"{int(kb)} kb" if kb == int(kb) else f"{kb:g} kb"
    return f"{win} bp"


def paired_test(a, b, label, out):
    """Chromosome-level consistency test (paired Wilcoxon signed-rank).

    Parameters
    ----------
    a, b : array-like
        Per-chromosome values for group1 (control) and group2 (experimental).
    label : str
        Row identifier for the stats table.
    out : list
        Row sink.

    Returns
    -------
    (float, float)
        p-value and median paired difference (group2 - group1).
    """
    a = np.asarray(a, float); b = np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    if len(a) < 5:
        p, stat = np.nan, np.nan
    else:
        try:
            res = sps.wilcoxon(a, b)
            p, stat = float(res.pvalue), float(res.statistic)
        except ValueError:
            p, stat = np.nan, np.nan
    eff = float(np.median(b - a))
    out.append(dict(analysis=label,
                    test="paired Wilcoxon signed-rank (chromosome-level consistency)",
                    n_units=int(len(a)), statistic=stat, p=p,
                    effect_median_diff_group2_minus_group1=eff))
    return p, eff


def claim_family(analysis):
    """Claim-level family for Holm correction of the Wilcoxon rows."""
    if analysis.startswith("single_molecule."):
        return "single_molecule"
    if ".5mC:" in analysis or analysis.startswith("global.5mC"):
        return "5mC"
    if (".5hmC:" in analysis or analysis.startswith("global.5hmC")
            or "oxidation_fraction" in analysis):
        return "5hmC"
    return ""


def holm_adjust(stats_out):
    """Holm step-down adjusted p per claim family (Wilcoxon rows only)."""
    fams = {}
    for r in stats_out:
        fam = claim_family(r.get("analysis", ""))
        if (fam and str(r.get("test", "")).startswith("paired Wilcoxon")
                and np.isfinite(r.get("p", np.nan))):
            fams.setdefault(fam, []).append(r)
    for fam, rows in fams.items():
        m = len(rows)
        prev = 0.0
        for i, r in enumerate(sorted(rows, key=lambda r: r["p"]), 1):
            prev = max(prev, min(1.0, (m - i + 1) * r["p"]))
            r["holm_family"] = fam
            r["p_holm"] = prev


def bracket(ax, x1, x2, y, p, pad, fs=9):
    """Significance bracket inside the axes; drawn only when significant."""
    if not np.isfinite(p) or p >= 0.05:
        return
    s = star(p)
    ax.plot([x1, x1, x2, x2], [y, y + pad, y + pad, y], color="black", lw=1.0)
    ax.text((x1 + x2) / 2, y + pad * 1.15, s, ha="center", va="bottom", fontsize=fs)


def bar_pair(ax, vals_g1, vals_g2, labels, ylabel, title, stats_out, test_label,
             lab_g1, lab_g2, show_ylabel=True):
    """Grouped bars per label: per-chromosome mean+-sd with pairing test."""
    x = np.arange(len(labels))
    means = ([np.nanmean(v) for v in vals_g1], [np.nanmean(v) for v in vals_g2])
    sds = ([np.nanstd(v, ddof=1) for v in vals_g1], [np.nanstd(v, ddof=1) for v in vals_g2])
    w = 0.36
    ax.bar(x - w / 2, means[0], w, yerr=sds[0], capsize=4, color=C_G1,
           edgecolor="black", lw=0.6, label=lab_g1)
    ax.bar(x + w / 2, means[1], w, yerr=sds[1], capsize=4, color=C_G2,
           edgecolor="black", lw=0.6, label=lab_g2)
    top = max((m + s) for ms, ss in zip(means, sds) for m, s in zip(ms, ss))
    ax.set_ylim(0, top * 1.55 if top > 0 else 1)
    for xi, (m1, s1, m2, s2) in enumerate(zip(means[0], sds[0], means[1], sds[1])):
        y1 = m1 + s1 + top * 0.02
        y2 = m2 + s2 + top * 0.02
        if abs(y1 - y2) < top * 0.06:
            y1 += top * 0.07
        ax.text(xi - w / 2, y1, f"{m1:.3g}", ha="center", va="bottom", fontsize=8)
        ax.text(xi + w / 2, y2, f"{m2:.3g}", ha="center", va="bottom", fontsize=8)
    for xi in range(len(labels)):
        p, _eff = paired_test(vals_g1[xi], vals_g2[xi], f"{test_label}:{labels[xi]}", stats_out)
        bracket(ax, xi - w / 2, xi + w / 2, top * 1.18, p, pad=top * 0.03)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    if show_ylabel:
        ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)


def binned_curve(ax, x, y, nbins=20, color="black", label=None):
    """Binned mean +- sem curve over x in [0, 1]."""
    bins = np.linspace(0, 1, nbins + 1)
    idx = np.clip(np.digitize(x, bins) - 1, 0, nbins - 1)
    xs, ys, es = [], [], []
    for b in range(nbins):
        m = idx == b
        if m.sum() >= 30:
            xs.append((bins[b] + bins[b + 1]) / 2)
            ys.append(y[m].mean())
            es.append(y[m].std(ddof=1) / np.sqrt(m.sum()))
    xs, ys, es = map(np.array, (xs, ys, es))
    ax.plot(xs, ys, "-o", ms=3, color=color, lw=1.5, label=label)
    ax.fill_between(xs, ys - es, ys + es, color=color, alpha=0.18, lw=0)


# ---------------- table loading ----------------
def load_tables(datadir):
    """Load the three summary TSVs into dicts keyed as the analysis needs."""
    summary = os.path.join(datadir, "summary")
    global_rows = {}
    with open(os.path.join(summary, "global_stats.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            global_rows[row["sample"]] = {k: float(v) for k, v in row.items() if k != "sample"}
    ctx = collections.defaultdict(lambda: collections.defaultdict(dict))
    with open(os.path.join(summary, "context_stats_long.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ctx[(row["axis"], row["class"])][row["sample"]][row["chrom"]] = np.array(
                [float(row[k]) for k in ("n_obs", "n_m", "n_h", "sum_pm", "sum_ph")])
    win = {"chrom": []}
    samples = list(global_rows)
    for s in samples:
        win[s] = {c: [] for c in WIN_COLS}
    with open(os.path.join(summary, "window_rates.tsv")) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            win["chrom"].append(row["chrom"])
            for s in samples:
                for c in WIN_COLS:
                    win[s][c].append(float(row[f"{s}.{c}"]))
    for s in samples:
        for c in WIN_COLS:
            win[s][c] = np.array(win[s][c])
    win["chrom"] = np.array(win["chrom"])
    return global_rows, ctx, win, samples


# ---------------- figure stages ----------------
def save_fig(fig, out_base, fmts, dpi, logger):
    """Run the ink gate once, then save in every requested format."""
    assert_no_text_overlaps(fig, dpi=100)
    for fmt in fmts:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi)
        logger.info(f"wrote {out_base}.{fmt}")


def fig_global(gvals, stats_out, lab, figdir, fmts, dpi, logger):
    """fig1: global 5mC rate / 5hmC rate / oxidation fraction."""
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2))
    bar_pair(axes[0], [gvals["m"][lab.g1]], [gvals["m"][lab.g2]], ["5mC rate"],
             "modified calls / own-strand observations", "", stats_out, "global.5mC_rate", lab.g1, lab.g2)
    bar_pair(axes[1], [gvals["h"][lab.g1]], [gvals["h"][lab.g2]], ["5hmC rate"],
             "modified calls / own-strand observations", "", stats_out, "global.5hmC_rate", lab.g1, lab.g2)
    bar_pair(axes[2], [gvals["ox"][lab.g1]], [gvals["ox"][lab.g2]], ["5hmC oxidation fraction"],
             "sum p(5hmC) / (sum p(5mC) + sum p(5hmC))", "", stats_out, "global.oxidation_fraction",
             lab.g1, lab.g2)
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("global modification landscape (chromosome mean ± sd, n=22; paired Wilcoxon signed-rank)",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    save_fig(fig, os.path.join(figdir, "fig1_global_composition"), fmts, dpi, logger)
    plt.close(fig)


def fig_relation(win, samples, groups, ok_win, stats_out, figdir, fmts, dpi, logger,
                 win_bp=10000):
    """fig2: window 5mC rate vs 5hmC rate curves for both groups on one axis."""
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    n_win = None
    wlab = win_label(win_bp)
    pvals = []
    colors = [C_G1, C_G2]
    for gi, (label, ss) in enumerate(groups.items()):
        for s in ss:
            wm = win[s]["n_m"] / np.maximum(win[s]["n_obs"], 1)
            wh = win[s]["n_h"] / np.maximum(win[s]["n_obs"], 1)
            m = ok_win & (wm > -1) & np.isfinite(wh)
            rho, p = sps.spearmanr(wm[m], wh[m])
            pvals.append(float(p))
            n_win = int(m.sum())
            binned_curve(ax, wm[m], wh[m], color=colors[gi],
                         label=f"{s} ({label}): Spearman ρ={rho:.3f}")
            stats_out.append(dict(analysis=f"window_relation.{s}",
                                  test="Spearman (window 5mC rate vs 5hmC rate)",
                                  n_units=int(m.sum()), statistic=float(rho), p=float(p),
                                  effect_median_diff_group2_minus_group1=np.nan))
    p_min = min(pvals) if pvals else np.nan
    ax.set_xlabel(f"window 5mC rate ({wlab})")
    ax.set_ylabel(f"window 5hmC rate ({wlab})")
    ax.set_title("5hmC rate peaks at intermediate 5mC windows, in both groups alike\n"
                 f"{wlab} windows, binned mean ± sem; n={n_win} windows; Spearman {fmt_p(p_min)}", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save_fig(fig, os.path.join(figdir, "fig2_m5c_5hmc_relationship"), fmts, dpi, logger)
    plt.close(fig)


def fig_delta(win, samples, lab, ok_win, stats_out, figdir, fmts, dpi, logger,
              win_bp=10000):
    """fig3: window-level deltas (group2 - group1) and baseline-binned shift."""
    wlab = win_label(win_bp)

    def g_rate(num):
        per = {s: win[s][num] / np.maximum(win[s]["n_obs"], 1) for s in samples}
        g1 = np.nanmean(np.stack([per[s] for s in lab.samples_g1]), axis=0) \
            if len(lab.samples_g1) > 1 else per[lab.samples_g1[0]]
        g2 = np.nanmean(np.stack([per[s] for s in lab.samples_g2]), axis=0) \
            if len(lab.samples_g2) > 1 else per[lab.samples_g2[0]]
        return g1, g2

    wm1, wm2 = g_rate("n_m")
    wh1, wh2 = g_rate("n_h")
    d_m = wm2 - wm1
    d_h = wh2 - wh1
    m3 = ok_win
    rho, p = sps.spearmanr(d_m[m3], d_h[m3])
    stats_out.append(dict(analysis="aging_delta.dcorr",
                          test=f"Spearman (window d5mC vs d5hmC, {lab.g2} - {lab.g1})",
                          n_units=int(m3.sum()), statistic=float(rho), p=float(p),
                          effect_median_diff_group2_minus_group1=np.nan))
    q = collections.Counter()
    for a, b in zip(d_m[m3] > 0, d_h[m3] > 0):
        q[(a, b)] += 1
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
    ax = axes[0]
    ax.scatter(d_m[m3], d_h[m3], s=5, alpha=0.12, color="#7F8C8D", lw=0)
    ax.axhline(0, color="black", lw=0.8); ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel(f"Δ window 5mC rate ({lab.g2} − {lab.g1})")
    ax.set_ylabel(f"Δ window 5hmC rate ({lab.g2} − {lab.g1})")
    ax.set_title(f"window-level deltas; Spearman ρ={rho:.3f}, {fmt_p(p)}\n"
                 f"5mC↓5hmC↑: {q[(False, True)]} | 5mC↑5hmC↓: {q[(True, False)]} | "
                 f"both↑: {q[(True, True)]} | both↓: {q[(False, False)]}", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax = axes[1]
    binned_curve(ax, wm1[m3], d_h[m3], color="black")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel(f"{lab.g1} window 5mC rate ({wlab})")
    ax.set_ylabel(f"Δ window 5hmC rate ({lab.g2} − {lab.g1})")
    ax.set_title("5hmC change binned by baseline 5mC (mean ± sem)", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save_fig(fig, os.path.join(figdir, "fig3_aging_delta"), fmts, dpi, logger)
    plt.close(fig)


def fig_context(ctx, chroms, samples, lab, stats_out, figdir, fmts, dpi, logger):
    """fig4/fig5: 5mC and 5hmC rates by genomic context."""
    genic_classes = ["promoter", "gene_body", "intergenic"]
    te_classes = ["SINE", "LINE", "LTR", "DNA", "nonTE"]

    def rates(axis, cls):
        out = {}
        for s in samples:
            per = ctx[(axis, cls)].get(s, {})
            v = np.stack([per[c] for c in chroms]) if per else np.zeros((len(chroms), 5))
            n_obs = np.maximum(v[:, 0], 1)
            out[s] = (v[:, 1] / n_obs, v[:, 2] / n_obs)
        return out

    for metric_i, metric_name, fname in ((0, "5mC rate", "fig4_context_5mc"),
                                          (1, "5hmC rate", "fig5_context_5hmc")):
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
        for ax, axis, classes, show_yl in ((axes[0], "genic", genic_classes, True),
                                           (axes[1], "te", te_classes, False)):
            vals = [[], []]
            for cls in classes:
                r = rates(axis, cls)
                g1 = np.nanmean(np.stack([r[s][metric_i] for s in lab.samples_g1]), axis=0) \
                    if len(lab.samples_g1) > 1 else r[lab.samples_g1[0]][metric_i]
                g2 = np.nanmean(np.stack([r[s][metric_i] for s in lab.samples_g2]), axis=0) \
                    if len(lab.samples_g2) > 1 else r[lab.samples_g2[0]][metric_i]
                vals[0].append(g1); vals[1].append(g2)
            bar_pair(ax, vals[0], vals[1], classes, metric_name, f"{axis} context",
                     stats_out, f"context.{axis}.{metric_name.split()[0]}",
                     lab.g1, lab.g2, show_ylabel=show_yl)
        axes[0].legend(frameon=False, fontsize=8)
        fig.suptitle(f"{metric_name} by genomic context (chromosome mean ± sd, n=22; "
                     f"paired Wilcoxon signed-rank)", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        save_fig(fig, os.path.join(figdir, fname), fmts, dpi, logger)
        plt.close(fig)


def fig_single(win, samples, lab, ok_fib, stats_out, figdir, fmts, dpi, logger,
               win_bp=10000, min_cond_fibers=10):
    """fig6: single-molecule co-occurrence of 5hmC and 5mC."""
    wlab = win_label(win_bp)

    def cond_probs(s):
        nf, nm, nh, nb = win[s]["n_fibers"], win[s]["n_mfib"], win[s]["n_hfib"], win[s]["n_bothfib"]
        p_h_m = np.where(nm >= min_cond_fibers, nb / np.maximum(nm, 1), np.nan)
        p_h_nm = np.where((nf - nm) >= min_cond_fibers,
                          (nh - nb) / np.maximum(nf - nm, 1), np.nan)
        burden = win[s]["sum_h"] / np.maximum(nf, 1)
        return p_h_m, p_h_nm, burden

    def per_chrom_mean(vals, m):
        out = []
        for c in lab.chroms:
            sel = m & (win["chrom"] == c)
            out.append(np.nanmean(vals[sel]) if sel.sum() >= 5 else np.nan)
        return np.array(out)

    pm = {s: cond_probs(s) for s in samples}
    gvals = {}
    for gi, ss in ((0, lab.samples_g1), (1, lab.samples_g2)):
        arrs = [[per_chrom_mean(pm[s][k], ok_fib) for s in ss] for k in range(3)]
        gvals[gi] = [np.nanmean(np.stack(a), axis=0) if len(a) > 1 else a[0] for a in arrs]
    panels = [
        ("P(5hmC ≥1 | 5mC ≥1) per window", gvals[0][0], gvals[1][0], "single_molecule.P_h_given_m"),
        ("P(5hmC ≥1 | 5mC =0) per window", gvals[0][1], gvals[1][1], "single_molecule.P_h_given_no_m"),
        (f"5hmC calls per fiber ({wlab} window)", gvals[0][2], gvals[1][2], "single_molecule.h_burden"),
    ]
    ylabs = ["window fraction", "window fraction", "calls per fiber"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.1))
    for ax, (t, vy, va, tlab), yl in zip(axes, panels, ylabs):
        bar_pair(ax, [vy], [va], [t], yl, "", stats_out, tlab, lab.g1, lab.g2)
        ax.tick_params(axis="x", labelsize=8)
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle(f"single-molecule co-occurrence (per {wlab} window; chromosome mean ± sd, n=22; "
                 "paired Wilcoxon signed-rank)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    save_fig(fig, os.path.join(figdir, "fig6_single_molecule"), fmts, dpi, logger)
    plt.close(fig)


class Labels:
    """Group labels and per-group sample lists for figure legends."""

    def __init__(self, groups):
        self.g1, self.g2 = list(groups)
        self.samples_g1 = list(groups[self.g1])
        self.samples_g2 = list(groups[self.g2])
        self.chroms = None


def run_analysis(datadir, groups, min_obs, min_fibers, min_cond_fibers, skip_context_figs,
                 fmts, dpi, logger, win_bp=10000):
    """Orchestrate table loading, statistics and the six conclusion figures."""
    global_rows, ctx, win, samples = load_tables(datadir)
    lab = Labels(groups)
    figdir = os.path.join(datadir, "conclusion_figures")
    os.makedirs(figdir, exist_ok=True)
    stats_out = []
    chroms = sorted({c for s in samples for c in ctx[("genic", "promoter")].get(s, {})})
    lab.chroms = chroms

    def gmean(per_sample):
        g1 = np.nanmean(np.stack([per_sample[s] for s in lab.samples_g1]), axis=0) \
            if len(lab.samples_g1) > 1 else per_sample[lab.samples_g1[0]]
        g2 = np.nanmean(np.stack([per_sample[s] for s in lab.samples_g2]), axis=0) \
            if len(lab.samples_g2) > 1 else per_sample[lab.samples_g2[0]]
        return g1, g2

    per_sample = {k: {} for k in ("m", "h", "ox")}
    for s in samples:
        v = np.stack([sum((ctx[("genic", c)].get(s, {}).get(ch, np.zeros(5))
                           for c in ("promoter", "gene_body", "intergenic")), np.zeros(5))
                      for ch in chroms])
        n_obs, n_m, n_h, spm, sph = v.T
        per_sample["m"][s] = n_m / n_obs
        per_sample["h"][s] = n_h / n_obs
        per_sample["ox"][s] = sph / (spm + sph)
    gvals = {}
    for k in ("m", "h", "ox"):
        gvals[k] = dict(zip((lab.g1, lab.g2), gmean(per_sample[k])))
    fig_global(gvals, stats_out, lab, figdir, fmts, dpi, logger)

    ok_win = (win[samples[0]]["n_obs"] >= min_obs)
    for s in samples[1:]:
        ok_win &= (win[s]["n_obs"] >= min_obs)
    ok_fib = ok_win.copy()
    for s in samples:
        ok_fib &= (win[s]["n_fibers"] >= min_fibers)

    fig_relation(win, samples, groups, ok_win, stats_out, figdir, fmts, dpi, logger,
                 win_bp=win_bp)
    fig_delta(win, samples, lab, ok_win, stats_out, figdir, fmts, dpi, logger,
              win_bp=win_bp)
    if not skip_context_figs:
        fig_context(ctx, chroms, samples, lab, stats_out, figdir, fmts, dpi, logger)
    fig_single(win, samples, lab, ok_fib, stats_out, figdir, fmts, dpi, logger,
               win_bp=win_bp, min_cond_fibers=min_cond_fibers)

    holm_adjust(stats_out)
    keys = ["analysis", "test", "n_units", "statistic", "p", "holm_family", "p_holm",
            "effect_median_diff_group2_minus_group1"]
    with open(os.path.join(datadir, "summary", "stats_summary.tsv"), "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in stats_out:
            fh.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")
    logger.info(f"stats_summary.tsv written ({len(stats_out)} rows)")


def parse_args():
    """Parse CLI arguments."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-g", "--groups", required=True,
                    help='two-group design JSON {label:[samples]}, control group first')
    ap.add_argument("-d", "--datadir", required=True,
                    help="mods_relationship output directory (holds summary/ and data/)")
    ap.add_argument("-F", "--format", action="append", default=None,
                    help="output figure format, repeatable (default png)")
    ap.add_argument("-D", "--dpi", type=int, default=200, help="figure dpi (default 200)")
    ap.add_argument("-w", "--win", type=int, default=10000,
                    help="window size in bp used for the window tables (default 10000); "
                         "only affects axis/title labels, the tables carry the windows")
    ap.add_argument("-n", "--min-obs", type=int, default=50,
                    help="minimum own-strand observations per window (default 50)")
    ap.add_argument("-b", "--min-fibers", type=int, default=20,
                    help="minimum fibers per window for single-molecule stats (default 20)")
    ap.add_argument("--min-cond-fibers", type=int, default=10,
                    help="minimum fibers in the condition / complement group of a window "
                         "for the conditional-probability panels of fig6 (default 10)")
    ap.add_argument("-s", "--skip-context-figs", action="store_true",
                    help="skip fig4/fig5 when the context annotations were not configured")
    ap.add_argument("-l", "--log", default=None, help="log file path (also logs to stdout)")
    return ap.parse_args()


def main():
    """Orchestrate table loading, statistics and figure rendering."""
    args = parse_args()
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    logger = setup_logger("mods_relationship_fig", log_file=args.log, stream=sys.stdout)
    groups = json.loads(args.groups)
    if len(groups) != 2 or not all(groups.values()):
        raise ValueError(f"--groups must define exactly 2 non-empty groups, got {groups!r}")
    fmts = args.format or ["png"]
    run_analysis(args.datadir, groups, args.min_obs, args.min_fibers,
                 args.min_cond_fibers, args.skip_context_figs, fmts, args.dpi, logger,
                 win_bp=args.win)
    logger.info("mods_relationship_fig finished")


if __name__ == "__main__":
    main()
