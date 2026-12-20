#!/usr/bin/env python3
"""Render the TE locus screen evidence figures.

Figures written to the output directory (all text English, no titles, bold
panel letters, blue/orange primary colors, threshold lines as legend entries):

* ``te_autonomous_screen_evidence.<fmt>`` -- panel A: intergenic locus UMI
  boxplots per family with the dead-panel P95 line; panel B: strand x 3'
  enrichment discrimination plane; panel C: strand-resolved raw read
  profiles of the exemplar loci on a symlog axis.
* ``te_promoter_sense_skew.<fmt>`` -- paired sense/antisense bar chart for
  promoter-proximal loci per family, with exact binomial p-values.

An embedded text-overlap/off-canvas/legend probe is run on every figure and
raises on failure.

Usage:
    env -u PYTHONPATH /home/luosg/miniforge3/bin/python figures.py \
        --locus-tsv A_locus_candidates.tsv \
        --panel-loci-tsv panel_loci_floor.tsv \
        --verdicts-tsv A_final_verdicts.tsv \
        --profile-tsv A3_profile_enrichment.tsv \
        --strand-tsv A2b_strand_test.tsv \
        --promoter-candidates-tsv B_regulatory_candidates.tsv \
        --teposition-root /data/.../te/auto_trans \
        --control-families Charlie17,L1M6B,MER50-int,MER51-int \
        --formats png,svg --dpi 300 --out-dir figures \
        --out-summary-json figure_screens_summary.json
"""
from __future__ import annotations

import argparse
import io
import json
import logging
import os
import sys
from typing import Dict, List, Optional, Sequence, TextIO, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

logger = logging.getLogger(__name__)

BLUE = "#31688E"
ORANGE = "#E08214"
GREY = "#9E9E9E"
DARKRED = "#B2182B"
EXTRA_COLORS = ["#7570B3", "#66A61E", "#A6761D", "#666666"]
EXEMPLAR_NAME = "exemplar_locus_profiles.tsv"


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers."""
    log = logging.getLogger(logger_name)
    log.propagate = True
    log.setLevel(level)
    log.handlers.clear()
    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        log.addHandler(file_handler)
    stream_handler = logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    log.addHandler(stream_handler)
    return log


def normalize_csv(values: Sequence[str]) -> List[str]:
    """Flatten repeatable/comma-separated CLI values into one list."""
    out: List[str] = []
    for v in values:
        out.extend(part.strip() for part in v.split(",") if part.strip())
    return out


def read_tsv(path: str) -> pd.DataFrame:
    """Read a TSV, dropping comment and blank lines."""
    with open(path) as fh:
        lines = [line for line in fh
                 if line.strip() and not line.startswith("#")]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t")


def probe(fig: plt.Figure, name: str) -> None:
    """Pairwise text-bbox overlap, off-canvas and legend-box check."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    texts = []
    for ax in fig.axes:
        texts += list(ax.texts)
        for lbl in (ax.xaxis.label, ax.yaxis.label):
            if lbl.get_text():
                texts.append(lbl)
        ticks = []
        lo, hi = sorted(ax.get_xlim())
        for t in ax.xaxis.get_major_ticks():
            if lo <= t.get_loc() <= hi and t.label1.get_text():
                ticks.append(t.label1)
        lo, hi = sorted(ax.get_ylim())
        for t in ax.yaxis.get_major_ticks():
            if lo <= t.get_loc() <= hi and t.label1.get_text():
                ticks.append(t.label1)
        texts += ticks
    texts += [t for t in fig.texts if t.get_text()]
    legends = [ax.get_legend() for ax in fig.axes if ax.get_legend()]
    for leg in legends:
        texts += list(leg.get_texts())
    boxes = []
    for t in texts:
        try:
            bb = t.get_window_extent(rend)
        except Exception:
            continue
        if np.isfinite(bb.width) and np.isfinite(bb.height) and bb.width > 0:
            boxes.append((t, bb))
    problems: List[str] = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            t1, b1 = boxes[i]
            t2, b2 = boxes[j]
            if (t1.get_text().strip() == t2.get_text().strip()
                    and t1.get_position() == t2.get_position()):
                continue
            if b1.overlaps(b2):
                problems.append(
                    f"OVERLAP '{t1.get_text()[:24]}' x '{t2.get_text()[:24]}'")
    width, height = fig.canvas.get_width_height()
    for t, bb in boxes:
        if bb.x0 < -2 or bb.y0 < -2 or bb.x1 > width + 2 or bb.y1 > height + 2:
            problems.append(f"OFF-CANVAS '{t.get_text()[:30]}'")
    for leg in legends:
        lb = leg.get_window_extent(rend)
        owner = None
        for ax in fig.axes:
            if ax.get_legend() is leg:
                owner = ax
                continue
            ab = ax.get_window_extent(rend)
            if lb.overlaps(ab):
                problems.append("LEGEND overlaps foreign axes box")
        if owner is not None and lb.y1 <= owner.get_window_extent(rend).y1:
            pad = 8
            for coll in owner.collections:
                off = coll.get_offsets()
                if len(off) == 0:
                    continue
                disp = owner.transData.transform(off)
                inside = ((disp[:, 0] > lb.x0 - pad)
                          & (disp[:, 0] < lb.x1 + pad)
                          & (disp[:, 1] > lb.y0 - pad)
                          & (disp[:, 1] < lb.y1 + pad))
                if inside.any():
                    problems.append(
                        f"LEGEND covers {int(inside.sum())} scatter marks")
    if problems:
        raise AssertionError(
            f"[{name}] probe failures:\n" + "\n".join(problems))
    logger.info("[%s] text probe clean (%d text artists, %d legends)",
                name, len(boxes), len(legends))


def resolve_exemplar(
    explicit: Optional[str],
    verdicts_tsv: str,
    locus_tsv: str,
    profile_tsv: str,
    strand_tsv: Optional[str],
    out_dir: str,
) -> Optional[str]:
    """Find the exemplar profile TSV without changing the fixed CLI."""
    if explicit:
        if not os.path.exists(explicit):
            raise SystemExit(f"[FATAL] --exemplar-tsv not found: {explicit}")
        return explicit
    search_dirs = [
        os.path.dirname(os.path.abspath(verdicts_tsv)),
        os.path.dirname(os.path.abspath(locus_tsv)),
        os.path.dirname(os.path.abspath(profile_tsv)),
    ]
    if strand_tsv:
        search_dirs.append(os.path.dirname(os.path.abspath(strand_tsv)))
    search_dirs.append(out_dir)
    for directory in search_dirs:
        path = os.path.join(directory, EXEMPLAR_NAME)
        if os.path.exists(path):
            return path
    return None


def build_figure1(
    locus: pd.DataFrame,
    panel: pd.DataFrame,
    verdicts: pd.DataFrame,
    a3_profile: Optional[pd.DataFrame],
    strand: Optional[pd.DataFrame],
    exemplar: pd.DataFrame,
    control_families: Sequence[str],
    out_dir: str,
    formats: Sequence[str],
    dpi: int,
) -> float:
    """Build the three-panel evidence figure and return the panel P95."""
    fig = plt.figure(figsize=(12.5, 10.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 0.85],
                          hspace=0.62, wspace=0.28,
                          left=0.085, right=0.97, top=0.96, bottom=0.13)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Panel A: intergenic locus UMI by family
    cand_fams = sorted(dict.fromkeys(locus["family"]))
    fams = list(cand_fams) + [f for f in control_families
                              if f not in cand_fams]
    data = []
    labels = []
    is_cand = []
    for fam in fams:
        if fam in cand_fams:
            vals = pd.to_numeric(
                locus.loc[locus["family"] == fam, "n_umi_total"],
                errors="coerce").dropna()
            cand = True
        else:
            vals = pd.to_numeric(
                panel.loc[panel["family"] == fam, "n_umi_total"],
                errors="coerce").dropna()
            cand = False
        if len(vals) == 0:
            continue
        data.append(np.log10(vals.to_numpy(dtype=float) + 1.0))
        labels.append(fam)
        is_cand.append(cand)
    bp = ax_a.boxplot(
        data, patch_artist=True, widths=0.62, showfliers=True,
        flierprops=dict(marker=".", markersize=2.5, markerfacecolor=GREY,
                        markeredgecolor="none", alpha=0.5))
    for i, cand in enumerate(is_cand):
        color = BLUE if cand else GREY
        bp["boxes"][i].set_facecolor(color)
        bp["boxes"][i].set_alpha(0.55)
        bp["boxes"][i].set_edgecolor("black")
        bp["boxes"][i].set_linewidth(0.7)
    for med in bp["medians"]:
        med.set_color("black")
        med.set_linewidth(1.0)
    panel_umi = pd.to_numeric(panel["n_umi_total"], errors="coerce").dropna()
    panel_p95 = float(panel_umi.quantile(0.95)) if len(panel_umi) else 0.0
    ax_a.axhline(np.log10(panel_p95 + 1), ls="--", lw=1.1, color=DARKRED)
    ax_a.set_xticks(range(1, len(labels) + 1))
    ax_a.set_xticklabels(labels, rotation=90, fontsize=7.5)
    ax_a.set_ylabel("log10(UMI + 1), intergenic loci")
    ax_a.set_xlabel("TE family (candidates blue, dead controls grey)")
    ax_a.text(0.0, 1.03, "A", transform=ax_a.transAxes, fontsize=15,
              fontweight="bold", va="bottom", ha="left")
    handles = [Line2D([0], [0], ls="--", lw=1.1, color=DARKRED,
                      label=f"dead-panel P95 (UMI = {panel_p95:.0f})")]
    ax_a.legend(handles=handles, loc="upper right", fontsize=8,
                frameon=False, handlelength=1.8)
    y_lo, y_hi = ax_a.get_ylim()
    for i, vals in enumerate(data):
        ax_a.text(i + 1, y_hi * 0.02 + y_lo, f"n={len(vals)}",
                  ha="center", va="bottom", fontsize=6.5, color="0.35")

    # Panel B: discrimination plane
    v = verdicts.copy()
    v["frac_sense"] = pd.to_numeric(v.get("frac_sense_to_element"),
                                    errors="coerce")
    v["front_half"] = pd.to_numeric(v.get("front_half_ratio"),
                                    errors="coerce")
    if "passes_all" in v.columns:
        vv = v[v["passes_all"] == True]  # noqa: E712
    else:
        vv = v
    vv = vv.dropna(subset=["frac_sense", "front_half"])
    if strand is not None and a3_profile is not None:
        strand_ctrl = strand[strand["set"] == "control"].copy()
        a3_ctrl = a3_profile[a3_profile["set"] == "control"].copy()
        if "locus_id" in strand_ctrl.columns and "locus_id" in a3_ctrl.columns:
            ctr = strand_ctrl.merge(
                a3_ctrl[["locus_id", "front_half_ratio"]],
                on="locus_id", how="inner")
        else:
            keys = ["family", "chrom", "span_start", "span_end", "te_strand"]
            ctr = strand_ctrl.merge(a3_ctrl[keys + ["front_half_ratio"]],
                                    on=keys, how="inner")
        ctr["frac_sense"] = pd.to_numeric(ctr["frac_sense_to_element"],
                                          errors="coerce")
        ctr["front_half"] = pd.to_numeric(ctr["front_half_ratio"],
                                          errors="coerce")
        ctr = ctr.dropna(subset=["frac_sense", "front_half"])
        ax_b.scatter(ctr["frac_sense"], ctr["front_half"], s=9, color=GREY,
                     alpha=0.45, edgecolors="none", zorder=1,
                     label="dead-panel loci (top 105 by UMI)")
    groups = [
        (vv["verdict"].str.startswith("自主转录候选"), BLUE, "o", 1.0,
         "autonomous candidate (5/5 layers)"),
        (vv["verdict"].str.startswith("元件同向候选"), ORANGE, "o", 0.75,
         "element-sense candidate"),
        (vv["verdict"].str.startswith("host_driven"), DARKRED, "D", 0.85,
         "host-driven read-through"),
        (~vv["verdict"].str.startswith(("自主转录候选", "元件同向候选",
                                        "host_driven")), "0.45", "o", 0.5,
         "background / intermediate"),
    ]
    for mask, color, mk, alpha, label in groups:
        sub = vv[mask]
        if len(sub) == 0:
            continue
        ax_b.scatter(sub["frac_sense"], sub["front_half"],
                     s=26 if mk == "D" else 22, c=color, marker=mk,
                     alpha=alpha, edgecolors="black", linewidths=0.4, zorder=3,
                     label=f"{label} (n={len(sub)})")
    ax_b.axvline(0.9, ls="--", lw=1.0, color="0.25", zorder=2)
    ax_b.axhline(0.130, ls=":", lw=1.2, color="0.25", zorder=2)
    ax_b.set_xlim(-0.04, 1.04)
    ax_b.set_ylim(-0.04, 1.08)
    ax_b.set_xlabel("reads on element strand (frac_sense_to_element)")
    ax_b.set_ylabel("reads in element 5' half\n(front_half_ratio)")
    ax_b.text(0.0, 1.03, "B", transform=ax_b.transAxes, fontsize=15,
              fontweight="bold", va="bottom", ha="left")
    handles, _ = ax_b.get_legend_handles_labels()
    handles += [
        Line2D([0], [0], ls="--", lw=1.0, color="0.25",
               label="strand threshold 0.9"),
        Line2D([0], [0], ls=":", lw=1.2, color="0.25",
               label="3' enrichment P05 = 0.130")]
    ax_b.legend(handles=handles, loc="upper center", fontsize=7, ncol=2,
                frameon=False, handletextpad=0.5, labelspacing=0.28,
                columnspacing=0.9, bbox_to_anchor=(0.5, -0.24))

    # Panel C: strand-resolved exemplar profiles
    loci = list(dict.fromkeys(exemplar["locus"]))
    colors = [BLUE, ORANGE, DARKRED] + EXTRA_COLORS
    color_of = {locus: colors[i % len(colors)]
                for i, locus in enumerate(loci)}
    regions = list(dict.fromkeys(exemplar["region"]))
    width = 0.24
    n_loc = len(loci)
    for li, locus in enumerate(loci):
        sub = exemplar[exemplar["locus"] == locus]
        xs = (np.arange(len(regions))
              + (li - (n_loc - 1) / 2.0) * (width + 0.03))
        by_region = sub.set_index("region")
        sense = np.array([float(by_region.loc[r, "sense"]) for r in regions])
        opp = np.array([float(by_region.loc[r, "opposite"]) for r in regions])
        ax_c.bar(xs, sense, width=width * 0.92, color=color_of[locus],
                 edgecolor="black", linewidth=0.5,
                 label=(f"{locus} — element-strand reads"
                        if li == 0 else None),
                 zorder=3)
        ax_c.bar(xs, opp, width=width * 0.92, bottom=sense,
                 color=color_of[locus], alpha=0.25, hatch="//",
                 edgecolor="black", linewidth=0.5,
                 label=("opposite-strand reads (all loci)"
                        if li == 0 else None),
                 zorder=3)
    ax_c.set_xticks(np.arange(len(regions)) + width * 0.5)
    ax_c.set_xticklabels(regions, fontsize=9)
    ax_c.set_ylabel("unique reads (2 samples pooled)")
    ax_c.set_yscale("symlog", linthresh=10)
    cmax = float(exemplar[["sense", "opposite"]].to_numpy().sum(axis=1).max())
    ax_c.set_ylim(0, max(1.0, cmax) * 1.35)
    ax_c.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
        lambda x, _: f"{x:g}"))
    ax_c.set_xlabel("region along element (5' to 3', element coordinates)")
    ax_c.text(0.0, 1.03, "C", transform=ax_c.transAxes, fontsize=15,
              fontweight="bold", va="bottom", ha="left")
    handles = [Patch(facecolor="0.4", edgecolor="black",
                     label="element-strand reads (bar color per locus)"),
               Patch(facecolor="0.4", alpha=0.25, hatch="//",
                     edgecolor="black", label="opposite-strand reads")]
    for locus in loci:
        handles.append(Patch(facecolor=color_of[locus], edgecolor="black",
                             label=locus))
    ax_c.legend(handles=handles, loc="upper center", fontsize=7.5,
                frameon=False, ncol=3, handlelength=1.4,
                bbox_to_anchor=(0.5, -0.16), columnspacing=1.0)

    probe(fig, "fig1")
    for fmt in formats:
        fig.savefig(os.path.join(out_dir,
                                 f"te_autonomous_screen_evidence.{fmt}"),
                    dpi=dpi)
    plt.close(fig)
    return panel_p95


def build_figure2(
    promoter: pd.DataFrame,
    teposition_root: str,
    control_families: Sequence[str],
    out_dir: str,
    formats: Sequence[str],
    dpi: int,
) -> Tuple[List[str], Dict[str, Tuple[int, int, float]]]:
    """Build the promoter sense-skew figure and return counts by family."""
    pp = promoter[promoter["primary_category"] == "promoter_proximal"]
    fam_counts: Dict[str, Tuple[int, int, float]] = {}
    for fam in sorted(dict.fromkeys(pp["family"])):
        sub = pp[pp["family"] == fam]
        ns = int((sub["relation"] == "sense").sum())
        na = int((sub["relation"] == "antisense").sum())
        p = (float(stats.binomtest(ns, ns + na, 0.5).pvalue)
             if ns + na > 0 else np.nan)
        fam_counts[fam] = (ns, na, p)
    for fam in control_families:
        path = os.path.join(teposition_root, fam, "te_position_per_copy.tsv")
        table = pd.read_csv(path, sep="\t")
        sub = table[table["primary_category"] == "promoter_proximal"]
        ns = int((sub["relation"] == "sense").sum())
        na = int((sub["relation"] == "antisense").sum())
        p = (float(stats.binomtest(ns, ns + na, 0.5).pvalue)
             if ns + na > 0 else np.nan)
        fam_counts[fam] = (ns, na, p)

    fig2, ax = plt.subplots(figsize=(11.0, 5.2))
    fig2.subplots_adjust(left=0.09, right=0.97, top=0.94, bottom=0.3)
    fams2 = [f for f in fam_counts
             if fam_counts[f][0] + fam_counts[f][1] > 0]
    xs = np.arange(len(fams2))
    sense_v = [fam_counts[f][0] for f in fams2]
    anti_v = [fam_counts[f][1] for f in fams2]
    is_ctrl = [f in control_families for f in fams2]
    for off, vals, color, label in [(-0.19, sense_v, BLUE, "sense loci"),
                                    (0.19, anti_v, ORANGE, "antisense loci")]:
        for x, val, ctrl in zip(xs, vals, is_ctrl):
            ax.bar(x + off, val, width=0.36, color=color, edgecolor="black",
                   linewidth=0.5, alpha=0.55 if ctrl else 1.0,
                   hatch="//" if ctrl else None,
                   label=(label if (not ctrl and off == -0.19) else None),
                   zorder=3)
    for x, sv, av in zip(xs, sense_v, anti_v):
        ax.text(x - 0.19, sv + 0.6, str(sv), ha="center", va="bottom",
                fontsize=8, color=BLUE)
        ax.text(x + 0.19, av + 0.6, str(av), ha="center", va="bottom",
                fontsize=8, color=ORANGE)
    for x, fam in zip(xs, fams2):
        ns, na, p = fam_counts[fam]
        if not np.isfinite(p):
            continue
        ytxt = max(ns, na) + 5.5
        txt = f"p = {p:.1e}" if p < 0.05 else f"p = {p:.2f}, ns"
        ax.text(x, ytxt, txt, ha="center", va="bottom", fontsize=7.5,
                color="black")
    ax.set_xticks(xs)
    ax.set_xticklabels(fams2, rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("promoter-proximal loci (n)")
    top = max(max(sense_v), max(anti_v)) if fams2 else 1
    ax.set_ylim(0, max(1, top) * 1.55)
    ax.text(0.0, 1.03, "A", transform=ax.transAxes, fontsize=15,
            fontweight="bold", va="bottom", ha="left")
    handles = [Patch(facecolor=BLUE, edgecolor="black", label="sense loci"),
               Patch(facecolor=ORANGE, edgecolor="black",
                     label="antisense loci"),
               Patch(facecolor="0.75", edgecolor="black", hatch="//",
                     label="dead control family (hatched)")]
    ax.legend(handles=handles, loc="upper right", fontsize=9, frameon=False)
    probe(fig2, "fig2")
    for fmt in formats:
        fig2.savefig(os.path.join(out_dir,
                                  f"te_promoter_sense_skew.{fmt}"),
                     dpi=dpi)
    plt.close(fig2)
    return fams2, fam_counts


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Render TE locus screen evidence figures.")
    parser.add_argument("-i", "--locus-tsv", required=True,
                        help="Intergenic locus candidate TSV (A1).")
    parser.add_argument("-P", "--panel-loci-tsv", required=True,
                        help="Intergenic dead-panel loci TSV (A1).")
    parser.add_argument("-v", "--verdicts-tsv", required=True,
                        help="Final verdict TSV.")
    parser.add_argument("-p", "--profile-tsv", required=True,
                        help="Read-profile TSV (A3), or the exemplar profile "
                             "TSV when no A3 table is available.")
    parser.add_argument("-u", "--strand-tsv", default=None,
                        help="Optional strand/flank TSV (A2b).")
    parser.add_argument("-c", "--promoter-candidates-tsv", required=True,
                        help="Regulatory candidate TSV (B1).")
    parser.add_argument("-r", "--teposition-root", required=True,
                        help="Parent directory of per-family teposition runs.")
    parser.add_argument("-f", "--control-families", required=True,
                        action="append",
                        help="Dead-panel control families "
                             "(comma-joined or repeatable).")
    parser.add_argument("-F", "--formats", default=None,
                        action="append",
                        help="Output figure formats (comma-joined or "
                             "repeatable; default: png,svg).")
    parser.add_argument("-d", "--dpi", type=int, default=300,
                        help="Raster figure resolution (default: 300).")
    parser.add_argument("-O", "--out-dir", required=True,
                        help="Output directory for figures.")
    parser.add_argument("-J", "--out-summary-json", required=True,
                        help="Output JSON summary path.")
    parser.add_argument("-e", "--exemplar-tsv", default=None,
                        help="Optional exemplar region profile TSV; defaults to "
                             "exemplar_locus_profiles.tsv next to the inputs.")
    parser.add_argument("-l", "--log", default=None,
                        help="Optional log file path (stdout always logged).")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Render both figures end to end."""
    global logger
    args = parse_args(argv)
    logger = setup_logger("figures", stream=sys.stdout, log_file=args.log)
    os.makedirs(args.out_dir, exist_ok=True)
    formats = (normalize_csv(args.formats) if args.formats
               else ["png", "svg"])
    control_families = normalize_csv(args.control_families)

    locus = read_tsv(args.locus_tsv)
    panel = read_tsv(args.panel_loci_tsv)
    verdicts = read_tsv(args.verdicts_tsv)
    profile = read_tsv(args.profile_tsv)
    strand = read_tsv(args.strand_tsv) if args.strand_tsv else None
    promoter = read_tsv(args.promoter_candidates_tsv)

    exemplar_cols = {"locus", "region", "sense", "opposite"}
    if exemplar_cols <= set(profile.columns):
        exemplar = profile
        a3_profile = None
        logger.info("[figures] profile TSV is the exemplar table; "
                    "control points omitted from panel B")
    else:
        a3_profile = profile
        exemplar_path = resolve_exemplar(
            args.exemplar_tsv, args.verdicts_tsv, args.locus_tsv,
            args.profile_tsv, args.strand_tsv, args.out_dir)
        if exemplar_path is None:
            raise SystemExit(
                "[FATAL] exemplar profile table not found; pass "
                "--exemplar-tsv or place exemplar_locus_profiles.tsv next to "
                "the input tables")
        exemplar = read_tsv(exemplar_path)
        logger.info("[figures] exemplar profiles: %s", exemplar_path)

    panel_p95 = build_figure1(
        locus, panel, verdicts, a3_profile, strand, exemplar,
        control_families, args.out_dir, formats, args.dpi)
    fams2, fam_counts = build_figure2(
        promoter, args.teposition_root, control_families, args.out_dir,
        formats, args.dpi)

    summary = {
        "panel_p95_umi": float(panel_p95),
        "families": fams2,
        "sense_antisense": {f: [float(fam_counts[f][0]),
                                float(fam_counts[f][1])] for f in fams2},
        "binom_p": {f: (None if not np.isfinite(fam_counts[f][2])
                        else float(fam_counts[f][2])) for f in fams2},
    }
    with open(args.out_summary_json, "w") as fh:
        json.dump(summary, fh, indent=1)
    logger.info("[wrote] figures (%s) and %s", ",".join(formats),
                args.out_summary_json)


if __name__ == "__main__":
    main()
