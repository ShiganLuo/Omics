#!/usr/bin/env python3
"""Comparison figures for same-fiber co-actuation results (MAPQ-vetted pairs).

fig1: per-group observed-vs-independent-expected co-fire scatter plus the
      firing-set structure bars of the significant pairs.
fig2: genome-wide co-actuation map (-log10 q_CMH per pair along a concatenated
      genome coordinate built from the .fai), vetted significant pairs
      highlighted per group.

Vetting semantics: a significant pair (q < --alpha on the CMH null) is
EXCLUDED when the upstream engine's per-pair MAPQ verdict is "exclude"
(multi-mapping ambiguity, e.g. tandem-repeat arrays); excluded pairs are drawn
as open grey markers for contrast only and never enter conclusions. Statistical
definitions: modules/fiberseq/coactuation/README.md and the README.md written
next to the figures.

assert_no_text_overlaps is copied verbatim from
modules/cell_communication/bin/ccc_chain.py (ink-based layout gate).

Parameters
----------
base : pairs base dir holding {sample}/{sample}.coactuation_pairs.tsv per sample
groups : JSON dict {group label: [samples]}, exactly 2 groups, control first
fai : reference .fai (contig order and lengths define the fig2 x layout)
outdir : directory receiving figures, fig1c_nesting_counts.tsv and README.md

Usage:
    python coactuation_fig.py -b coactuation/ \\
        -g '{"youth": ["s1"], "aged": ["s2"]}' \\
        -r ref.fa.fai -o coactuation/figures -f png

    # with gene labels and contig aliases:
    python coactuation_fig.py -b coactuation/ -g '{"youth": ["s1"], "aged": ["s2"]}' \\
        -r ref.fa.fai -o out/figures -e gene_labels.tsv -c chrom_alias.tsv \\
        -G Mmul_T2T -f png -f pdf -l fig.log
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import setup_logger  # noqa: E402

logger = setup_logger("CoactuationFig", stream=sys.stdout)

PALETTE = ["#4C72B0", "#DD8452", "#55A868", "#C44E52",
           "#8172B3", "#937860", "#DA8BC3", "#8C8C8C"]
EXCL_COLOR = "#999999"
GREY_COLOR = "#c8c8c8"
DIAG_COLOR = "#666666"
SIG_COLOR = "#C44E52"
CHROM_GAP = 5_000_000
# firing-set structure classes in display order (engine codes -> display)
PATTERN_CODES = ["all_or_none", "nested", "partial"]
PATTERN_DISPLAY = {
    "all_or_none": "all-or-none (identical firing sets)",
    "nested": "nested (one set contained)",
    "partial": "partial overlap",
}
PATTERN_TICKS = ["all-or-none\n(identical sets)", "nested\n(one contained)",
                 "partial\noverlap"]
REQUIRED_PAIR_COLS = ["chrom", "start1", "q_mh", "actual", "expected",
                      "n_fire_u1", "n_fire_u2", "n_both", "firing_pattern",
                      "mapq_verdict"]


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    p = argparse.ArgumentParser(
        description="Comparison figures for co-actuation pairs (MAPQ-vetted).")
    p.add_argument("-b", "--base", required=True,
                   help="pairs base dir: {sample}/{sample}.coactuation_pairs.tsv")
    p.add_argument("-g", "--groups", required=True,
                   help='JSON dict {group label: [samples]}, 2 groups, control first')
    p.add_argument("-r", "--fai", required=True,
                   help="reference .fai (contig order/lengths for fig2 layout)")
    p.add_argument("-o", "--outdir", required=True,
                   help="output directory for figures and tables")
    p.add_argument("-a", "--alpha", type=float, default=0.05,
                   help="significance threshold on q_CMH (default 0.05)")
    p.add_argument("-f", "--format", action="append", dest="formats", default=None,
                   help="figure format, repeatable (default png)")
    p.add_argument("-d", "--dpi", type=int, default=300,
                   help="figure resolution (default 300)")
    p.add_argument("-m", "--max-scatter", type=int, default=40000,
                   help="background pairs sampled per scatter panel (default 40000)")
    p.add_argument("-s", "--seed", type=int, default=0,
                   help="random seed for background sampling (default 0)")
    p.add_argument("-e", "--gene-labels", default=None,
                   help="optional TSV chrom/pos/label: manual gene annotations "
                        "for fig2 (overrides --gtf auto-derivation)")
    p.add_argument("-t", "--gtf", default=None,
                   help="optional GTF: auto-label fig2 with each hotspot "
                        "cluster's nearest protein-coding gene")
    p.add_argument("-F", "--label-flank", type=int, default=10000,
                   help="max distance from label anchor/gene to its target "
                        "feature (default 10000)")
    p.add_argument("-c", "--chrom-alias", default=None,
                   help="optional TSV contig/alias: tick label names for fig2")
    p.add_argument("-G", "--genome-label", default="",
                   help="assembly name shown in the fig2 x label, e.g. Mmul_T2T")
    p.add_argument("-l", "--log", default=None, help="log file (also logs to stdout)")
    p.add_argument("-n", "--dry-run", action="store_true",
                   help="only log the planned outputs")
    return p.parse_args(argv)


def load_pairs(base: Path, sample: str) -> pd.DataFrame:
    """Load one sample's pair table, validating the consumed columns."""
    path = base / sample / f"{sample}.coactuation_pairs.tsv"
    if not path.is_file():
        raise ValueError(f"missing pairs table {path} — run the "
                         f"fiberseq_coactuation_run rule first")
    df = pd.read_csv(path, sep="\t")
    missing = [c for c in REQUIRED_PAIR_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"{path} lacks required column(s) {missing}")
    return df


def split_significant(df: pd.DataFrame, alpha: float
                      ) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Split significant pairs into MAPQ-vetted and MAPQ-excluded sets."""
    sig = df[df["q_mh"] < alpha].copy()
    excluded = sig[sig["mapq_verdict"].astype(str) == "exclude"]
    vetted = sig[sig["mapq_verdict"].astype(str) != "exclude"]
    return vetted, excluded


def load_groups(base: Path, groups: Dict[str, List[str]], alpha: float) -> List[dict]:
    """Per-group frames in dict order (control first), pooled over member samples."""
    out = []
    for label, samples in groups.items():
        per_sample = []
        for s in samples:
            df = load_pairs(base, s)
            vetted, excluded = split_significant(df, alpha)
            per_sample.append({"sample": s, "pairs": df, "vetted": vetted,
                               "excluded": excluded})
        pairs = pd.concat([p["pairs"] for p in per_sample], ignore_index=True)
        vetted, excluded = split_significant(pairs, alpha)
        out.append({"label": label, "samples": list(samples), "pairs": pairs,
                    "vetted": vetted, "excluded": excluded,
                    "per_sample": per_sample})
    return out


def read_chrom_alias(path: Optional[str]) -> Dict[str, str]:
    """Read the contig -> display alias TSV (2 columns, '#' comments skipped)."""
    alias: Dict[str, str] = {}
    if not path:
        return alias
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1]:
                alias[parts[0]] = parts[1]
    return alias


def read_gene_labels(path: Optional[str]) -> List[Tuple[str, int, str]]:
    """Read the optional gene label TSV (columns chrom/pos/label)."""
    labels: List[Tuple[str, int, str]] = []
    if not path:
        return labels
    df = pd.read_csv(path, sep="\t")
    missing = [c for c in ("chrom", "pos", "label") if c not in df.columns]
    if missing:
        raise ValueError(f"{path} lacks required column(s) {missing} "
                         f"(expected header chrom/pos/label)")
    for _, r in df.iterrows():
        labels.append((str(r["chrom"]), int(r["pos"]), str(r["label"])))
    return labels


def chrom_layout(fai_path: str, alias: Dict[str, str]
                 ) -> Tuple[Dict[str, int], Dict[str, int], List[str], Dict[str, str]]:
    """Concatenated genome layout from the .fai (file order, CHROM_GAP gaps).

    Returns (offsets, lengths, contig order, display labels).
    """
    lengths: Dict[str, int] = {}
    order: List[str] = []
    with open(fai_path) as fh:
        for line in fh:
            parts = line.split("\t")
            order.append(parts[0])
            lengths[parts[0]] = int(parts[1])
    offsets: Dict[str, int] = {}
    run = 0
    for c in order:
        offsets[c] = run
        run += lengths[c] + CHROM_GAP
    labels = {c: alias.get(c, c) for c in order}
    return offsets, lengths, order, labels


def nesting_counts(groups_data: List[dict]) -> pd.DataFrame:
    """Per-sample counts of the firing-set structure classes of vetted pairs."""
    rows = []
    for g in groups_data:
        for ps in g["per_sample"]:
            counts = ps["vetted"]["firing_pattern"].value_counts()
            for code in PATTERN_CODES:
                rows.append({"sample": ps["sample"],
                             "pattern": PATTERN_DISPLAY[code],
                             "n_pairs": int(counts.get(code, 0))})
    return pd.DataFrame(rows)


def load_protein_coding_genes(gtf: str) -> Dict[str, List[Tuple[int, int, str]]]:
    """Protein-coding gene spans from a GTF (gene features only)."""
    genes: Dict[str, List[Tuple[int, int, str]]] = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = {}
            for kv in f[8].rstrip(";").split(";"):
                kv = kv.strip()
                if " " in kv:
                    k, v = kv.split(" ", 1)
                    attrs[k] = v.strip('"')
            if attrs.get("gene_biotype", attrs.get("gene_type", "")) \
                    != "protein_coding":
                continue
            name = attrs.get("gene_name") or attrs.get("gene") \
                or attrs.get("gene_id") or ""
            genes.setdefault(f[0], []).append((int(f[3]), int(f[4]), name))
    return genes


def derive_cluster_labels(base: Path, groups_data: List[dict],
                          genes: Dict[str, List[Tuple[int, int, str]]],
                          flank: int) -> List[dict]:
    """Auto labels: nearest protein-coding gene per hotspot cluster.

    One label per hotspot cluster whose span has a protein-coding gene within
    flank bp; anchored at the cluster's most significant MAPQ-vetted pair.
    """
    labels = []
    for g in groups_data:
        for ps in g["per_sample"]:
            sample = ps["sample"]
            hs_path = base / sample / f"{sample}.coactuation_hotspots.tsv"
            if not hs_path.is_file():
                raise ValueError(f"missing hotspots table {hs_path} — run the "
                                 f"fiberseq_coactuation_run rule first")
            hs = pd.read_csv(hs_path, sep="\t")
            vetted = ps["vetted"]
            for _, h in hs.iterrows():
                members = set(str(h["units"]).split(","))
                sub = vetted[(vetted["unit1"].astype(str).isin(members))
                             & (vetted["unit2"].astype(str).isin(members))]
                if not len(sub):
                    sub = vetted[(vetted["chrom"] == h["chrom"])
                                 & (vetted["start1"] >= h["min_start"] - flank)
                                 & (vetted["start1"] <= h["max_end"] + flank)]
                if not len(sub):
                    continue
                best, best_d = None, None
                for gs, ge, name in genes.get(h["chrom"], []):
                    d = max(0, max(h["min_start"], gs) - min(h["max_end"], ge))
                    if d <= flank and (best_d is None or d < best_d):
                        best, best_d = name, d
                if not best:
                    continue
                rep = sub.sort_values(["q_mh", "start1"]).iloc[0]
                labels.append({"chrom": h["chrom"], "pos": int(rep["start1"]),
                               "label": best, "q": float(rep["q_mh"])})
    return labels


def _text_artists(prefix: str, ax, ticks: bool = True) -> List[Tuple[str, object]]:
    """Named text/legend artists of one axes for the ink layout gate."""
    items: List[Tuple[str, object]] = []
    if ax.get_title():
        items.append((f"{prefix}.title", ax.title))
    if ax.get_xlabel():
        items.append((f"{prefix}.xlabel", ax.xaxis.label))
    if ax.get_ylabel():
        items.append((f"{prefix}.ylabel", ax.yaxis.label))
    leg = ax.get_legend()
    if leg is not None:
        items.append((f"{prefix}.legend", leg))
    for i, t in enumerate(ax.texts):
        items.append((f"{prefix}.annot{i}", t))
    if ticks:
        for i, t in enumerate(ax.get_xticklabels()):
            if t.get_text():
                items.append((f"{prefix}.xtick{i}", t))
        for i, t in enumerate(ax.get_yticklabels()):
            if t.get_text():
                items.append((f"{prefix}.ytick{i}", t))
    return items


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


def fig1(groups_data: List[dict], outdir: Path, formats: List[str], dpi: int,
         max_scatter: int, seed: int) -> None:
    """Scatter panels per group + firing-set structure bars of vetted pairs."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ng = len(groups_data)
    width = 0.7 / ng
    fig = plt.figure(figsize=(4 * (ng + 1), 4))
    gs = fig.add_gridspec(1, ng + 1, width_ratios=[1] * ng + [1.1], wspace=0.32)
    fig.subplots_adjust(bottom=0.22, top=0.88)
    named: List[Tuple[str, object]] = []
    for k, g in enumerate(groups_data):
        ax = fig.add_subplot(gs[0, k])
        pairs = g["pairs"]
        sub = pairs.sample(min(max_scatter, len(pairs)), random_state=seed)
        ax.scatter(sub["expected"], sub["actual"], s=1.2, color=GREY_COLOR,
                   alpha=0.5, rasterized=True, label="all tested pairs")
        ax.scatter(g["vetted"]["expected"], g["vetted"]["actual"], s=12,
                   color=SIG_COLOR, label="significant (MAPQ-vetted)", zorder=3)
        if len(g["excluded"]):
            ax.scatter(g["excluded"]["expected"], g["excluded"]["actual"], s=12,
                       facecolors="none", edgecolors=EXCL_COLOR,
                       label="excluded (multi-mapping)", zorder=3)
        ax.plot([0, 1], [0, 1], ls="--", lw=0.8, color=DIAG_COLOR)
        ax.set_xlabel("expected co-fire fraction (independence)")
        ax.set_ylabel("observed co-fire fraction")
        ax.set_title(f"({chr(97 + k)}) {g['label']}")
        ax.legend(fontsize=7, loc="upper left", frameon=False)
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        named += _text_artists(f"fig1.panel{k}", ax)

    ax = fig.add_subplot(gs[0, ng])
    for k, g in enumerate(groups_data):
        counts = g["vetted"]["firing_pattern"].value_counts()
        vals = [int(counts.get(code, 0)) for code in PATTERN_CODES]
        xoff = (k - (ng - 1) / 2) * width
        ax.bar(np.arange(3) + xoff, vals, width, label=g["label"],
               color=PALETTE[k % len(PALETTE)])
        for i, v in enumerate(vals):
            ax.text(i + xoff, v + 0.5, str(v), ha="center", fontsize=8)
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels(PATTERN_TICKS, fontsize=8)
    ax.set_ylabel("significant pairs (MAPQ-vetted)")
    ax.set_title(f"({chr(97 + ng)}) firing-set structure of significant pairs")
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    named += _text_artists("fig1.bars", ax)
    assert_no_text_overlaps(fig, named)
    for fmt in formats:
        fig.savefig(outdir / f"fig1_coactuation_structure.{fmt}",
                    dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def _place_annotations(ax, pts: List[dict], fig) -> Tuple[int, int]:
    """Significance-ordered, collision-dodged text placement for fig2 labels.

    Candidate vertical offsets (points) are tried in order; a label whose
    ladder is exhausted is DROPPED (most significant labels place first).
    Returns (n_placed, n_dropped).
    """
    renderer = fig.canvas.get_renderer()
    placed = []
    names = set()
    ladder = [0, 7, 14, 21, 28, 35, 42, 49]
    n_dropped = 0
    for p in pts:
        if p["name"] in names:
            n_dropped += 1
            continue
        for dy in ladder:
            t = ax.annotate(p["name"], (p["x"], p["y"]),
                            textcoords="offset points",
                            xytext=(0, dy), ha="center", fontsize=7.5)
            bbox = t.get_window_extent(renderer=renderer)
            clash = any(bbox.overlaps(q) for q in placed)
            if not clash:
                placed.append(bbox)
                names.add(p["name"])
                break
            t.remove()
        else:
            n_dropped += 1
    return len(placed), n_dropped


def _label_points(labels: List[dict], groups_data: List[dict],
                  offsets: Dict[str, int], flank: int) -> List[dict]:
    """Resolve label anchors to drawn points on the fig2 map.

    Each anchor attaches to its closest MAPQ-vetted pair within flank bp;
    results are ordered by significance (q ascending) for placement priority.
    """
    vetted = pd.concat([g["vetted"] for g in groups_data], ignore_index=True)
    pts = []
    for rec in labels:
        chrom, pos = rec["chrom"], rec["pos"]
        hit = vetted[(vetted["chrom"] == chrom)
                     & (abs(vetted["start1"] - pos) <= flank)]
        if not len(hit):
            continue
        hit = hit.assign(_d=(hit["start1"] - pos).abs())
        row = hit.sort_values(["_d", "q_mh"]).iloc[0]
        pts.append({"x": float(row["start1"] + offsets[chrom]),
                    "y": float(-np.log10(max(row["q_mh"], 1e-300))),
                    "name": rec["label"], "q": float(row["q_mh"])})
    pts.sort(key=lambda p: (p["q"], p["x"]))
    return pts


def fig2(groups_data: List[dict], layout, labels, label_flank: int,
         outdir: Path, formats: List[str], dpi: int, alpha: float,
         genome_label: str) -> Tuple[int, int]:
    """Genome-wide co-actuation map along the concatenated genome coordinate.

    Returns (n_labels_placed, n_labels_dropped).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    offsets, lengths, order, disp = layout
    fig, ax = plt.subplots(figsize=(12, 4.6))
    fig.subplots_adjust(top=0.78, bottom=0.24, left=0.07, right=0.98)
    named: List[Tuple[str, object]] = []
    for k, g in enumerate(groups_data):
        pairs = g["pairs"]
        bad = sorted(set(pairs["chrom"]) - set(offsets))
        if bad:
            raise ValueError(f"pair chrom(s) {bad} absent from the .fai")
        xs = pairs["start1"] + pairs["chrom"].map(offsets)
        ax.scatter(xs, -np.log10(np.clip(pairs["q_mh"].to_numpy(), 1e-300, 1)),
                   s=1.5, color="#d0d0d0", alpha=0.6, rasterized=True,
                   label="tested pairs" if k == 0 else None)
        vx = g["vetted"]["start1"] + g["vetted"]["chrom"].map(offsets)
        vy = -np.log10(np.clip(g["vetted"]["q_mh"].to_numpy(), 1e-300, 1))
        ax.scatter(vx, vy, s=18, color=PALETTE[k % len(PALETTE)], zorder=3,
                   edgecolors="white", linewidths=0.4,
                   label=f"{g['label']}: significant (MAPQ-vetted)")
        ex = g["excluded"]["start1"] + g["excluded"]["chrom"].map(offsets)
        ey = -np.log10(np.clip(g["excluded"]["q_mh"].to_numpy(), 1e-300, 1))
        ax.scatter(ex, ey, s=22, facecolors="none", edgecolors=EXCL_COLOR,
                   zorder=3,
                   label="excluded (multi-mapping)" if k == 0 else None)

    pts = _label_points(labels, groups_data, offsets, label_flank)
    fig.canvas.draw()
    n_placed, n_dropped = _place_annotations(ax, pts, fig)

    ax.axhline(-np.log10(alpha), ls="--", lw=0.8, color=DIAG_COLOR)
    ax.set_ylabel(r"$-\log_{10}$ (q, CMH test)")
    tick_pos = [offsets[c] + lengths[c] // 2 for c in order]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels([disp[c] for c in order], fontsize=7,
                       rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlabel(f"chromosome ({genome_label})" if genome_label
                  else "chromosome")
    ax.legend(fontsize=7, frameon=False, loc="lower center",
              bbox_to_anchor=(0.5, 1.0), ncol=4)
    named += _text_artists("fig2", ax)
    assert_no_text_overlaps(fig, named)
    for fmt in formats:
        fig.savefig(outdir / f"fig2_coactuation_map.{fmt}",
                    dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return n_placed, n_dropped


def write_readme(outdir: Path, groups_data: List[dict],
                 args: argparse.Namespace, groups: Dict[str, List[str]],
                 label_mode: str, n_placed: int, n_dropped: int) -> None:
    """Write the figure methods/definitions README next to the figures."""
    date = time.strftime("%Y-%m-%d %H:%M", time.localtime())
    fmts = ", ".join(args.formats)
    rows_md = "\n".join(
        f"| {g['label']} | {', '.join(g['samples'])} | {len(g['pairs'])} | "
        f"{len(g['vetted'])} | {len(g['excluded'])} |"
        for g in groups_data)
    pattern_rows = "\n".join(
        f"| {g['label']} | "
        + " | ".join(str(int((g['vetted']['firing_pattern'] == c).sum()))
                     for c in PATTERN_CODES) + " |"
        for g in groups_data)
    if label_mode == "auto":
        label_text = (f"自动派生 — 热点簇 ±{args.label_flank} bp 内最近蛋白编码"
                      f"基因,标注画在簇内最显著 MAPQ 通过显著对位置;按显著性"
                      f"优先放置,同名基因只标注最显著一处,画上 {n_placed} 个,"
                      f"拥挤或重复同名弃 {n_dropped} 个(弃者不影响数据)。")
    elif label_mode == "manual":
        label_text = (f"手动 gene-labels 表驱动;画上 {n_placed} 个,拥挤放不下弃 "
                      f"{n_dropped} 个。")
    else:
        label_text = "未启用(无 --gtf/--gene-labels 输入),图上无标注。"
    text = f"""# figures — 共激活比较图(口径文档)

自动生成({date});完整统计推导见模块 README
`modules/fiberseq/coactuation/README.md`。图只呈现 MAPQ 核查通过的显著结果,
不显著与核查不通过的位点不入图、不入结论(空心灰圈仅标出被排除位点供对照)。

## fig1_coactuation_structure
- 每组散点:x = 独立性预期共点火比例(n_fire_u1 x n_fire_u2 / n_covering^2),
  y = 实际共点火比例(n_both / n_covering)。灰点 = 全部被测配对(抽样
  {args.max_scatter} 显示),红点 = 显著配对(q_CMH < {args.alpha} 且 MAPQ 核查
  通过),空心灰圈 = 因多重比对排除;对角虚线 = 观测=预期(独立)。
- 柱状图:显著对的点火集合结构 all-or-none / nested / partial overlap
  (计数表 fig1c_nesting_counts.tsv)。

## fig2_coactuation_map
- 全基因组共激活图:x = 拼接基因组坐标(fai 顺序,间隔 {CHROM_GAP // 1000} kb),
  y = -log10(q_CMH)。灰点 = 全部被测配对;各组显著且 MAPQ 通过的配对用组色;
  空心灰圈 = 显著但因多重比对排除。虚线 = q = {args.alpha}。
- 标注基因:{label_text}

## 组别与数据量
| 组 | 样本 | 受检对 | 显著(MAPQ 通过) | 排除 |
|---|---|---|---|---|
{rows_md}

显著对点火集合结构(all-or-none / nested / partial):
| 组 | all-or-none | nested | partial |
|---|---|---|---|
{pattern_rows}

## 名词与统计口径
- covering 纤维 = 有 msp 或 nuc 记录覆盖两单元的单分子;点火(fire)= 该分子
  有 FIRE 记录与单元重叠(与 coactuation 引擎口径一致)。
- 检验:Cochran-Mantel-Haenszel 有符号 z(按每纤维全局点火数 6 档分层,
  校正纤维活性混杂);q = BH 校正(主口径 q_mh)。假设分层内纤维可交换;
  检验离散、整体保守,显著对须 diff 与 q 并列解读。
- MAPQ 核查:上游引擎对显著对取跨单元 reads MAPQ 中位数,verdict = exclude
  者判为多重比对歧义、排除;被剔对保留展示但不入结论。

## 参数
| 参数 | 值 |
|---|---|
| alpha | {args.alpha} |
| formats | {fmts} |
| dpi | {args.dpi} |
| max_scatter / seed | {args.max_scatter} / {args.seed} |
| label_flank | {args.label_flank} |
| fai | {args.fai} |
| gene_labels | {args.gene_labels or "无(手动标注覆盖开关)"} |
| gtf | {args.gtf or "无(自动标注源)"} |
| chrom_alias | {args.chrom_alias or "无"} |
| groups | {json.dumps(groups, ensure_ascii=False)} |

## 口径注
统计不显著结果不入图、不入结论;灰点与空心点仅为背景对照。共现不等于因果:
显著对只说明两单元状态在同一分子上联动,不能指认调控方向或区分直接互作与
共同上游因子。
"""
    (outdir / "README.md").write_text(text)


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("CoactuationFig", log_file=args.log,
                              stream=sys.stdout)
    formats = args.formats or ["png"]
    args.formats = formats
    try:
        groups = json.loads(args.groups)
        if not isinstance(groups, dict) or len(groups) != 2 \
                or not all(isinstance(v, list) and v for v in groups.values()):
            raise ValueError("--groups must be a JSON dict of exactly 2 "
                             "non-empty {label: [samples]} groups (control "
                             "first, experimental second)")
        outdir = Path(args.outdir)
        planned = [outdir / f"fig1_coactuation_structure.{f}" for f in formats]
        planned += [outdir / f"fig2_coactuation_map.{f}" for f in formats]
        planned += [outdir / "fig1c_nesting_counts.tsv", outdir / "README.md"]
        if args.dry_run:
            for p in planned:
                logger.info(f"planned output: {p}")
            return 0
        outdir.mkdir(parents=True, exist_ok=True)
        groups_data = load_groups(Path(args.base), groups, args.alpha)
        counts = nesting_counts(groups_data)
        counts.to_csv(outdir / "fig1c_nesting_counts.tsv", sep="\t", index=False)
        layout = chrom_layout(args.fai, read_chrom_alias(args.chrom_alias))
        if args.gene_labels:
            labels = [{"chrom": c, "pos": p, "label": l, "q": 0.0}
                      for c, p, l in read_gene_labels(args.gene_labels)]
            label_mode = "manual"
        elif args.gtf:
            genes = load_protein_coding_genes(args.gtf)
            labels = derive_cluster_labels(Path(args.base), groups_data, genes,
                                           args.label_flank)
            label_mode = "auto"
        else:
            labels = []
            label_mode = "none"
        fig1(groups_data, outdir, formats, args.dpi, args.max_scatter, args.seed)
        n_placed, n_dropped = fig2(groups_data, layout, labels,
                                   args.label_flank, outdir, formats,
                                   args.dpi, args.alpha, args.genome_label)
        write_readme(outdir, groups_data, args, groups, label_mode,
                     n_placed, n_dropped)
        logger.info(f"figures written to {outdir} "
                    f"({len(planned)} files)")
        return 0
    except Exception as e:
        logger.error(f"Error occurred during coactuation figures: {e}")
        raise RuntimeError(f"Error occurred during coactuation figures: {e}, "
                           f"you can check the log file {args.log} for more "
                           f"details.")


if __name__ == "__main__":
    sys.exit(main())
