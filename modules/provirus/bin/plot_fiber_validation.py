#!/usr/bin/env python3
"""Summary figure for provirus fiber-seq validation (loci on x-axis).

Panel A: per-locus x per-sample median aligned coverage of the provirus
span (color) with n_complete/n_spanning molecule counts.
Panel B: per-molecule aligned coverage (y) for every locus (x).
"""
import argparse
import json
import logging
import random
from collections import defaultdict
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

SAMPLE_PALETTE = ["#2c5f8a", "#e07b39", "#2c7a4b", "#8172b3", "#c25b4e",
                  "#64b5cd", "#ccb974", "#937860"]


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("plot_fiber_validation")


def flatten_multi(values: List[str]) -> List[str]:
    """Normalize repeatable/comma-joined CLI values into a flat list."""
    out: List[str] = []
    for v in values:
        out.extend(x.strip() for x in v.split(",") if x.strip())
    return out


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a TSV into a list of row dicts."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def collect_text_artists(fig: Figure,
                         axes_list: List[Axes]) -> List[Tuple[str, Any, Any]]:
    """Collect visible text artists from axes and figure for overlap probing."""
    artists: List[Tuple[str, Any, Any]] = []
    for ax in axes_list:
        for t in ax.texts:
            artists.append(("ax.text", t, ax))
        xlo, xhi = sorted(ax.get_xlim())
        ylo, yhi = sorted(ax.get_ylim())
        for pos, t in zip(ax.get_xticks(), ax.get_xticklabels()):
            if t.get_visible() and xlo <= pos <= xhi:
                artists.append(("xtick", t, ax))
        for pos, t in zip(ax.get_yticks(), ax.get_yticklabels()):
            if t.get_visible() and ylo <= pos <= yhi:
                artists.append(("ytick", t, ax))
        if ax.xaxis.label.get_text():
            artists.append(("xlabel", ax.xaxis.label, ax))
        if ax.yaxis.label.get_text():
            artists.append(("ylabel", ax.yaxis.label, ax))
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts():
                artists.append(("legend", t, ax))
    for t in fig.texts:
        artists.append(("fig.text", t, None))
    return artists


def get_bbox(artist: Any) -> Optional[Any]:
    """Return the window extent of a text artist, or None on failure."""
    try:
        if isinstance(artist, mtext.Annotation):
            return mtext.Text.get_window_extent(artist)
        return artist.get_window_extent()
    except Exception:
        return None


def probe_overlaps(fig: Figure,
                   axes_list: List[Axes]) -> List[Tuple[str, str, str, str]]:
    """Find pairs of text artists whose bounding boxes overlap."""
    artists = collect_text_artists(fig, axes_list)
    boxes: List[Tuple[str, Any, Any]] = []
    for kind, art, ax in artists:
        bb = get_bbox(art)
        if bb is None:
            continue
        if not all(v == v and abs(v) != float("inf")
                   for v in [bb.x0, bb.y0, bb.x1, bb.y1]):
            continue
        boxes.append((kind, art, bb))
    out: List[Tuple[str, str, str, str]] = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            k1, a1, b1 = boxes[i]
            k2, a2, b2 = boxes[j]
            if a1 is a2 or (k1 == "legend" and k2 == "legend"):
                continue
            if b1.overlaps(b2):
                out.append((k1, a1.get_text(), k2, a2.get_text()))
    return out


def probe_off_canvas(fig: Figure, axes_list: List[Axes],
                     inset: int = 3) -> List[Tuple[str, str]]:
    """Find text artists whose bounding boxes fall outside the figure canvas."""
    fig_bb = fig.get_window_extent()
    out: List[Tuple[str, str]] = []
    for kind, art, ax in collect_text_artists(fig, axes_list):
        bb = get_bbox(art)
        if bb is None:
            continue
        if not all(v == v and abs(v) != float("inf")
                   for v in [bb.x0, bb.y0, bb.x1, bb.y1]):
            continue
        if (bb.x0 < fig_bb.x0 + inset or bb.y0 < fig_bb.y0 + inset or
                bb.x1 > fig_bb.x1 - inset or bb.y1 > fig_bb.y1 - inset):
            out.append((kind, art.get_text()))
    return out


def draw_panel_a(ax: Axes, loci_order: List[str],
                 by_key: Dict[Tuple[str, str], Dict[str, str]],
                 samples: List[str],
                 sample_labels: Dict[str, str]) -> None:
    """Draw the coverage matrix panel (loci on x, samples on y)."""
    n = len(loci_order)
    n_samples = len(samples)
    cell_w, cell_h = 0.86, 0.8
    for i, lid in enumerate(loci_order):
        for j, s in enumerate(samples):
            r = by_key.get((lid, s))
            y = n_samples - 1 - j
            if r is None or r["median_cov_frac"] == "NA":
                ax.add_patch(Rectangle((i - cell_w / 2, y - cell_h / 2),
                                       cell_w, cell_h, facecolor="#f0f0f0",
                                       edgecolor="#cccccc", lw=0.5))
                ax.text(i, y, "no cov", ha="center", va="center",
                        fontsize=7, color="#555555")
                continue
            cov = float(r["median_cov_frac"])
            if cov >= 0.99:
                col = "#2c5f8a"
            elif cov >= 0.94:
                col = "#a8c0d6"
            else:
                col = "#e8b04b"
            ax.add_patch(Rectangle((i - cell_w / 2, y - cell_h / 2),
                                   cell_w, cell_h, facecolor=col,
                                   edgecolor="#888888", lw=0.5))
            ax.text(i, y, f"{r['n_complete_span']}/{r['n_spanning']}",
                    ha="center", va="center", fontsize=8.5,
                    color="white" if cov >= 0.99 else "#222222")
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(-0.55, n_samples - 0.45)
    ax.set_yticks(list(range(n_samples - 1, -1, -1)))
    ax.set_yticklabels([sample_labels[s] for s in samples], fontsize=9)
    ax.set_xticks([])
    ax.text(0.0, 1.03, "A", transform=ax.transAxes, fontsize=14,
            fontweight="bold", va="bottom", ha="left")
    handles = [Rectangle((0, 0), 1, 1, facecolor="#2c5f8a"),
               Rectangle((0, 0), 1, 1, facecolor="#a8c0d6"),
               Rectangle((0, 0), 1, 1, facecolor="#e8b04b")]
    ax.legend(handles, ["median coverage >= 0.99",
                        "0.94-0.99 (~300 bp internal gap)",
                        "heterozygous / partial"],
              loc="lower center", fontsize=8, frameon=False,
              handlelength=1.2, handleheight=0.8,
              bbox_to_anchor=(0.5, 1.02), ncol=3,
              title="cell: full-length molecules / spanning molecules "
                    "(full-length = coverage >= 0.95, gap <= 50 bp)\n"
                    "color: median per-molecule coverage of the span",
              title_fontsize=8)
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(False)


def draw_panel_b(ax: Axes, loci_order: List[str],
                 mols: List[Dict[str, str]], samples: List[str],
                 sample_colors: Dict[str, str], names: Dict[str, str],
                 annotations: Dict[str, str], int_family: str) -> None:
    """Draw the per-molecule coverage scatter panel (loci on x)."""
    n = len(loci_order)
    rng_y: Dict[str, List[Tuple[float, str]]] = defaultdict(list)
    for r in mols:
        rng_y[r["locus_id"]].append((float(r["cov_frac"]), r["sample"]))
    rng = random.Random(42)
    for i, lid in enumerate(loci_order):
        for cov, s in rng_y.get(lid, []):
            ax.scatter(i + rng.uniform(-0.28, 0.28), cov, s=16,
                       color=sample_colors[s], alpha=0.55, edgecolors="none")
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(-0.04, 1.34)
    ax.axhline(0.95, color="#888888", lw=0.7, ls="--")
    for lid, text in annotations.items():
        if lid not in loci_order:
            continue
        x = loci_order.index(lid)
        ax.annotate(text, xy=(x, 0.31), xytext=(x, 0.62),
                    fontsize=8, ha="center", color="#333333",
                    arrowprops=dict(arrowstyle="-|>", color="#555555", lw=0.7))
    ax.set_xticks(range(n))
    ax.set_xticklabels([names.get(l, l) for l in loci_order],
                       fontsize=8, rotation=90, ha="center")
    ax.set_ylabel("Per-molecule coverage of the provirus span\n"
                  "(1.0 = alignments cover the whole span)", fontsize=10)
    ax.set_xlabel(f"{int_family} candidate locus", fontsize=11)
    ax.text(0.0, 1.02, "B", transform=ax.transAxes, fontsize=14,
            fontweight="bold", va="bottom", ha="left")
    handles = [plt.Line2D([], [], marker="o", linestyle="",
                          color=sample_colors[s], markersize=5, label=s)
               for s in samples]
    handles.append(plt.Line2D([], [], color="#888888", lw=0.7, ls="--",
                              label="0.95 full-length threshold"))
    ax.legend(handles=handles, loc="upper right", fontsize=8.5,
              frameon=False, handlelength=1.4, ncol=3,
              bbox_to_anchor=(1.0, 1.0))
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def save_figure(fig: Figure, out_prefix: str, formats: List[str],
                dpi: int) -> None:
    """Save the figure in every requested format."""
    for fmt in formats:
        path = f"{out_prefix}.{fmt}"
        fig.savefig(path, dpi=dpi)
        logging.getLogger("plot_fiber_validation").info(f"Saved {path}")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Summary figure for provirus fiber-seq validation.")
    parser.add_argument("--reads-tsv", required=True,
                        help="Per-locus x per-sample metrics TSV.")
    parser.add_argument("--molecules-tsv", required=True,
                        help="Per-molecule spanning metrics TSV.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output figure path prefix (without extension).")
    parser.add_argument("--int-family", default="HERVK-int",
                        help="Internal family gene_id for axis labels.")
    parser.add_argument("--names-tsv", default=None,
                        help="Optional locus_id -> label mapping TSV.")
    parser.add_argument("--sample-order", action="append", default=[],
                        help="Sample display order (comma-joined or repeatable).")
    parser.add_argument("--sample-label", default=None,
                        help="Optional JSON dict sample -> display label.")
    parser.add_argument("--annotate", default=None,
                        help="Optional JSON dict locus_id -> annotation text.")
    parser.add_argument("--format", action="append", dest="formats",
                        choices=VALID_FORMATS, default=None, metavar="FMT",
                        help="Image format (repeatable). Default: png.")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Output resolution (bitmap formats only).")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    formats = args.formats if args.formats else ["png"]
    rows = read_tsv(args.reads_tsv)
    loci_order: List[str] = []
    by_key: Dict[Tuple[str, str], Dict[str, str]] = {}
    for r in rows:
        if r["locus_id"] not in loci_order:
            loci_order.append(r["locus_id"])
        by_key[(r["locus_id"], r["sample"])] = r
    mols = read_tsv(args.molecules_tsv)
    names: Dict[str, str] = {}
    if args.names_tsv:
        for r in read_tsv(args.names_tsv):
            names[r["locus_id"]] = r["copy_id"]
    samples = flatten_multi(args.sample_order)
    if not samples:
        seen: List[str] = []
        for r in rows:
            if r["sample"] not in seen:
                seen.append(r["sample"])
        samples = seen
    sample_labels: Dict[str, str] = (json.loads(args.sample_label)
                                     if args.sample_label else {})
    for s in samples:
        sample_labels.setdefault(s, s)
    sample_colors = {s: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)]
                     for i, s in enumerate(samples)}
    annotations: Dict[str, str] = (json.loads(args.annotate)
                                   if args.annotate else {})
    fig, (ax_a, ax_b) = plt.subplots(
        2, 1, figsize=(14, 7.5),
        gridspec_kw={"height_ratios": [0.5, 1], "hspace": 0.14})
    draw_panel_a(ax_a, loci_order, by_key, samples, sample_labels)
    draw_panel_b(ax_b, loci_order, mols, samples, sample_colors,
                 names, annotations, args.int_family)
    fig.subplots_adjust(left=0.20, right=0.985, top=0.88, bottom=0.33)
    fig.canvas.draw()
    overlaps = probe_overlaps(fig, [ax_a, ax_b])
    off = probe_off_canvas(fig, [ax_a, ax_b])
    if overlaps or off:
        logger.info(f"OVERLAP: {overlaps[:10]}")
        logger.info(f"OFF-CANVAS: {off[:10]}")
    else:
        logger.info("PROBE CLEAN")
    save_figure(fig, args.out_prefix, formats, args.dpi)


if __name__ == "__main__":
    main()
