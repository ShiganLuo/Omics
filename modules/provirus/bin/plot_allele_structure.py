#!/usr/bin/env python3
"""Draw the read-assembled provirus structure figure of one locus.

One panel: the aligned blocks of every read-assembled allele along the full
provirus coordinate axis (5'LTR - int - 3'LTR), under a consensus gene
anatomy bar that carries the per-gene coverage range. Blank stretches are the
parts of the provirus that are absent from an allele.

Usage:
  plot_allele_structure.py --structure-tsv provirus_allele_structure.tsv
      --blocks-tsv provirus_allele_blocks.tsv
      --gene-map full_provirus.gene_map.tsv
      --out-prefix provirus_allele_structure [--locus-id L]
      [--title T] [--subtitle S] [--note N] [--block-label L]
      [--format png --format svg] [--dpi 300]
"""
import argparse
import csv
import logging
import os
import sys
import textwrap
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score_allele_structure import load_gene_map  # noqa: E402

GENES: List[Tuple[str, Optional[str]]] = [("5'LTR", None), ("gag", "ORF1"),
                                          ("pro", "ORF3"), ("pol", "ORF4"),
                                          ("env", "ORF5"), ("3'LTR", None)]
BLOCK_COLOR = "#2c5f8a"
LTR_COLOR = "#d9a066"
BACKBONE_COLOR = "#e2e2e2"
GENE_COLORS = ["#2c5f8a", "#5b8db8"]
PLOT_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                "jpeg", "pgf", "raw", "rgba")


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("plot_allele_structure")


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a TSV into a list of row dicts."""
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def annotated_bp(spans: Dict[str, Tuple[int, int]]) -> int:
    """Return the reference bases covered by at least one annotated span."""
    merged: List[List[int]] = []
    for start, end in sorted(spans.values()):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return sum(end - start for start, end in merged)


def allele_order(struct: List[Dict[str, str]]) -> List[str]:
    """Return the sample|contig keys of the alleles in first-seen order."""
    order: List[str] = []
    seen = set()
    for r in struct:
        key = f"{r['sample']}|{r['contig']}"
        if key not in seen:
            seen.add(key)
            order.append(key)
    return order


def block_x(b: Dict[str, str], total: int, ltr_len: int
            ) -> List[Tuple[float, float]]:
    """Absolute full-provirus intervals (0-based half-open) of one block."""
    if b["region"] == "int":
        return [(int(b["subject_start"]) - 1, int(b["subject_end"]))]
    lo, hi = (int(x) for x in b["ltr_local_span"].split("-"))
    side = b["ltr_side"] or b["region"]
    out = []
    for s in (["5'LTR", "3'LTR"] if side == "both" else [side]):
        off = 0 if s == "5'LTR" else total - ltr_len
        out.append((off + lo - 1, off + hi))
    return out


def anatomy_colors() -> Dict[str, str]:
    """Colours of the anatomy strip: tan LTRs, alternating blues."""
    out: Dict[str, str] = {}
    i = 0
    for name, block in GENES:
        if block is None:
            out[name] = LTR_COLOR
        else:
            out[name] = GENE_COLORS[i % 2]
            i += 1
    return out


def draw_track(ax: Axes, blocks: List[Dict[str, str]], order: List[str],
               total: int, ltr_len: int, spans: Dict[str, Tuple[int, int]],
               struct: List[Dict[str, str]], ltr_label: str) -> None:
    """Draw the anatomy bar and one aligned-block track per allele."""
    n = len(order)
    ax.set_xlim(0, total)
    ax.set_ylim(-0.65, n + 0.35)
    colors = anatomy_colors()

    # the reference is one continuous sequence; unannotated stretches stay
    # visible as a grey backbone under the annotated gene/LTR boxes
    ax.add_patch(Rectangle((0, n - 0.30), total, 0.16,
                           facecolor=BACKBONE_COLOR, edgecolor="none",
                           zorder=1))

    for i in range(n):
        y = n - 1 - i
        if i % 2 == 0:
            ax.add_patch(Rectangle((0, y - 0.5), total, 1.0,
                                   facecolor="#f6f6f6", edgecolor="none",
                                   zorder=0))

    for name, (s, e) in sorted(spans.items(), key=lambda kv: kv[1][0]):
        col = colors.get(name, "#888888")
        ax.add_patch(Rectangle((s, n - 0.30), e - s, 0.16, facecolor=col,
                               edgecolor="none", zorder=2))
        ax.text((s + e) / 2, n - 0.11, name, ha="center", va="bottom",
                fontsize=8.5,
                color="#8a5a2c" if name.endswith("LTR") else col)
        ax.axvline(s, color="#dcdcdc", lw=0.7, ls=(0, (3, 3)), zorder=1)
    ax.axvline(total, color="#dcdcdc", lw=0.7, ls=(0, (3, 3)), zorder=1)

    for i, key in enumerate(order):
        y = n - 1 - i
        sample, contig = key.split("|")
        for b in [b for b in blocks if b["sample"] == sample
                  and b["contig"] == contig]:
            for x0, x1 in block_x(b, total, ltr_len):
                ax.add_patch(Rectangle((x0, y - 0.21), x1 - x0, 0.42,
                                       facecolor=BLOCK_COLOR,
                                       edgecolor="none", zorder=3))
        srow = [r for r in struct if r["sample"] == sample
                and r["contig"] == contig and r["gene"] == "pol"][0]
        ax.text(total * 1.008, y,
                f"{int(srow['hsp_aln_len']):,} bp · {srow['hsp_pident']}% id",
                ha="left", va="center", fontsize=7.5, color="#555555")

    ax.set_yticks([n - 1 - i for i in range(n)])
    ax.set_yticklabels([k.replace("|", " / ") for k in order], fontsize=8,
                       color="#444444")
    ax.set_xlabel(f"full provirus coordinate (bp, 0-based; {ltr_label} "
                  f"1-{ltr_len:,} and {total - ltr_len + 1:,}-{total:,}, "
                  "int in between)", fontsize=9, color="#333333")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#aaaaaa")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=8.5, color="#aaaaaa")


def collect_text(fig: Figure, ax: Axes) -> List[Any]:
    """Collect visible text artists from one axes and the figure."""
    out: List[Any] = []
    for t in ax.texts:
        out.append(t)
    xlo, xhi = sorted(ax.get_xlim())
    ylo, yhi = sorted(ax.get_ylim())
    for pos, t in zip(ax.get_xticks(), ax.get_xticklabels()):
        if t.get_visible() and t.get_text() and xlo <= pos <= xhi:
            out.append(t)
    for pos, t in zip(ax.get_yticks(), ax.get_yticklabels()):
        if t.get_visible() and t.get_text() and ylo <= pos <= yhi:
            out.append(t)
    if ax.xaxis.label.get_text() and ax.xaxis.label.get_visible():
        out.append(ax.xaxis.label)
    if ax.yaxis.label.get_text() and ax.yaxis.label.get_visible():
        out.append(ax.yaxis.label)
    leg = ax.get_legend()
    if leg:
        out.extend(leg.get_texts())
        if leg.get_title().get_text():
            out.append(leg.get_title())
    for leg in fig.legends:
        out.extend(leg.get_texts())
        if leg.get_title().get_text():
            out.append(leg.get_title())
    out.extend(fig.texts)
    return out


def get_bbox(a: Any) -> Optional[Any]:
    """Return the window extent of a text artist, or None on failure."""
    try:
        return a.get_window_extent()
    except Exception:
        return None


def probe_text(fig: Figure, ax: Axes) -> str:
    """Report overlapping or off-canvas text artists of the drawn figure."""
    boxes = []
    seen = set()
    for t in collect_text(fig, ax):
        if id(t) in seen:
            continue
        seen.add(id(t))
        bb = get_bbox(t)
        if bb is not None:
            boxes.append((t, bb))
    ov = [(t1.get_text(), t2.get_text()) for i, (t1, b1) in enumerate(boxes)
          for t2, b2 in boxes[i + 1:]
          if t1 is not t2 and not (t1.get_text() == "" and t2.get_text() == "")
          and b1.overlaps(b2)]
    fig_bb = fig.get_window_extent()
    off = [t.get_text() for t, b in boxes
           if b.x0 < 2 or b.y0 < 2 or b.x1 > fig_bb.x1 - 2
           or b.y1 > fig_bb.y1 - 2]
    if not ov and not off:
        return "clean"
    return f"overlap {ov[:6]} off-canvas {off[:6]}"


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Draw the read-assembled provirus structure figure.")
    parser.add_argument("--structure-tsv", required=True,
                        help="Per-allele gene structure TSV "
                             "(score_allele_structure.py).")
    parser.add_argument("--blocks-tsv", required=True,
                        help="Per-allele aligned block TSV "
                             "(score_allele_structure.py).")
    parser.add_argument("--gene-map", required=True,
                        help="Full provirus gene map TSV with "
                             "'# key: value' metadata.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output prefix; files are <prefix>.<format>.")
    parser.add_argument("--locus-id", default="",
                        help="Locus id used in the default title.")
    parser.add_argument("--title", default="",
                        help="Figure title; default names the locus and the "
                             "provirus family.")
    parser.add_argument("--subtitle", default="",
                        help="Figure subtitle; default names the samples and "
                             "the reference composition.")
    parser.add_argument("--note", default="",
                        help="Figure footnote; default explains cov and the "
                             "blank stretches.")
    parser.add_argument("--block-label", default="aligned block (blastn)",
                        help="Legend label of the aligned blocks; name the "
                             "blast parameters here when they are not the "
                             "defaults.")
    parser.add_argument("--format", action="append", dest="formats",
                        default=None,
                        help="Output format, repeatable (default png; one of "
                             + ", ".join(PLOT_FORMATS) + ").")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Raster resolution; vector formats ignore it.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    formats = args.formats or ["png"]
    bad = [f for f in formats if f not in PLOT_FORMATS]
    if bad:
        raise SystemExit(f"unsupported format(s) {bad}; legal formats: "
                         + ", ".join(PLOT_FORMATS))

    spans_int, ltr_len, total = load_gene_map(args.gene_map)
    comments: Dict[str, str] = {}
    with open(args.gene_map) as fh:
        for line in fh:
            if line.startswith("#"):
                k, _, v = line[1:].partition(":")
                comments[k.strip()] = v.strip()
    spans = dict(spans_int)
    spans["5'LTR"] = (0, ltr_len)
    spans["3'LTR"] = (total - ltr_len, total)
    ltr_label = comments.get("ltr_label", "LTR")
    family_label = comments.get("family_label", "provirus")

    struct = read_tsv(args.structure_tsv)
    blocks = read_tsv(args.blocks_tsv)
    order = allele_order(struct)
    n = len(order)
    samples = sorted({k.split("|")[0] for k in order})

    cov_labels: Dict[str, str] = {}
    for gene in spans:
        vals = sorted({float(r["aligned_cov"]) for r in struct
                       if r["gene"] == gene})
        if not vals:
            continue
        cov_labels[gene] = (f"cov {vals[0]:.3f}" if len(vals) == 1
                            else f"cov {vals[0]:.3f}-{vals[-1]:.3f}")

    unannotated = total - annotated_bp(spans)
    show_backbone_legend = unannotated > max(50, 0.01 * total)

    fig = plt.figure(figsize=(12, 3.6 + 0.45 * n
                              + (0.5 if show_backbone_legend else 0.0)))
    ax_track = fig.add_subplot(111)
    draw_track(ax_track, blocks, order, total, ltr_len, spans, struct,
               ltr_label)
    if order:
        colors = anatomy_colors()
        handles = []
        labels = []
        for name, _ in sorted(spans.items(), key=lambda kv: kv[1][0]):
            cov = cov_labels.get(name)
            handles.append(Rectangle((0, 0), 1, 1,
                                     facecolor=colors.get(name, "#888888")))
            labels.append(f"{name} ({cov})" if cov else name)
        handles.append(Rectangle((0, 0), 1, 1, facecolor=BLOCK_COLOR))
        labels.append(args.block_label)
        if show_backbone_legend:
            handles.append(Rectangle((0, 0), 1, 1,
                                     facecolor=BACKBONE_COLOR))
            labels.append("outside gene-map spans")
        ncol = min(4, len(labels))
        nrow = -(-len(labels) // ncol)
        order_idx = [r * ncol + c for c in range(ncol) for r in range(nrow)
                     if r * ncol + c < len(labels)]
        fig.legend([handles[i] for i in order_idx],
                   [labels[i] for i in order_idx],
                   loc="lower center", fontsize=8.5, frameon=False,
                   ncol=ncol,
                   handlelength=1.2, handleheight=0.8,
                   columnspacing=1.5,
                   bbox_to_anchor=(0.5, 0.105 if show_backbone_legend
                                   else 0.085))
    else:
        ax_track.text(total * 0.5, 0.16, "no qualifying allele windows",
                      ha="center", va="center", fontsize=10, color="#555555")

    title = args.title or (
        f"{family_label} provirus structure at {args.locus_id} "
        f"(read-assembled alleles)" if args.locus_id else
        f"{family_label} provirus structure (read-assembled alleles)")
    if order:
        subtitle = args.subtitle or (
            f"alleles assembled from reads ({', '.join(samples)}); aligned to "
            f"the full {family_label} provirus {ltr_label} + int + {ltr_label} "
            f"({total:,} bp)")
    else:
        subtitle = args.subtitle or (
            "no read-assembled allele passed the full-length hit thresholds "
            "at this locus; reference anatomy shown for scale")
    note = args.note or (
        "cov = fraction of the reference gene covered by the alignment; "
        "blank stretches are the parts absent from the allele; gene spans "
        "follow the full-provirus gene map, so the grey backbone marks "
        "reference sequence outside those spans")

    fig.text(0.5, 0.965, title, ha="center", va="top", fontsize=13,
             fontweight="bold")
    step = 0.16 / fig.get_figheight()
    for k, line in enumerate(textwrap.wrap(subtitle, 120)[:3]):
        fig.text(0.5, 0.915 - step * k, line, ha="center", va="top",
                 fontsize=9, color="#333333")
    fig.text(0.5, 0.012, "\n".join(textwrap.wrap(note, 165)[:3]),
             ha="center", va="bottom", fontsize=7.5, color="#555555")
    fig.subplots_adjust(left=0.28, right=0.86, top=0.80,
                        bottom=0.30 if show_backbone_legend else 0.22)

    fig.canvas.draw()
    logger.info(f"text probe: {probe_text(fig, ax_track)}")

    for fmt in formats:
        path = f"{args.out_prefix}.{fmt}"
        fig.savefig(path, dpi=args.dpi)
        logger.info(f"saved {path}")


if __name__ == "__main__":
    main()
