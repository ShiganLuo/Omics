#!/usr/bin/env python3
"""Real RepeatMasker element structure of the validated provirus loci.

One column per locus (TE copy labels on the x-axis, rotated); y = offset
within the locus span (kb). Every rmsk element overlapping the span is
drawn to scale: LTR, int segments, and insertions of other families.
For loci with a flanking LTR pair the outer LTRs are marked 5'/3' by
the TE strand of the largest int copy.
"""
import argparse
import csv
import logging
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

OTHER_COLOR = "#adadad"
BOX_W = 0.62


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("plot_element_structure")


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a TSV into a list of row dicts."""
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_attrs(s: str) -> Dict[str, str]:
    """Parse a GTF attribute string into a key/value dict."""
    out: Dict[str, str] = {}
    for part in s.strip().rstrip(";").split(";"):
        part = part.strip()
        if " " in part:
            k, v = part.split(" ", 1)
            out[k] = v.strip('"')
    return out


def load_elements(gtf: str, spans: Dict[str, Tuple[str, int, int, str]]
                  ) -> Dict[str, List[Dict[str, Any]]]:
    """Scan the rmsk GTF for elements overlapping each locus span.

    Returns locus_id -> list of element dicts with family, copy,
    offset_start, offset_end and strand, sorted by offset_start.
    """
    elems: Dict[str, List[Dict[str, Any]]] = {lid: [] for lid in spans}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            s, e = int(f[3]), int(f[4])
            # assign to the locus with the LARGEST overlap: adjacent solo
            # loci can share 1-2 bp of span overlap and a first-match
            # break starves one locus to an empty element list
            best_lid, best_ov = None, 0
            for lid, (lc, ls, le, _) in spans.items():
                if chrom != lc:
                    continue
                ov = min(e, le) - max(s, ls) + 1
                if ov > best_ov:
                    best_lid, best_ov = lid, ov
            if best_lid is not None:
                a = parse_attrs(f[8])
                ls, le = spans[best_lid][1], spans[best_lid][2]
                elems[best_lid].append({
                    "family": a.get("gene_id", "?"),
                    "copy": a.get("transcript_id", "?"),
                    "cls": a.get("class_id", "?"),
                    "start": max(s, ls) - ls, "end": min(e, le) - ls,
                    "strand": f[6]})
    for lid in elems:
        elems[lid].sort(key=lambda r: r["start"])
    return elems


def write_tsv(path: str, spans: Dict[str, Tuple[str, int, int, str]],
              elems: Dict[str, List[Dict[str, Any]]],
              names: Dict[str, str]) -> int:
    """Write the element table TSV; return total element count."""
    total = 0
    with open(path, "w") as fh:
        fh.write("locus_id\tlocus_label\tfamily\tte_copy_id\t"
                 "offset_start\toffset_end\tstrand\n")
        for lid in spans:
            for r in elems[lid]:
                fh.write(f"{lid}\t{names[lid]}\t{r['family']}\t{r['copy']}\t"
                         f"{r['start']}\t{r['end']}\t{r['strand']}\n")
                total += 1
    return total


def compute_locus_strand(spans: Dict[str, Tuple[str, int, int, str]],
                         elems: Dict[str, List[Dict[str, Any]]],
                         int_family: str) -> Dict[str, str]:
    """TE strand per locus = strand of the largest int copy's longest row."""
    locus_strand: Dict[str, str] = {}
    for lid in spans:
        ints = [r for r in elems[lid] if r["family"] == int_family]
        if ints:
            biggest = max(ints, key=lambda r: r["end"] - r["start"])
            locus_strand[lid] = biggest["strand"]
    return locus_strand


def collect_text(fig: Figure,
                 axes_list: List[Axes]) -> List[Tuple[str, Any, Any]]:
    """Collect visible text artists from axes and figure for overlap probing."""
    out: List[Tuple[str, Any, Any]] = []
    for ax in axes_list:
        out.extend(("ax.text", t, ax) for t in ax.texts if t.get_text())
        xlo, xhi = sorted(ax.get_xlim())
        ylo, yhi = sorted(ax.get_ylim())
        for tick in ax.xaxis.get_major_ticks():
            t, loc = tick.label1, tick.get_loc()
            if t.get_visible() and t.get_text() and xlo <= loc <= xhi:
                out.append(("xtick", t, ax))
        for tick in ax.yaxis.get_major_ticks():
            t, loc = tick.label1, tick.get_loc()
            if t.get_visible() and t.get_text() and ylo <= loc <= yhi:
                out.append(("ytick", t, ax))
        if ax.xaxis.label.get_text():
            out.append(("xlabel", ax.xaxis.label, ax))
        if ax.yaxis.label.get_text():
            out.append(("ylabel", ax.yaxis.label, ax))
        leg = ax.get_legend()
        if leg:
            out.extend(("legend", t, ax) for t in leg.get_texts())
    out.extend(("fig.text", t, None) for t in fig.texts if t.get_text())
    return out


def get_bbox(a: Any) -> Optional[Any]:
    """Return the window extent of a text artist, or None on failure."""
    try:
        if isinstance(a, mtext.Annotation):
            return mtext.Text.get_window_extent(a)
        return a.get_window_extent()
    except Exception:
        return None


def probe(fig: Figure,
          axes_list: List[Axes]) -> Tuple[List[Tuple[str, str, str, str]],
                                          List[Tuple[str, str]]]:
    """Find overlapping and off-canvas text artists."""
    boxes: List[Tuple[str, Any, Any]] = []
    for kind, art, ax in collect_text(fig, axes_list):
        bb = get_bbox(art)
        if bb is None:
            continue
        if not all(v == v and abs(v) != float("inf")
                   for v in [bb.x0, bb.y0, bb.x1, bb.y1]):
            continue
        boxes.append((kind, art, bb))
    ov: List[Tuple[str, str, str, str]] = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            k1, a1, b1 = boxes[i]
            k2, a2, b2 = boxes[j]
            if a1 is a2 or (k1 == "legend" and k2 == "legend"):
                continue
            if b1.overlaps(b2):
                ov.append((k1, a1.get_text(), k2, a2.get_text()))
    fig_bb = fig.get_window_extent()
    off = [(k, a.get_text()) for k, a, b in boxes
           if b.x0 < 3 or b.y0 < 3 or b.x1 > fig_bb.x1 - 3
           or b.y1 > fig_bb.y1 - 3]
    return ov, off


def draw_structure(ax: Axes, spans: Dict[str, Tuple[str, int, int, str]],
                   elems: Dict[str, List[Dict[str, Any]]],
                   names: Dict[str, str], locus_strand: Dict[str, str],
                   int_family: str) -> None:
    """Draw the per-locus element structure columns."""
    ltr_fams = {r["family"] for rows_ in elems.values() for r in rows_
                if r.get("cls", "") == "LTR" and r["family"] != int_family}
    family_color = {f: "#d9a066" for f in ltr_fams}
    family_color[int_family] = "#7f9db9"
    max_kb = max(le - ls for _, ls, le, _ in spans.values()) / 1000.0
    for i, lid in enumerate(sorted(spans)):
        _, ls, le, _ = spans[lid]
        ax.plot([i, i], [0, (le - ls) / 1000.0], color="#cccccc", lw=0.8,
                zorder=1)
        ax.add_patch(Rectangle((i - BOX_W / 2, 0), BOX_W, (le - ls) / 1000.0,
                               facecolor="#d9d9d9", edgecolor="none",
                               zorder=1.5))
        for r in elems[lid]:
            col = family_color.get(r["family"], OTHER_COLOR)
            elen = r["end"] - r["start"]
            ax.add_patch(Rectangle((i - BOX_W / 2, r["start"] / 1000.0),
                                   BOX_W, elen / 1000.0,
                                   facecolor=col,
                                   edgecolor="white" if elen >= 100 else "none",
                                   lw=0.4, zorder=2))
        ltr = [r for r in elems[lid] if r["family"] in ltr_fams]
        if len(ltr) >= 2 and spans[lid][3] == "near_complete":
            top, bottom = ltr[0], ltr[-1]
            order = ("5'", "3'") if locus_strand.get(lid, "+") == "+" else ("3'", "5'")
            for r, tag in ((top, order[0]), (bottom, order[1])):
                ymid = (r["start"] + r["end"]) / 2000.0
                ax.text(i, ymid, f"{tag}LTR", ha="center", va="center",
                        fontsize=6, color="white", rotation=90,
                        fontweight="bold", zorder=3)
    ax.set_xlim(-0.7, len(spans) - 0.3)
    ax.set_ylim(-0.4, max_kb + 0.4)
    ax.set_xticks(range(len(spans)))
    ax.set_xticklabels([names[l] for l in sorted(spans)],
                       fontsize=8, rotation=90, ha="center", va="top")
    ax.set_ylabel("Position within locus span (kb)", fontsize=10.5,
                  fontweight="normal")
    ax.set_xlabel(f"{int_family} provirus locus", fontsize=11,
                  fontweight="normal")
    ax.tick_params(axis="y", labelsize=9)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ltr_label = "other-family LTR-class element"
    handles = [Rectangle((0, 0), 1, 1, facecolor="#d9a066"),
               Rectangle((0, 0), 1, 1, facecolor=family_color[int_family]),
               Rectangle((0, 0), 1, 1, facecolor=OTHER_COLOR),
               Rectangle((0, 0), 1, 1, facecolor="#d9d9d9")]
    ax.legend(handles, [ltr_label, int_family, "Other repeat (insertion)",
                        "Unannotated spacer (no rmsk element)"],
              loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=4,
              fontsize=8.5, frameon=False, handlelength=1.2, handleheight=0.8)


def save_figure(fig: Figure, out_prefix: str, formats: List[str],
                dpi: int) -> None:
    """Save the figure in every requested format."""
    for fmt in formats:
        path = f"{out_prefix}.{fmt}"
        fig.savefig(path, dpi=dpi)
        logging.getLogger("plot_element_structure").info(f"Saved {path}")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Real RepeatMasker element structure of the validated provirus loci.")
    parser.add_argument("--loci-tsv", required=True,
                        help="Loci TSV written by load_loci.")
    parser.add_argument("--names-tsv", required=True,
                        help="locus_id -> label mapping TSV.")
    parser.add_argument("--rmsk-gtf", required=True,
                        help="RepeatMasker TE GTF.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output element table TSV.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output figure path prefix (without extension).")
    parser.add_argument("--int-family", default="HERVK-int",
                        help="Internal family gene_id for the color map.")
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
    loci = read_tsv(args.loci_tsv)
    names = {r["locus_id"]: r["copy_id"] for r in read_tsv(args.names_tsv)}
    spans = {r["locus_id"]: (r["chrom_mmul10"], int(r["span_start"]),
                            int(r["span_end"]), r["kind"]) for r in loci}
    elems = load_elements(args.rmsk_gtf, spans)
    if not all(elems[lid] for lid in spans):
        raise RuntimeError("every locus must have elements")
    total = write_tsv(args.out_tsv, spans, elems, names)
    logger.info(f"wrote {args.out_tsv} ({total} elements)")
    locus_strand = compute_locus_strand(spans, elems, args.int_family)
    fig, ax = plt.subplots(figsize=(14, 8.5))
    draw_structure(ax, spans, elems, names, locus_strand,
                   args.int_family)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.36)
    fig.canvas.draw()
    ov, off = probe(fig, [ax])
    logger.info("PROBE CLEAN" if not ov and not off
                else f"OVERLAP {ov[:6]} OFF {off[:6]}")
    save_figure(fig, args.out_prefix, formats, args.dpi)


if __name__ == "__main__":
    main()
