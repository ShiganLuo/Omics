#!/usr/bin/env python3
"""Plot TE genomic position relative to genes (single panel).

Horizontal stacked bar of TE copies by position category, split by
sense/antisense relation to the host gene.
"""
import argparse
import logging
from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext

logger = logging.getLogger(__name__)

CAT_ORDER: List[str] = [
    "promoter_proximal", "five_prime_utr", "CDS", "three_prime_utr",
    "exon_other", "intron", "upstream_5kb", "downstream_5kb", "intergenic",
]
CAT_DISPLAY: Dict[str, str] = {
    "promoter_proximal": "Promoter-proximal",
    "five_prime_utr": "5' UTR",
    "CDS": "CDS",
    "three_prime_utr": "3' UTR",
    "exon_other": "Other exon",
    "intron": "Intron",
    "upstream_5kb": "Upstream 5 kb",
    "downstream_5kb": "Downstream 5 kb",
    "intergenic": "Intergenic",
}

SENSE_COLOR: str = "#2c5f8a"
ANTISENSE_COLOR: str = "#a8c0d6"
NO_GENE_COLOR: str = "#b9b9b9"

VALID_FORMATS: List[str] = [
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff",
    "jpg", "jpeg", "pgf", "raw", "rgba",
]


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a tab-separated table into a list of row dicts."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, vals)))
    return rows


def build_panel_data(
    summary: Sequence[Dict[str, str]],
    unit: str,
) -> Tuple[List[str], Dict[str, Dict[str, int]]]:
    """Build per-category counts for one unit from the summary table."""
    unit_summary = [r for r in summary if r["unit"] == unit]
    cat_data: Dict[str, Dict[str, int]] = {}
    for r in unit_summary:
        if r["primary_category"] == "TOTAL":
            continue
        cat_data[r["primary_category"]] = {
            "n": int(r["n_entries"]),
            "sense": int(r["n_sense"]),
            "antisense": int(r["n_antisense"]),
        }
    cats = [c for c in CAT_ORDER if c in cat_data and cat_data[c]["n"] > 0]
    for c in cats:
        if c == "intergenic":
            if not (cat_data[c]["sense"] == 0 and cat_data[c]["antisense"] == 0):
                raise ValueError("intergenic should have 0 sense/antisense")
        else:
            if cat_data[c]["sense"] + cat_data[c]["antisense"] != cat_data[c]["n"]:
                raise ValueError(f"Panel A count mismatch for {c}")
        if cat_data[c]["n"] <= 0:
            raise ValueError(f"drawn category {c} must have entries")
    return cats, cat_data


def draw_panel(
    ax: Any,
    cats: Sequence[str],
    cat_data: Dict[str, Dict[str, int]],
    unit: str,
) -> int:
    """Draw the horizontal stacked bar panel and return the total count."""
    y_pos = list(range(len(cats)))
    sense_vals = [cat_data[c]["sense"] for c in cats]
    anti_vals = [cat_data[c]["antisense"] for c in cats]
    nogene_vals = [cat_data[c]["n"] if c == "intergenic" else 0 for c in cats]
    totals = [cat_data[c]["n"] for c in cats]
    total_n = sum(totals)

    ax.barh(y_pos, sense_vals, color=SENSE_COLOR, height=0.65,
            label="Sense to host gene")
    ax.barh(y_pos, anti_vals, left=sense_vals, color=ANTISENSE_COLOR, height=0.65,
            label="Antisense to host gene")
    ax.barh(y_pos, nogene_vals,
            left=[s + a for s, a in zip(sense_vals, anti_vals)],
            color=NO_GENE_COLOR, height=0.65, label="No overlapping gene")
    for i, (s, a, ng, t) in enumerate(zip(sense_vals, anti_vals, nogene_vals, totals)):
        if s + a + ng != t:
            raise ValueError(f"stack mismatch at row {i}")
        ax.text(s + a + ng + max(totals) * 0.015, i, str(t),
                va="center", ha="left", fontsize=9, fontweight="normal")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([CAT_DISPLAY[c] for c in cats], fontsize=9, fontweight="normal")
    ax.invert_yaxis()
    ax.set_xlabel(f"{unit} annotated entries (n = {total_n})",
                  fontsize=10, fontweight="normal")
    ax.set_ylabel("Genomic position relative to genes", fontsize=10, fontweight="normal")
    ax.tick_params(axis="x", labelsize=9)
    ax.tick_params(axis="y", labelsize=9)
    ax.set_xlim(0, max(totals) * 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", fontsize=8, frameon=False,
              handlelength=1.2, handleheight=0.9)
    return total_n


def collect_text_artists(fig: Any, axes_list: Sequence[Any]) -> List[Tuple[str, Any, Any]]:
    """Collect all Text artists: ax.texts, fig.texts, tick labels, axis labels, legend texts."""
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


def get_bbox(artist: Any) -> Any:
    """Get window extent bbox; use unbound mtext.Text.get_window_extent for Annotations."""
    try:
        if isinstance(artist, mtext.Annotation):
            return mtext.Text.get_window_extent(artist)
        return artist.get_window_extent()
    except Exception:
        return None


def probe_overlaps(fig: Any, axes_list: Sequence[Any]) -> List[Tuple[str, str, str, str]]:
    """Return pairwise text-bbox overlaps."""
    artists = collect_text_artists(fig, axes_list)
    boxes = []
    for kind, art, ax in artists:
        bb = get_bbox(art)
        if bb is None:
            continue
        if not (all(map(lambda v: v == v and abs(v) != float("inf"),
                        [bb.x0, bb.y0, bb.x1, bb.y1]))):
            continue
        boxes.append((kind, art, bb))
    overlaps = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            k1, a1, b1 = boxes[i]
            k2, a2, b2 = boxes[j]
            if a1 is a2:
                continue
            if k1 == "legend" and k2 == "legend":
                continue
            if b1.overlaps(b2):
                overlaps.append((k1, a1.get_text(), k2, a2.get_text()))
    return overlaps


def probe_off_canvas(fig: Any, axes_list: Sequence[Any], inset: int = 3) -> List[Tuple[str, str, Tuple[float, float, float, float]]]:
    """Return text bboxes that fall outside the figure canvas."""
    artists = collect_text_artists(fig, axes_list)
    fig_bb = fig.get_window_extent()
    violations = []
    for kind, art, ax in artists:
        bb = get_bbox(art)
        if bb is None:
            continue
        if not (all(map(lambda v: v == v and abs(v) != float("inf"),
                        [bb.x0, bb.y0, bb.x1, bb.y1]))):
            continue
        if (bb.x0 < fig_bb.x0 + inset or bb.y0 < fig_bb.y0 + inset or
                bb.x1 > fig_bb.x1 - inset or bb.y1 > fig_bb.y1 - inset):
            violations.append((kind, art.get_text(),
                               (bb.x0, bb.y0, bb.x1, bb.y1)))
    return violations


def probe_legend_axes(fig: Any, axes_list: Sequence[Any]) -> List[Tuple[str, Any]]:
    """Return legend boxes that intersect other axes' boxes."""
    violations = []
    for ax in axes_list:
        leg = ax.get_legend()
        if leg is None:
            continue
        leg_bb = leg.get_window_extent()
        for other in axes_list:
            if other is ax:
                continue
            if leg_bb.overlaps(other.bbox):
                violations.append((ax.get_legend().get_texts()[0].get_text()
                                   if ax.get_legend().get_texts() else "legend",
                                   other.get_position()))
    return violations


def probe_text_vs_patches(fig: Any, axes_list: Sequence[Any]) -> List[Tuple[str, str]]:
    """Return in-axes texts that overlap drawn patches."""
    violations = []
    for ax in axes_list:
        patch_boxes = []
        for p in ax.patches:
            bb = get_bbox(p)
            if bb is None:
                continue
            if not (all(map(lambda v: v == v and abs(v) != float("inf"),
                            [bb.x0, bb.y0, bb.x1, bb.y1]))):
                continue
            patch_boxes.append((p, bb))
        for t in ax.texts:
            if not t.get_text():
                continue
            tbb = get_bbox(t)
            if tbb is None:
                continue
            for p, pbb in patch_boxes:
                if tbb.overlaps(pbb):
                    violations.append((t.get_text(), type(p).__name__))
    return violations


def report_probes(fig: Any, axes_list: Sequence[Any]) -> None:
    """Run all layout probes and log any violations."""
    overlaps = probe_overlaps(fig, axes_list)
    off_canvas = probe_off_canvas(fig, axes_list)
    legend_axes = probe_legend_axes(fig, axes_list)
    text_patches = probe_text_vs_patches(fig, axes_list)
    if not overlaps and not off_canvas and not legend_axes and not text_patches:
        logger.info("PROBE CLEAN")
        return
    if overlaps:
        logger.info("OVERLAP PROBE: %d overlapping pairs:", len(overlaps))
        for k1, t1, k2, t2 in overlaps:
            logger.info("  [%s] '%s' <-> [%s] '%s'", k1, t1, k2, t2)
    if off_canvas:
        logger.info("OFF-CANVAS PROBE: %d violations:", len(off_canvas))
        for kind, txt, bb in off_canvas:
            logger.info("  [%s] '%s' bbox=%s", kind, txt, bb)
    if legend_axes:
        logger.info("LEGEND-AXES PROBE: %d violations:", len(legend_axes))
        for txt, pos in legend_axes:
            logger.info("  legend '%s' intersects axes at %s", txt, pos)
    if text_patches:
        logger.info("TEXT-PATCH PROBE: %d violations:", len(text_patches))
        for txt, patch_kind in text_patches:
            logger.info("  text '%s' overlaps %s", txt, patch_kind)


def save_figure(fig: Any, out_prefix: str, formats: Sequence[str], dpi: int) -> None:
    """Save the figure to one file per requested format."""
    for fmt in formats:
        path = f"{out_prefix}.{fmt}"
        fig.savefig(path, dpi=dpi)
        logger.info("Saved %s", path)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Plot TE genomic position relative to genes.")
    parser.add_argument("--per-copy-tsv", required=True,
                        help="Per-copy annotation TSV.")
    parser.add_argument("--summary-tsv", required=True,
                        help="Per-unit summary TSV.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output figure path prefix (without extension).")
    parser.add_argument("--unit", default=None,
                        help="TE family to plot (default: first unit in the "
                             "summary table).")
    parser.add_argument("--format", action="append", default=None,
                        help="Output image format (repeatable; valid: %s; "
                             "default: png)." % ", ".join(VALID_FORMATS))
    parser.add_argument("--dpi", type=int, default=300,
                        help="Figure resolution in DPI (default: 300).")
    args = parser.parse_args(argv)
    args.format = resolve_formats(parser, args.format)
    return args


def resolve_formats(parser: argparse.ArgumentParser, values: Optional[Sequence[str]]) -> List[str]:
    """Validate requested image formats, defaulting to png."""
    if not values:
        return ["png"]
    for fmt in values:
        if fmt not in VALID_FORMATS:
            parser.error(
                "invalid format %r; valid formats: %s"
                % (fmt, ", ".join(VALID_FORMATS)))
    return list(values)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the gene-position plotting pipeline end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    formats = args.format
    summary = read_tsv(args.summary_tsv)
    unit = args.unit or summary[0]["unit"]
    cats, cat_data = build_panel_data(summary, unit)

    fig, ax_a = plt.subplots(figsize=(11, 3.4))
    draw_panel(ax_a, cats, cat_data, unit)
    fig.subplots_adjust(left=0.24, right=0.92, top=0.92, bottom=0.16)

    fig.canvas.draw()
    report_probes(fig, [ax_a])
    save_figure(fig, args.out_prefix, formats, args.dpi)


if __name__ == "__main__":
    main()
