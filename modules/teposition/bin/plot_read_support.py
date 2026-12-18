#!/usr/bin/env python3
"""Plot BAM read support for TE copies in read-compatible categories.

Panel A: horizontal stacked bar — copies with >=1 MAPQ-unique read / reads
but all multi-mapping / 0 reads (including contigs absent from the BAM).
Panel B: strip plot of copies with >=1 unique read, y = log10(unique+1).

Also writes a per-category, per-sample summary TSV.
"""
import argparse
import logging
import math
import random
from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext

logger = logging.getLogger(__name__)

CAT_ORDER: List[str] = [
    "promoter_proximal", "upstream_5kb", "downstream_5kb", "intergenic",
]
CAT_DISPLAY: Dict[str, str] = {
    "promoter_proximal": "Promoter-proximal",
    "upstream_5kb": "Upstream 5 kb",
    "downstream_5kb": "Downstream 5 kb",
    "intergenic": "Intergenic",
}

UNIQUE_COLOR: str = "#2c5f8a"
READ_NOT_UNIQUE_COLOR: str = "#a8c0d6"
ZERO_COLOR: str = "#b9b9b9"
NA_COLOR: str = "#e3e3e3"
NA_EDGE_COLOR: str = "#8a8a8a"
SAMPLE_COLORS: List[str] = ["#2c5f8a", "#e07b39"]

VALID_FORMATS: List[str] = [
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff",
    "jpg", "jpeg", "pgf", "raw", "rgba",
]

SUMMARY_COLS: List[str] = [
    "primary_category", "sample", "n_entries", "n_entries_any_read",
    "n_entries_any_unique", "n_unique_reads_total", "n_umi_total",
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


def to_int(v: str) -> Optional[int]:
    """Parse an integer cell, returning None for NA."""
    return None if v == "NA" else int(v)


def derive_samples(rows: Sequence[Dict[str, str]]) -> List[str]:
    """Derive sample names from the per-copy table's n_reads_* columns."""
    if not rows:
        return []
    header = list(rows[0].keys())
    return [c[len("n_reads_"):] for c in header
            if c.startswith("n_reads_") and c != "n_reads_total"]


def sample_color(sample: str, samples: Sequence[str]) -> str:
    """Return the display color for a sample, cycling the palette."""
    idx = list(samples).index(sample)
    return SAMPLE_COLORS[idx % len(SAMPLE_COLORS)]


def build_summary(
    rows: Sequence[Dict[str, str]],
    samples: Sequence[str],
) -> List[Dict[str, Any]]:
    """Return summary rows: category x sample, plus TOTAL rows."""
    out: List[Dict[str, Any]] = []
    for cat in CAT_ORDER:
        for s in samples:
            n_entries = 0
            n_any_read = 0
            n_any_unique = 0
            n_unique_reads = 0
            n_umi = 0
            for r in rows:
                if r["primary_category"] != cat:
                    continue
                n_entries += 1
                nr = to_int(r[f"n_reads_{s}"])
                nu = to_int(r[f"n_unique_{s}"])
                nm = to_int(r[f"n_umi_{s}"])
                if nr is not None and nr > 0:
                    n_any_read += 1
                if nu is not None and nu > 0:
                    n_any_unique += 1
                if nu is not None:
                    n_unique_reads += nu
                if nm is not None:
                    n_umi += nm
            out.append({
                "primary_category": cat, "sample": s,
                "n_entries": n_entries,
                "n_entries_any_read": n_any_read,
                "n_entries_any_unique": n_any_unique,
                "n_unique_reads_total": n_unique_reads,
                "n_umi_total": n_umi,
            })
    for s in samples:
        n_entries = n_any_read = n_any_unique = n_unique_reads = n_umi = 0
        for r in rows:
            n_entries += 1
            nr = to_int(r[f"n_reads_{s}"])
            nu = to_int(r[f"n_unique_{s}"])
            nm = to_int(r[f"n_umi_{s}"])
            if nr is not None and nr > 0:
                n_any_read += 1
            if nu is not None and nu > 0:
                n_any_unique += 1
            if nu is not None:
                n_unique_reads += nu
            if nm is not None:
                n_umi += nm
        out.append({
            "primary_category": "TOTAL", "sample": s,
            "n_entries": n_entries,
            "n_entries_any_read": n_any_read,
            "n_entries_any_unique": n_any_unique,
            "n_unique_reads_total": n_unique_reads,
            "n_umi_total": n_umi,
        })
    n_entries = n_any_read = n_any_unique = n_unique_reads = n_umi = 0
    for r in rows:
        n_entries += 1
        nr = to_int(r["n_reads_total"])
        nu = to_int(r["n_unique_total"])
        nm = to_int(r["n_umi_total"])
        if nr is not None and nr > 0:
            n_any_read += 1
        if nu is not None and nu > 0:
            n_any_unique += 1
        if nu is not None:
            n_unique_reads += nu
        if nm is not None:
            n_umi += nm
    out.append({
        "primary_category": "TOTAL", "sample": "combined",
        "n_entries": n_entries,
        "n_entries_any_read": n_any_read,
        "n_entries_any_unique": n_any_unique,
        "n_unique_reads_total": n_unique_reads,
        "n_umi_total": n_umi,
    })
    return out


def write_summary(path: str, summary: Sequence[Dict[str, Any]]) -> None:
    """Write the summary table to a TSV."""
    with open(path, "w") as fh:
        fh.write("\t".join(SUMMARY_COLS) + "\n")
        for r in summary:
            fh.write("\t".join(str(r[c]) for c in SUMMARY_COLS) + "\n")
    logger.info("Wrote %s", path)


def build_panel_a_data(
    rows: Sequence[Dict[str, str]],
) -> Dict[str, Dict[str, int]]:
    """Classify each copy per category into unique/read-not-unique/zero/na."""
    cat_data: Dict[str, Dict[str, int]] = {}
    for cat in CAT_ORDER:
        n_unique = n_read_not_unique = n_zero = n_na = 0
        for r in rows:
            if r["primary_category"] != cat:
                continue
            nr = to_int(r["n_reads_total"])
            nu = to_int(r["n_unique_total"])
            if nr is None:
                n_na += 1
            elif nu is not None and nu > 0:
                n_unique += 1
            elif nr > 0:
                n_read_not_unique += 1
            else:
                n_zero += 1
        cat_data[cat] = {
            "unique": n_unique,
            "read_not_unique": n_read_not_unique,
            "zero": n_zero,
            "na": n_na,
            "total": n_unique + n_read_not_unique + n_zero + n_na,
        }
    return cat_data


def build_panel_b_points(
    rows: Sequence[Dict[str, str]],
    samples: Sequence[str],
) -> List[Tuple[str, str, float, str]]:
    """Collect (category, sample, log10(unique+1), copy_id) points."""
    points: List[Tuple[str, str, float, str]] = []
    for r in rows:
        cat = r["primary_category"]
        for s in samples:
            nu = to_int(r[f"n_unique_{s}"])
            if nu is not None and nu > 0:
                points.append((cat, s, math.log10(nu + 1), r["copy_id"]))
    return points


def draw_panel_a(
    ax: Any,
    cat_data: Dict[str, Dict[str, int]],
    unit: str,
) -> int:
    """Draw the stacked bar panel and return the total count."""
    y_pos = list(range(len(CAT_ORDER)))
    unique_vals = [cat_data[c]["unique"] for c in CAT_ORDER]
    rnu_vals = [cat_data[c]["read_not_unique"] for c in CAT_ORDER]
    zero_vals = [cat_data[c]["zero"] for c in CAT_ORDER]
    na_vals = [cat_data[c]["na"] for c in CAT_ORDER]
    totals = [cat_data[c]["total"] for c in CAT_ORDER]
    total_n = sum(totals)

    ax.barh(y_pos, unique_vals, color=UNIQUE_COLOR, height=0.65,
            label=">=1 unique alignment (MAPQ 255, either sample)")
    ax.barh(y_pos, rnu_vals, left=unique_vals, color=READ_NOT_UNIQUE_COLOR,
            height=0.65, label="Reads present, all multi-mapping (MAPQ<250)")
    ax.barh(y_pos, zero_vals,
            left=[u + r for u, r in zip(unique_vals, rnu_vals)],
            color=ZERO_COLOR, height=0.65, label="No aligned reads")
    ax.barh(y_pos, na_vals,
            left=[u + r + z for u, r, z in zip(unique_vals, rnu_vals, zero_vals)],
            color=NA_COLOR, hatch="///", edgecolor=NA_EDGE_COLOR,
            linewidth=0.4,
            label="Contig absent from BAM (not testable)")
    for i, (u, r, z, a, t) in enumerate(
            zip(unique_vals, rnu_vals, zero_vals, na_vals, totals)):
        if u + r + z + a != t:
            raise ValueError(f"stack mismatch at row {i}")
        ax.text(u + r + z + a + max(totals) * 0.015, i, str(t),
                va="center", ha="left", fontsize=9, fontweight="normal")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([CAT_DISPLAY[c] for c in CAT_ORDER],
                       fontsize=9, fontweight="normal")
    ax.invert_yaxis()
    ax.set_xlabel(f"{unit} annotated entries (n = {total_n})",
                  fontsize=10, fontweight="normal")
    ax.set_ylabel("Genomic position relative to genes",
                  fontsize=10, fontweight="normal")
    ax.tick_params(axis="x", labelsize=9)
    ax.tick_params(axis="y", labelsize=9)
    ax.set_xlim(0, max(totals) * 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", fontsize=8, frameon=False,
              handlelength=1.2, handleheight=0.9)
    ax.text(0.0, 1.02, "A", transform=ax.transAxes,
            fontsize=14, fontweight="bold", va="bottom", ha="left")
    return total_n


def draw_panel_b(
    ax: Any,
    rows: Sequence[Dict[str, str]],
    b_points: Sequence[Tuple[str, str, float, str]],
    samples: Sequence[str],
) -> None:
    """Draw the strip plot of copies with unique reads."""
    if b_points:
        rng = random.Random(42)
        cat_idx = {c: i for i, c in enumerate(CAT_ORDER)}
        point_pos: Dict[Tuple[str, str, str], Tuple[float, float]] = {}
        for cat, s, y, cid in b_points:
            x = cat_idx[cat] + rng.uniform(-0.22, 0.22)
            color = sample_color(s, samples)
            ax.scatter(x, y, s=11, color=color, alpha=0.30,
                       edgecolors="none", zorder=3)
            point_pos[(cat, s, cid)] = (x, y)
        top = sorted(b_points, key=lambda p: p[2], reverse=True)
        seen = set()
        labeled = []
        for cat, s, y, cid in top:
            if cid in seen:
                continue
            seen.add(cid)
            labeled.append((cat, s, y, cid))
            if len(labeled) >= 2:
                break
        for k, (cat, s, y, cid) in enumerate(labeled):
            px, py = point_pos[(cat, s, cid)]
            color = sample_color(s, samples)
            ax.scatter(px, py, s=20, color=color, alpha=1.0,
                       edgecolors="#333333", linewidths=0.6, zorder=4)
            xlo, xhi = sorted(ax.get_xlim())
            to_left = px > (xlo + xhi) / 2
            ax.annotate(cid, (px, py), fontsize=6,
                        ha="right" if to_left else "left",
                        va="bottom", xytext=(-10 if to_left else 10, 8),
                        textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", color="#555555",
                                        lw=0.5, shrinkA=1.0, shrinkB=3.0))
        ax.set_xticks(range(len(CAT_ORDER)))
        ax.set_xticklabels([CAT_DISPLAY[c] for c in CAT_ORDER],
                           fontsize=9, fontweight="normal")
        ax.set_ylabel("log10(unique reads + 1)", fontsize=10, fontweight="normal")
        ax.set_title("Entries with >=1 unique alignment (n = %d entry-sample pairs)"
                     % len(b_points), fontsize=10, fontweight="normal")
        for s in samples:
            ax.scatter([], [], s=14, color=sample_color(s, samples), label=s)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10),
                  fontsize=8, frameon=False, handlelength=1.2,
                  handleheight=0.9, ncol=2, columnspacing=1.0)
    else:
        rng = random.Random(42)
        cat_idx = {c: i for i, c in enumerate(CAT_ORDER)}
        for r in rows:
            cat = r["primary_category"]
            nr = to_int(r["n_reads_total"])
            if nr is None:
                continue
            x = cat_idx[cat] + rng.uniform(-0.18, 0.18)
            ax.scatter(x, math.log10(nr + 1), s=14, color=UNIQUE_COLOR,
                       alpha=0.55, edgecolors="none", zorder=3)
        ax.set_xticks(range(len(CAT_ORDER)))
        ax.set_xticklabels([CAT_DISPLAY[c] for c in CAT_ORDER],
                           fontsize=9, fontweight="normal")
        ax.set_ylabel("log10(all overlapping reads + 1)",
                      fontsize=10, fontweight="normal")
        ax.set_title("All overlapping reads per entry (no unique reads found)",
                      fontsize=10, fontweight="normal")
    ax.tick_params(axis="x", labelsize=9)
    ax.tick_params(axis="y", labelsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.text(0.0, 1.02, "B", transform=ax.transAxes,
            fontsize=14, fontweight="bold", va="bottom", ha="left")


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
        description="Plot BAM read support for TE copies.")
    parser.add_argument("--per-copy-tsv", required=True,
                        help="Per-copy read-support TSV.")
    parser.add_argument("--summary-tsv", required=True,
                        help="Output summary TSV.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output figure path prefix (without extension).")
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
    """Run the read-support plotting pipeline end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    formats = args.format
    rows = read_tsv(args.per_copy_tsv)
    samples = derive_samples(rows)
    unit = rows[0]["unit"] if rows else ""

    summary = build_summary(rows, samples)
    write_summary(args.summary_tsv, summary)

    cat_data = build_panel_a_data(rows)
    b_points = build_panel_b_points(rows, samples)

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(11, 6.5),
                                     gridspec_kw={"height_ratios": [1, 1.3],
                                                  "hspace": 0.55})
    draw_panel_a(ax_a, cat_data, unit)
    draw_panel_b(ax_b, rows, b_points, samples)
    fig.subplots_adjust(left=0.16, right=0.95, top=0.92, bottom=0.12, hspace=0.55)

    fig.canvas.draw()
    report_probes(fig, [ax_a, ax_b])
    save_figure(fig, args.out_prefix, formats, args.dpi)


if __name__ == "__main__":
    main()
