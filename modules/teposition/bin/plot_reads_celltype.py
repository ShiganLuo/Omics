#!/usr/bin/env python3
"""Plot TE molecule attribution to cell types, cell-count normalized.

Horizontal grouped bar — molecules per 100 cells per cell type, intergenic
entries only. Denominator = QC-passed cells of that type in that sample
(from the barcode cell-type map). unassigned is not normalizable and is
excluded from the panels (kept in TSVs).
"""
import argparse
import json
import logging
from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext

logger = logging.getLogger(__name__)

SAMPLE_COLORS: List[str] = ["#2c5f8a", "#e07b39"]
UNASSIGNED: str = "unassigned"

VALID_FORMATS: List[str] = [
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff",
    "jpg", "jpeg", "pgf", "raw", "rgba",
]

NORM_COLS: List[str] = [
    "cell_type", "sample", "primary_category", "n_molecules",
    "n_cells_with_molecules", "n_cells_total", "molecules_per_100_cells",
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


def build_cellcount(cell_map_tsv: str) -> Dict[Tuple[str, str], int]:
    """Count QC-passed cells per (sample_id, cell_type)."""
    cellcount: Dict[Tuple[str, str], int] = {}
    for r in read_tsv(cell_map_tsv):
        key = (r["sample_id"], r["cell_type"])
        cellcount[key] = cellcount.get(key, 0) + 1
    return cellcount


def per100(
    n_mol: int,
    cell_type: str,
    sample: str,
    cellcount: Dict[Tuple[str, str], int],
) -> float:
    """Return molecules per 100 cells, or 0.0 when the denominator is zero."""
    n = cellcount.get((sample, cell_type), 0)
    return n_mol * 100.0 / n if n else 0.0


def write_norm_tsv(
    path: str,
    ct_rows: Sequence[Dict[str, str]],
    cellcount: Dict[Tuple[str, str], int],
) -> None:
    """Write the per-100-cell normalization table for all categories."""
    with open(path, "w") as nh:
        nh.write("\t".join(NORM_COLS) + "\n")
        for r in ct_rows:
            ct, s, cat = r["cell_type"], r["sample"], r["primary_category"]
            nm = int(r["n_molecules"])
            nc = int(r["n_cells"])
            denom = cellcount.get((s, ct), 0)
            p100 = nm * 100.0 / denom if denom else "NA"
            nh.write(f"{ct}\t{s}\t{cat}\t{nm}\t{nc}\t{denom}\t{p100}\n")
    logger.info("Wrote %s", path)


def build_panel_data(
    ct_rows: Sequence[Dict[str, str]],
    cellcount: Dict[Tuple[str, str], int],
) -> Tuple[List[str], Dict[str, Dict[str, int]], List[str]]:
    """Build intergenic-only per-cell-type molecule counts and sample order."""
    inter: Dict[str, Dict[str, int]] = {}
    samples: List[str] = []
    for r in ct_rows:
        if r["primary_category"] != "intergenic":
            continue
        inter.setdefault(r["cell_type"], {})[r["sample"]] = int(r["n_molecules"])
        if r["sample"] not in samples:
            samples.append(r["sample"])
    cell_types = [ct for ct in inter if ct != UNASSIGNED]

    def norm_total(ct: str) -> float:
        return sum(per100(inter[ct].get(s, 0), ct, s, cellcount) for s in samples)

    cell_types = sorted(cell_types, key=norm_total, reverse=True)
    return cell_types, inter, samples


def bar_value_labels(
    ax: Any,
    idx: int,
    vals: Sequence[float],
    raws: Sequence[int],
    colors: Sequence[str],
    ref_max: float,
    h: float,
    log: bool = False,
) -> None:
    """Place per-bar value labels past the longer bar of each row."""
    row_end = max(vals)
    if row_end <= 0:
        return
    x = row_end * 1.12 if log else row_end + ref_max * 0.015
    for k, (v, raw, color) in enumerate(zip(vals, raws, colors)):
        if v > 0:
            ax.text(x, idx - h / 2 if k == 0 else idx + h / 2,
                    f"{v:.1f} ({raw})",
                    va="center", ha="left", fontsize=7, color=color)


def fit_x_labels(ax: Any, fig: Any, rounds: int = 4) -> None:
    """Expand x upper limit until no ax.text label runs past the axes."""
    for _ in range(rounds):
        fig.canvas.draw()
        xlo, xhi = sorted(ax.get_xlim())
        inv = ax.transData.inverted()
        need = xlo
        for t in ax.texts:
            bb = get_bbox(t)
            if bb is None:
                continue
            need = max(need, inv.transform((bb.x1, bb.y0))[0])
        span = xhi - xlo
        if ax.get_xscale() == "log":
            if need <= xhi / 1.02:
                return
            ax.set_xlim(xlo, need * 1.02)
        else:
            if need <= xhi - span * 0.01:
                return
            ax.set_xlim(xlo, need + span * 0.01)


def draw_panel(
    ax: Any,
    cell_types: Sequence[str],
    inter: Dict[str, Dict[str, int]],
    samples: Sequence[str],
    cellcount: Dict[Tuple[str, str], int],
    sample_labels: Dict[str, str],
) -> None:
    """Draw the grouped horizontal bar panel."""
    y_pos = list(range(len(cell_types)))
    h = 0.44
    vals_by_sample = [
        [per100(inter[ct].get(s, 0), ct, s, cellcount) for ct in cell_types]
        for s in samples
    ]
    raws_by_sample = [
        [inter[ct].get(s, 0) for ct in cell_types] for s in samples
    ]
    colors = [SAMPLE_COLORS[i % len(SAMPLE_COLORS)] for i in range(len(samples))]
    row_max = max(
        max(vals_by_sample[k][i] for k in range(len(samples)))
        for i in range(len(cell_types))
    )

    for k, s in enumerate(samples):
        offset = -h / 2 if k == 0 else h / 2
        ax.barh([p + offset for p in y_pos], vals_by_sample[k], height=h,
                color=colors[k], label=sample_labels.get(s, s))
    for i in range(len(cell_types)):
        bar_value_labels(
            ax, i,
            [vals_by_sample[k][i] for k in range(len(samples))],
            [raws_by_sample[k][i] for k in range(len(samples))],
            colors, row_max, h, log=False)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(cell_types, fontsize=9, fontweight="normal")
    ax.invert_yaxis()
    ax.set_xlabel("Molecules per 100 cells (distinct CB-UB pairs, MAPQ>=250)",
                  fontsize=10, fontweight="normal")
    ax.set_ylabel("Cell type", fontsize=10, fontweight="normal")
    nonzero = [v for vals in vals_by_sample for v in vals if v > 0]
    use_log = False
    if nonzero:
        use_log = max(nonzero) / max(1, min(nonzero)) > 50
    if use_log:
        ax.set_xscale("log")
        ax.set_xlabel("Molecules per 100 cells (distinct CB-UB pairs, MAPQ>=250), log10 scale",
                      fontsize=10, fontweight="normal")
        ax.set_xlim(min(nonzero) * 0.5, row_max * 2.5)
    else:
        ax.set_xlim(0, row_max * 1.18)
    ax.tick_params(axis="x", labelsize=9)
    ax.tick_params(axis="y", labelsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", fontsize=8, frameon=False,
              handlelength=1.2, handleheight=0.9)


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
        description="Plot TE molecule attribution to cell types.")
    parser.add_argument("--celltype-tsv", required=True,
                        help="Long cell-type table TSV.")
    parser.add_argument("--top-loci-tsv", required=True,
                        help="Top-loci per-cell-type table TSV.")
    parser.add_argument("--cell-map-tsv", required=True,
                        help="Barcode to cell-type map TSV.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output figure path prefix (without extension).")
    parser.add_argument("--out-norm-tsv", required=True,
                        help="Output per-100-cell normalization TSV.")
    parser.add_argument("--sample-label", default=None,
                        help="JSON dict mapping sample to display label.")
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
    """Run the cell-type plotting pipeline end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    formats = args.format
    sample_labels: Dict[str, str] = (
        json.loads(args.sample_label) if args.sample_label else {})

    ct_rows = read_tsv(args.celltype_tsv)
    cellcount = build_cellcount(args.cell_map_tsv)
    write_norm_tsv(args.out_norm_tsv, ct_rows, cellcount)

    cell_types, inter, samples = build_panel_data(ct_rows, cellcount)

    fig, ax_a = plt.subplots(figsize=(11, 7))
    draw_panel(ax_a, cell_types, inter, samples, cellcount, sample_labels)
    fig.subplots_adjust(left=0.22, right=0.95, top=0.94, bottom=0.12)
    fit_x_labels(ax_a, fig)

    fig.canvas.draw()
    report_probes(fig, [ax_a])
    save_figure(fig, args.out_prefix, formats, args.dpi)


if __name__ == "__main__":
    main()
