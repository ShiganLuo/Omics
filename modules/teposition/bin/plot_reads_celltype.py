#!/usr/bin/env python3
"""Plot TE molecule attribution to cell types, cell-count normalized.

Two-panel locus-level figure (house style, hervk_locus_transcription
precedent):

Panel A — per TE copy, molecule count per sample drawn as fixed-size
cells shaded by log10 count (custom blue colormap, saturating at 1,000),
value printed inside the cell.

Panel B — per TE copy, horizontal stacked bars of molecules per 100
cells per cell type (denominator = QC-passed cells of that type in that
sample, from the barcode cell-type map), top-5 cell types + other.

Rows (TE copies) come from the top-loci table and are ranked by total
molecules. unassigned is excluded from the top-5 legend but stays in
"other". The per-100 normalization table for all categories is written
unchanged. The layout probe checks text-text overlap and off-canvas
text only: panel-A values intentionally sit inside their cells, so a
text-vs-patch check would false-positive by design.
"""
import argparse
import json
import logging
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle

logger = logging.getLogger(__name__)

UNASSIGNED: str = "unassigned"
OTHER: str = "other"
PALETTE: List[str] = ["#2c5f8a", "#5b8db8", "#d9a066", "#8a6d3b", "#a8c0d6"]
OTHER_COLOR: str = "#c9c9c9"
CMAP_MOL = LinearSegmentedColormap.from_list(
    "mols", [(0.85, 0.88, 0.93), (0.17, 0.37, 0.54)])
TOP_N_CT: int = 5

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


def build_locus_data(
    top_rows: Sequence[Dict[str, str]],
    cellcount: Dict[Tuple[str, str], int],
) -> Tuple[List[str], List[str], Dict[Tuple[str, str], int],
            Dict[Tuple[str, str], float]]:
    """Aggregate the top-loci table into per-copy sample counts and rates.

    Returns (copies ranked by total molecules desc, samples in
    first-seen order, molecules per (copy, sample), per-100-cell rate
    per (copy, cell_type) summed over samples).
    """
    mol: Dict[Tuple[str, str], int] = {}
    nm_ct: Dict[Tuple[str, str, str], int] = {}
    samples: List[str] = []
    for r in top_rows:
        copy_id, s, ct = r["copy_id"], r["sample"], r["cell_type"]
        n = int(r["n_molecules"])
        mol[(copy_id, s)] = mol.get((copy_id, s), 0) + n
        nm_ct[(copy_id, s, ct)] = nm_ct.get((copy_id, s, ct), 0) + n
        if s not in samples:
            samples.append(s)
    copies = sorted({c for c, _ in mol},
                    key=lambda c: -sum(v for (cc, _), v in mol.items()
                                       if cc == c))
    rate: Dict[Tuple[str, str], float] = {}
    for (copy_id, s, ct), n in nm_ct.items():
        rate[(copy_id, ct)] = rate.get((copy_id, ct), 0.0) + per100(
            n, ct, s, cellcount)
    return copies, samples, mol, rate


def pick_top_celltypes(
    copies: Sequence[str],
    rate: Dict[Tuple[str, str], float],
) -> List[str]:
    """Return the top-N cell types by summed per-100-cell rate, unassigned excluded."""
    totals: Dict[str, float] = {}
    for copy_id in copies:
        for (c, ct), v in rate.items():
            if c == copy_id and ct != UNASSIGNED:
                totals[ct] = totals.get(ct, 0.0) + v
    ranked = sorted(totals.items(), key=lambda x: -x[1])
    return [ct for ct, _ in ranked[:TOP_N_CT]]


def draw_panel_a(
    ax: Any,
    copies: Sequence[str],
    samples: Sequence[str],
    mol: Dict[Tuple[str, str], int],
    sample_labels: Dict[str, str],
) -> None:
    """Draw fixed-size count cells shaded by log10 molecule count."""
    m = len(copies)
    for i, copy_id in enumerate(copies):
        y = m - 1 - i
        for j, s in enumerate(samples):
            v = mol.get((copy_id, s), 0)
            shade = min(1.0, math.log10(v + 1) / 3.0)
            ax.add_patch(Rectangle((j - 0.42, y - 0.36), 0.84, 0.72,
                                   facecolor=CMAP_MOL(shade),
                                   edgecolor="#999999", lw=0.5))
            ax.text(j, y, f"{v}", ha="center", va="center", fontsize=9,
                    color="white" if shade > 0.55 else "#222222")
    n = len(samples)
    ax.set_xlim(-0.6, n - 1 + 0.6)
    ax.set_ylim(-0.7, m - 0.3)
    ax.set_xticks(list(range(n)))
    ax.set_xticklabels(
        [f"{s}\n({sample_labels[s]})" if s in sample_labels else s
         for s in samples], fontsize=8)
    ax.set_yticks([m - 1 - i for i in range(m)])
    ax.set_yticklabels(copies, fontsize=9.5)
    ax.set_ylabel("TE locus", fontsize=11)
    ax.set_xlabel("RNA molecules (distinct CB-UB, MAPQ>=250)", fontsize=9,
                  labelpad=6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.text(0.0, 1.02, "A", transform=ax.transAxes, fontsize=14,
            fontweight="bold", va="bottom", ha="left")


def draw_panel_b(
    ax: Any,
    copies: Sequence[str],
    rate: Dict[Tuple[str, str], float],
    top_ct: Sequence[str],
) -> None:
    """Draw stacked per-100-cell bars per copy, top cell types + other."""
    m = len(copies)
    ct_color = {ct: PALETTE[k] for k, ct in enumerate(top_ct)}
    ct_color[OTHER] = OTHER_COLOR
    totals = {c: sum(v for (cc, _), v in rate.items() if cc == c)
              for c in copies}
    row_rate_max = max(totals.values()) if totals else 0.0
    for i, copy_id in enumerate(copies):
        y = m - 1 - i
        left = 0.0
        total = totals[copy_id]
        for ct in list(top_ct) + [OTHER]:
            if ct == OTHER:
                v = total - sum(rate.get((copy_id, c), 0.0) for c in top_ct)
            else:
                v = rate.get((copy_id, ct), 0.0)
            if v <= 0:
                continue
            ax.barh(y, v, left=left, height=0.72,
                    color=ct_color[ct], edgecolor="white", lw=0.4)
            left += v
        if total > 0:
            ax.text(left + row_rate_max * 0.01, y, f"{total:.0f}",
                    va="center", ha="left", fontsize=8.5)
    ax.set_ylim(-0.7, m - 0.3)
    ax.set_yticks([m - 1 - i for i in range(m)])
    ax.set_yticklabels([""] * m)
    if row_rate_max > 0:
        ax.set_xlim(0, row_rate_max * 1.1)
    ax.set_xlabel("RNA molecules per 100 cells of each cell type\n"
                  "(cell-number normalized, per 100 cells;\n"
                  "both samples, attributed segments only)", fontsize=9.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.text(0.0, 1.02, "B", transform=ax.transAxes, fontsize=14,
            fontweight="bold", va="bottom", ha="left")


def add_colorbar(fig: Any, ax_a: Any) -> Any:
    """Add the horizontal log-scale shade colorbar below panel A."""
    sm = ScalarMappable(norm=Normalize(0, 3), cmap=CMAP_MOL)
    pos = ax_a.get_position()
    height_in = fig.get_size_inches()[1]
    y0 = max(0.055, 0.5 / height_in)
    cax = fig.add_axes([pos.x0, y0, (pos.x1 - pos.x0) * 0.85, 0.022])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal",
                      ticks=[math.log10(2), math.log10(11),
                             math.log10(101), 3.0])
    cb.ax.set_xticklabels(["1", "10", "100", "1,000"], fontsize=8.5)
    cb.set_label("cell shade: RNA molecule count (log scale; "
                 ">=1,000 saturates)", fontsize=8.5)
    cb.outline.set_visible(False)
    return cax



def add_legend(fig: Any, ax: Any, top_ct: Sequence[str]) -> None:
    """Place the cell-type legend below the panel, clear of the axis labels."""
    ct_color = {ct: PALETTE[k] for k, ct in enumerate(top_ct)}
    ct_color[OTHER] = OTHER_COLOR
    handles = [Rectangle((0, 0), 1, 1, facecolor=ct_color[ct])
               for ct in list(top_ct) + [OTHER]]
    pos = ax.get_position()
    axes_h_in = (pos.y1 - pos.y0) * fig.get_size_inches()[1]
    y = -(0.75 / axes_h_in)
    ax.legend(handles, list(top_ct) + [OTHER], loc="upper left",
              bbox_to_anchor=(0.02, y), ncol=3, fontsize=8.5,
              frameon=False, handlelength=1.2, handleheight=0.8,
              columnspacing=1.2)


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


def _finite_bbox(bb: Any) -> bool:
    """Return True when all bbox coordinates are finite numbers."""
    return all(v == v and abs(v) != float("inf")
               for v in [bb.x0, bb.y0, bb.x1, bb.y1])


def probe_overlaps(fig: Any, axes_list: Sequence[Any]) -> List[Tuple[str, str, str, str]]:
    """Return pairwise text-bbox overlaps."""
    artists = collect_text_artists(fig, axes_list)
    boxes = []
    for kind, art, ax in artists:
        bb = get_bbox(art)
        if bb is None or not _finite_bbox(bb):
            continue
        boxes.append((kind, art, bb))
    overlaps = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            k1, a1, b1 = boxes[i]
            k2, a2, b2 = boxes[j]
            if a1 is a2 or (k1 == "legend" and k2 == "legend"):
                continue
            if b1.overlaps(b2):
                overlaps.append((k1, a1.get_text(), k2, a2.get_text()))
    return overlaps


def probe_off_canvas(fig: Any, axes_list: Sequence[Any], inset: int = 8) -> List[Tuple[str, str, Tuple[float, float, float, float]]]:
    """Return text bboxes that fall outside the figure canvas."""
    artists = collect_text_artists(fig, axes_list)
    fig_bb = fig.get_window_extent()
    violations = []
    for kind, art, ax in artists:
        bb = get_bbox(art)
        if bb is None or not _finite_bbox(bb):
            continue
        if (bb.x0 < fig_bb.x0 + inset or bb.y0 < fig_bb.y0 + inset or
                bb.x1 > fig_bb.x1 - inset or bb.y1 > fig_bb.y1 - inset):
            violations.append((kind, art.get_text(),
                               (bb.x0, bb.y0, bb.x1, bb.y1)))
    return violations


def report_probes(fig: Any, axes_list: Sequence[Any]) -> None:
    """Log text-overlap and off-canvas layout violations."""
    overlaps = probe_overlaps(fig, axes_list)
    off_canvas = probe_off_canvas(fig, axes_list)
    if not overlaps and not off_canvas:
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
    sample_labels: Dict[str, str] = (
        json.loads(args.sample_label) if args.sample_label else {})

    ct_rows = read_tsv(args.celltype_tsv)
    cellcount = build_cellcount(args.cell_map_tsv)
    write_norm_tsv(args.out_norm_tsv, ct_rows, cellcount)

    top_rows = read_tsv(args.top_loci_tsv)
    copies, samples, mol, rate = build_locus_data(top_rows, cellcount)
    top_ct = pick_top_celltypes(copies, rate)

    m = len(copies)
    height = max(4.5, 1.6 + 0.35 * m)
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(12.5, height),
        gridspec_kw={"width_ratios": [1, 1.5], "wspace": 0.32})
    draw_panel_a(ax_a, copies, samples, mol, sample_labels)
    draw_panel_b(ax_b, copies, rate, top_ct)
    cax = add_colorbar(fig, ax_a)
    fig.subplots_adjust(left=0.16, right=0.98, top=0.92,
                        bottom=max(0.20, 1.6 / height))
    add_legend(fig, ax_b, top_ct)

    fig.canvas.draw()
    report_probes(fig, [ax_a, ax_b, cax])
    save_figure(fig, args.out_prefix, args.format, args.dpi)


if __name__ == "__main__":
    main()
