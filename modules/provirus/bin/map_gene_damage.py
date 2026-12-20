#!/usr/bin/env python3
"""Map ORF-block damage onto the provirus gene anatomy
(5' LTR - gag - pro - pol - env - 3' LTR) and draw the damage figure.

Gene assignment on the HERVK consensus (7,536 bp int region):
 env = ORF5 (consensus 5483-7534) -- anchored by tblastn of HERV-K113 env
       protein (699 aa, 93.7% identity, YP_008603282.1).
 gag = ORF1 (2-2144), pro = ORF3 (1945-2950), pol = ORF4 (2910-5664)
       -- assigned by 5'->3' order, block sizes vs canonical retroviral
       gene sizes (gag ~514 aa, pro ~285 aa, pol ~868 aa), and the -1
       frameshift architecture between consecutive blocks (frame 2->1->0).
 ORF2 (1845-2229, frame 0) = gag-pro junction block, not a canonical gene.
Gene statuses per locus: intact / frameshifted / disrupted / partial
(cov 0.2-0.8) / absent (cov < 0.2).

Default gene map = the HERVK assignment above; --gene-map TSV overrides it
per family (columns: gene, orf_block, cons_start, cons_end; LTR rows have
empty orf_block/cons columns; `# key: value` comments carry family_label,
int_len, ltr_label, ltr_len for the figure texts).
"""
import argparse
import csv
import logging
from collections import Counter
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

GENES = [("5'LTR", None), ("gag", "ORF1"), ("pro", "ORF3"),
         ("pol", "ORF4"), ("env", "ORF5"), ("3'LTR", None)]
CONS_SPAN = {"gag": (2, 2144), "pro": (1945, 2950),
             "pol": (2910, 5664), "env": (5483, 7534)}
DEFAULT_META = {"family_label": "HERV-K", "int_len": "7536",
                "ltr_label": "LTR5B", "ltr_len": "1002"}
STATUS_COLOR = {"intact": "#2c7a4b", "frameshifted": "#e8b04b",
                "disrupted": "#c25b4e", "partial": "#e0a18c",
                "absent": "#d9d9d9", "present": "#2c5f8a"}


def load_gene_map(path: Optional[str]
                  ) -> Tuple[List[Tuple[str, Optional[str]]],
                             Dict[str, Tuple[int, int]], Dict[str, str]]:
    """Load the per-family gene map TSV, or the HERVK defaults when absent."""
    if not path:
        return list(GENES), dict(CONS_SPAN), dict(DEFAULT_META)
    meta = dict(DEFAULT_META)
    genes: List[Tuple[str, Optional[str]]] = []
    spans: Dict[str, Tuple[int, int]] = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                body = line[1:].strip()
                if ":" in body:
                    k, v = body.split(":", 1)
                    meta[k.strip()] = v.strip()
                continue
            if line.startswith("gene\t"):
                continue
            parts = line.split("\t")
            name = parts[0].strip()
            block = parts[1].strip() if len(parts) > 1 else ""
            genes.append((name, block or None))
            if (len(parts) >= 4 and parts[2].strip()
                    and parts[2].strip() not in ("-", "NA")):
                spans[name] = (int(parts[2]), int(parts[3]))
    if not genes:
        raise RuntimeError(f"no gene rows in gene map {path}")
    return genes, spans, meta


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("map_gene_damage")


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a TSV into a list of row dicts."""
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gene_status(lid: str, block: Optional[str],
                orf_g: Dict[Tuple[str, str], Dict[str, str]],
                ltr_n: Dict[str, int]) -> str:
    """Return the status of one gene block for one locus."""
    if block is None:
        return "present" if ltr_n.get(lid, 0) >= 2 else "absent"
    r = orf_g.get((lid, block))
    if r is None:
        return "absent"
    cov = float(r["aligned_cov"])
    if cov < 0.2:
        return "absent"
    if cov < 0.8:
        return "partial"
    g = r["grade"]
    return {"uncalled": "partial"}.get(g, g)


def build_rows(orf: List[Dict[str, str]], loci: List[Dict[str, str]],
               genes: List[Tuple[str, Optional[str]]]
               ) -> List[Dict[str, str]]:
    """Build the per-locus gene damage rows."""
    orf_g: Dict[Tuple[str, str], Dict[str, str]] = {}
    for r in orf:
        orf_g[(r["locus_id"], r["orf_block"])] = r
    ltr_n = {r["locus_id"]: int(r["n_ltr"]) for r in loci}
    locus_order = sorted({r["locus_id"] for r in orf})
    rows: List[Dict[str, str]] = []
    for lid in locus_order:
        out: Dict[str, str] = {"locus_id": lid}
        for name, block in genes:
            out[name] = gene_status(lid, block, orf_g, ltr_n)
            if block:
                r = orf_g.get((lid, block))
                out[f"{name}_stops"] = r["premature_stops_pre_fs"] if r else "NA"
                out[f"{name}_fs"] = r["frameshift_events"] if r else "NA"
                out[f"{name}_cov"] = r["aligned_cov"] if r else "NA"
            else:
                out[f"{name}_stops"] = "-"
                out[f"{name}_fs"] = "-"
                out[f"{name}_cov"] = "1.0" if out[name] == "present" else "0.0"
        rows.append(out)
    return rows


def write_tsv(path: str, rows: List[Dict[str, str]],
              genes: List[Tuple[str, Optional[str]]]) -> None:
    """Write the gene damage TSV."""
    cols = ["locus_id"]
    for name, _ in genes:
        cols += [name, f"{name}_cov", f"{name}_stops", f"{name}_fs"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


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
    out.extend(fig.texts)
    return out


def get_bbox(a: Any) -> Optional[Any]:
    """Return the window extent of a text artist, or None on failure."""
    try:
        return a.get_window_extent()
    except Exception:
        return None


def draw_anatomy_strip(ax_top: Axes,
                       genes: List[Tuple[str, Optional[str]]],
                       spans: Dict[str, Tuple[int, int]],
                       meta: Dict[str, str],
                       show_header: bool = True) -> None:
    """Draw the consensus gene anatomy strip above the damage matrix."""
    ax_top.set_xlim(-0.6, len(genes) - 0.4)
    ax_top.set_ylim(0, 1)
    ax_top.axis("off")
    ax_top.set_xticks([])
    ax_top.set_yticks([])
    gene_i = 0
    for x, (name, block) in enumerate(genes):
        if block is None:
            col = "#d9a066"
        else:
            col = "#2c5f8a" if gene_i % 2 == 0 else "#5b8db8"
            gene_i += 1
        ax_top.add_patch(Rectangle((x - 0.43, 0.35), 0.86, 0.42,
                                   facecolor=col, edgecolor="none"))
        ax_top.text(x, 0.56, name, ha="center", va="center",
                    fontsize=10.5, color="white", fontweight="bold")
        if name in spans:
            s, e = spans[name]
            ax_top.text(x, 0.18, f"{s:,}-{e:,}", ha="center",
                        fontsize=8, color="#444444")
    if show_header:
        ax_top.text(0.0, 1.05,
                    f"{meta['family_label']} consensus gene anatomy "
                    f"(int region {int(meta['int_len']):,} bp; LTRs = "
                    f"{meta['ltr_label']} consensus, "
                    f"{int(meta['ltr_len']):,} bp)",
                    fontsize=9, transform=ax_top.transAxes, va="bottom")


def draw_damage_matrix(ax: Axes, rows: List[Dict[str, str]],
                       names: Dict[str, str],
                       genes: List[Tuple[str, Optional[str]]],
                       meta: Dict[str, str], show_ylabel: bool = True,
                       draw_legend: bool = True,
                       row_slots: Optional[int] = None) -> None:
    """Draw one panel of the per-locus gene damage matrix."""
    n = len(rows)
    slots = n if row_slots is None else row_slots
    cell_w, cell_h = 0.92, 0.72
    for i, r in enumerate(rows):
        y = slots - 1 - i
        for k, (name, block) in enumerate(genes):
            st = r[name]
            ax.add_patch(Rectangle((k - cell_w / 2 + 0.03, y - cell_h / 2),
                                   cell_w - 0.06, cell_h,
                                   facecolor=STATUS_COLOR[st],
                                   edgecolor="#999999", lw=0.5))
            if block:
                txt = f"{r[name + '_stops']}/{r[name + '_fs']}"
            else:
                txt = "" if st == "present" else "none"
            ax.text(k, y, txt, ha="center", va="center", fontsize=7.5,
                    color="white" if st in ("disrupted", "present") else "#222222")
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.set_ylim(-0.8, slots - 0.4)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels([g for g, _ in genes], fontsize=10.5)
    row_y = [slots - 1 - i for i in range(n)]
    ax.set_yticks(row_y)
    ax.set_yticklabels([names.get(r["locus_id"], r["locus_id"])
                        for r in rows], fontsize=9.5)
    if show_ylabel:
        ax.set_ylabel(f"{meta['family_label']} provirus locus",
                      fontsize=11)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if draw_legend:
        handles = [Rectangle((0, 0), 1, 1, facecolor=STATUS_COLOR[s])
                   for s in ["present", "intact", "frameshifted",
                             "disrupted", "partial", "absent"]]
        ax.legend(handles, ["LTR present", "intact", "frameshifted",
                            "disrupted (premature stops)",
                            "partial (cov 0.2-0.8)", "absent (cov < 0.2)"],
                  loc="upper center", fontsize=8.5, frameon=False,
                  handlelength=1.2, handleheight=0.8,
                  bbox_to_anchor=(0.5, -0.055), ncol=3,
                  title="cell: premature stops / frameshift events",
                  title_fontsize=7.5)


def save_figure(fig: Figure, out_prefix: str, formats: List[str],
                dpi: int) -> None:
    """Save the figure in every requested format."""
    for fmt in formats:
        path = f"{out_prefix}.{fmt}"
        fig.savefig(path, dpi=dpi)
        logging.getLogger("map_gene_damage").info(f"Saved {path}")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Map ORF-block damage onto the provirus gene anatomy.")
    parser.add_argument("--orf-tsv", required=True,
                        help="ORF completeness TSV written by assess_orf.")
    parser.add_argument("--loci-tsv", required=True,
                        help="Loci TSV written by load_loci.")
    parser.add_argument("--names-tsv", default=None,
                        help="Optional locus_id -> label mapping TSV.")
    parser.add_argument("--int-family", default="HERVK-int",
                        help="Internal family gene_id; the built-in map "
                             "grades only HERVK-int.")
    parser.add_argument("--gene-map", default=None,
                        help="Per-family gene map TSV (gene, orf_block, "
                             "cons_start, cons_end; '# key: value' comments "
                             "carry family_label/int_len/ltr_label/ltr_len). "
                             "Default: the HERVK-K113-anchored map.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output gene damage TSV.")
    parser.add_argument("--out-prefix", required=True,
                        help="Output figure path prefix (without extension).")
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
    orf = read_tsv(args.orf_tsv)
    loci = read_tsv(args.loci_tsv)
    genes, cons_spans, meta = load_gene_map(args.gene_map)
    names: Dict[str, str] = {}
    if args.names_tsv:
        for r in read_tsv(args.names_tsv):
            names[r["locus_id"]] = r["copy_id"]
    rows = build_rows(orf, loci, genes)
    write_tsv(args.out_tsv, rows, genes)
    logger.info(f"wrote {args.out_tsv}")
    for name, _ in genes:
        c = Counter(r[name] for r in rows)
        logger.info(f"{name}: {dict(c)}")
    _rank = {"intact": 0, "present": 1, "frameshifted": 2,
             "disrupted": 3, "partial": 4, "absent": 5}
    rows = sorted(rows, key=lambda r: (
        tuple(_rank.get(r[name], 9) for name, _ in genes),
        sum(1 for name, blk in genes if blk and r[name] == "intact"),
        r["locus_id"]))
    max_rows = 18
    n_panels = max(1, -(-len(rows) // max_rows))
    rows_per_panel = -(-len(rows) // n_panels)
    fig_w = 11 if n_panels == 1 else 2.0 + 5.5 * n_panels
    fig = plt.figure(figsize=(fig_w, 9))
    gs = fig.add_gridspec(2, n_panels, height_ratios=[0.9, 5.5],
                          hspace=0.10, wspace=0.32)
    strip_axes: List[Axes] = []
    for pi in range(n_panels):
        ax_strip = fig.add_subplot(gs[0, pi])
        draw_anatomy_strip(ax_strip, genes, cons_spans, meta,
                           show_header=(pi == 0))
        strip_axes.append(ax_strip)
    matrix_axes: List[Axes] = []
    for pi in range(n_panels):
        ax = fig.add_subplot(gs[1, pi])
        chunk = rows[pi * rows_per_panel:(pi + 1) * rows_per_panel]
        draw_damage_matrix(ax, chunk, names, genes, meta,
                           show_ylabel=(pi == 0),
                           draw_legend=(pi == 0),
                           row_slots=rows_per_panel)
        matrix_axes.append(ax)
    fig.subplots_adjust(left=0.17 if n_panels == 1 else 1.6 / fig_w,
                        right=0.98, top=0.90, bottom=0.22)
    fig.canvas.draw()
    boxes: List[Tuple[Any, Any]] = []
    seen = set()
    for a in strip_axes + matrix_axes:
        for t in collect_text(fig, a):
            if id(t) in seen:
                continue
            seen.add(id(t))
            bb = get_bbox(t)
            if bb is None:
                continue
            if not all(v == v and abs(v) != float("inf")
                       for v in [bb.x0, bb.y0, bb.x1, bb.y1]):
                continue
            boxes.append((t, bb))
    ov: List[Tuple[str, str]] = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            t1, b1 = boxes[i]
            t2, b2 = boxes[j]
            if t1 is t2 or (t1.get_text() == "" and t2.get_text() == ""):
                continue
            if b1.overlaps(b2):
                ov.append((t1.get_text(), t2.get_text()))
    foreign: List[Tuple[str, str]] = []
    for a in matrix_axes:
        for other in strip_axes + matrix_axes:
            if other is a:
                continue
            ob = other.get_window_extent()
            for t in a.get_yticklabels():
                if not t.get_text():
                    continue
                bb = get_bbox(t)
                if bb is not None and bb.overlaps(ob):
                    foreign.append((t.get_text(), "into foreign axes"))
    fig_bb = fig.get_window_extent()
    off = [(t.get_text(),) for t, b in boxes
           if b.x0 < 2 or b.y0 < 2 or b.x1 > fig_bb.x1 - 2 or b.y1 > fig_bb.y1 - 2]
    logger.info("PROBE CLEAN" if not ov and not off and not foreign
                else f"OVERLAP {ov[:6]} OFF {off[:6]} FOREIGN {foreign[:6]}")
    save_figure(fig, args.out_prefix, formats, args.dpi)


if __name__ == "__main__":
    main()
