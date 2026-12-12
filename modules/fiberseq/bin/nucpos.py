#!/usr/bin/env python3
"""Nucleosome positioning analysis around anchors (TSS or peak centers).

Collects nucleosome centers per fiber in a window around each anchor,
assigns each nucleosome to a relative slot (i-th nearest upstream/downstream
of the anchor), and computes per-slot mean offset (phasing) and complete-fiber offset
dispersion (phasing decay), following the analysis in Cell Rep Methods
2024 [1].

Usage:
    python nucpos.py -a anchors.bed --nuc sample.nuc.bed.gz \
        -o results/sample/nucpos --sample sample
    python nucpos.py --gtf genes.gtf --anchor tss --nuc sample.nuc.bed.gz -o out/
"""
from __future__ import annotations

import argparse
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import (  # noqa: E402
    ChromSweep,
    PlotFormat,
    VALID_FORMATS,
    read_bed,
    setup_logger,
    write_tsv,
)


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("NucPos", log_file=str(log_file))
    else:
        lg = setup_logger("NucPos")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()


def tss_anchors_from_gtf(gtf: str) -> List[Tuple[str, int, str, str]]:
    """Return (chrom, tss, strand, gene_symbol) for every gene in the GTF."""
    out = []
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = {}
            for kv in f[8].split(";"):
                kv = kv.strip()
                if not kv:
                    continue
                parts = kv.split(None, 1)
                if len(parts) == 2:
                    attrs[parts[0]] = parts[1].strip('"')
            strand = f[6]
            tss = int(f[3]) - 1 if strand != "-" else int(f[4])
            out.append((f[0], tss, strand, attrs.get("gene_name", attrs.get("gene_id", "."))))
    return out


def slot_offsets(nuc_ov, chrom: str, center: int, max_slots: int,
                 max_reach: int) -> Tuple[Dict[int, List[int]], int,
                                          List[List[Tuple[int, int]]]]:
    """Per-slot nucleosome-center offsets for one anchor.

    nuc_ov: nucleosome records overlapping [center-max_reach, center+max_reach]
    (streamed by the sweep, not indexed from a whole-file list).
    Returns (slots, n_fibers, fiber_groups): slot -> offsets, the fiber
    count, and one (slot, offset) list per fiber-side.
    """
    per_fiber: Dict[str, List[int]] = defaultdict(list)
    for r in nuc_ov:
        if r.chrom != chrom:
            continue
        for bs, be in r.blocks:
            mid = (bs + be) // 2
            if center - max_reach <= mid <= center + max_reach:
                per_fiber[r.name].append(mid)
    slots: Dict[int, List[int]] = defaultdict(list)
    groups: List[List[Tuple[int, int]]] = []
    for centers in per_fiber.values():
        centers.sort()
        up = [c for c in centers if c < center]
        dn = [c for c in centers if c >= center]
        up.reverse()
        up_pairs: List[Tuple[int, int]] = []
        dn_pairs: List[Tuple[int, int]] = []
        for i, c in enumerate(up[:max_slots], start=1):
            slots[-i].append(c - center)
            up_pairs.append((-i, c - center))
        for i, c in enumerate(dn[:max_slots], start=1):
            slots[i].append(c - center)
            dn_pairs.append((i, c - center))
        if up_pairs:
            groups.append(up_pairs)
        if dn_pairs:
            groups.append(dn_pairs)
    return slots, len(per_fiber), groups


def _offsets_by_slot_complete(
    fiber_groups: List[List[Tuple[int, int]]],
    upstream_nucs: int,
    downstream_nucs: int,
) -> Dict[int, List[int]]:
    """Pool offsets per slot over complete fiber-sides only.

    Each group holds one fiber-side's (slot, offset) pairs. A fiber-side is
    complete when it carries a nucleosome at every requested slot on its
    side, so the same fibers contribute to every slot and per-slot
    dispersion is comparable across slots. Returns slot -> offsets.
    """
    full: Dict[int, List[int]] = defaultdict(list)
    for pairs in fiber_groups:
        need = upstream_nucs if pairs[0][0] < 0 else downstream_nucs
        if len(pairs) < need:
            continue
        for s, o in pairs:
            if -upstream_nucs <= s <= downstream_nucs:
                full[s].append(o)
    return full


def load_anchor_rows(args: argparse.Namespace) -> List[Dict[str, Any]]:
    """Load anchor rows from the GTF or anchor BED named by *args*.

    *args.gtf* takes precedence over *args.anchors*; the loaded count is
    logged. Returns one chrom/center/name/strand dict per anchor.
    """
    if args.gtf is not None:
        anchors = tss_anchors_from_gtf(str(args.gtf))
        anchor_rows = [
            {"chrom": c, "center": t, "name": sym, "strand": st}
            for c, t, st, sym in anchors
        ]
    else:
        anchor_rows = []
        for r in read_bed(str(args.anchors)):
            anchor_rows.append({
                "chrom": r.chrom,
                "center": (r.start + r.end) // 2,
                "name": r.name,
                "strand": r.strand,
            })
    logger.info(f"Loaded {len(anchor_rows)} anchors")
    return anchor_rows


def compute_slot_rows(
    args: argparse.Namespace,
    anchor_rows: List[Dict[str, Any]],
) -> Tuple[Dict[int, List[int]], Dict[int, List[int]], List[int],
           List[List[object]]]:
    """Sweep the nucleosome BED and collect per-anchor slot offsets.

    *args* supplies the slot counts, the min_fibers cutoff and the nuc BED
    path; *anchor_rows* comes from :func:`load_anchor_rows`.

    Returns (all_slots, all_full, anchor_counts, rows): slot -> offsets over
    the kept anchors, slot -> offsets over complete fiber-sides only, the
    fiber count per kept anchor, and the per-anchor TSV rows.
    """
    max_slots = max(args.upstream_nucs, args.downstream_nucs)
    max_reach = (max_slots + 1) * 300
    sweep = ChromSweep(
        [str(args.nuc)],
        [(a["chrom"], max(0, a["center"] - max_reach), a["center"] + max_reach)
         for a in anchor_rows],
    )
    all_slots: Dict[int, List[int]] = defaultdict(list)
    all_full: Dict[int, List[int]] = defaultdict(list)
    anchor_counts = []
    rows = []
    for k, (chrom, ws, we), ov in sweep.advance():
        a = anchor_rows[k]
        slots, nfibers, fiber_groups = slot_offsets(
            ov[0], a["chrom"], a["center"], max_slots, max_reach)
        if nfibers < args.min_fibers:
            continue
        anchor_counts.append(nfibers)
        full_slots = _offsets_by_slot_complete(
            fiber_groups, args.upstream_nucs, args.downstream_nucs)
        for s, foffs in full_slots.items():
            all_full[s].extend(foffs)
        for slot, offsets in sorted(slots.items()):
            if slot < -args.upstream_nucs or slot > args.downstream_nucs:
                continue
            all_slots[slot].extend(offsets)
            foffs = full_slots.get(slot, [])
            rows.append([
                a["chrom"], a["center"], a["name"], a["strand"], slot,
                nfibers, len(offsets),
                round(float(np.mean(offsets)), 2),
                round(float(np.std(offsets)), 2),
                round(float(np.std(foffs)), 2) if foffs else float("nan"),
            ])
    return all_slots, all_full, anchor_counts, rows


def build_summary_rows(all_slots: Dict[int, List[int]],
                       all_full: Dict[int, List[int]]) -> List[List[object]]:
    """Aggregate slot offsets into one summary row per slot.

    *all_slots* maps a slot number to every offset observed for it, *all_full*
    to the offsets of complete fiber-sides only (see
    _offsets_by_slot_complete). Returns the rows (slot, n_obs, mean, median,
    sd, n_full, sd_full) sorted by slot; sd_full is NaN when a slot has no
    complete fiber-side.
    """
    summary_rows = []
    for slot in sorted(all_slots):
        offs = np.array(all_slots[slot], dtype=float)
        full = np.array(all_full.get(slot, []), dtype=float)
        summary_rows.append([
            slot, len(offs), round(float(np.mean(offs)), 2),
            round(float(np.median(offs)), 2), round(float(np.std(offs)), 2),
            len(full),
            round(float(np.std(full)), 2) if len(full) else float("nan"),
        ])
    return summary_rows


def build_box_rows(all_slots: Dict[int, List[int]]) -> List[Dict[str, float]]:
    """Per-slot boxplot statistics over all pooled offset observations.

    Quartiles from every offset kept for the slot; whiskers reach the most
    extreme observation within 1.5xIQR. Returns bxp-ready dicts.
    """
    rows = []
    for slot in sorted(all_slots):
        vals = np.asarray(all_slots[slot], dtype=float)
        q1, med, q3 = (float(v) for v in np.percentile(vals, [25, 50, 75]))
        lo, hi = q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)
        inl = vals[(vals >= lo) & (vals <= hi)]
        rows.append({
            "label": str(slot), "med": med, "q1": q1, "q3": q3,
            "whislo": float(inl.min()), "whishi": float(inl.max()),
        })
    return rows


def write_offset_tables(
    args: argparse.Namespace,
    rows: List[List[object]],
    summary_rows: List[List[object]],
) -> Tuple[Path, Path]:
    """Write the per-anchor and per-slot offset TSVs into *args.outdir*.

    *rows* are the per-anchor rows, *summary_rows* the output of
    :func:`build_summary_rows`. Returns (per_anchor_tsv, summary_tsv).
    """
    args.outdir.mkdir(parents=True, exist_ok=True)
    per_anchor_tsv = args.outdir / f"{args.sample}.nuc_offset_per_anchor.tsv"
    write_tsv(str(per_anchor_tsv),
              ["chrom", "center", "anchor", "strand", "slot", "n_fibers",
               "n_obs", "mean_offset", "sd_offset", "sd_full"], rows)

    summary_tsv = args.outdir / f"{args.sample}.nuc_offset_summary.tsv"
    write_tsv(str(summary_tsv),
              ["slot", "n_obs", "mean_offset", "median_offset", "sd_offset",
               "n_full", "sd_full"],
              summary_rows)
    return per_anchor_tsv, summary_tsv


def run(args: argparse.Namespace) -> int:
    anchor_rows = load_anchor_rows(args)
    all_slots, all_full, anchor_counts, rows = compute_slot_rows(
        args, anchor_rows)
    if not all_slots:
        logger.error(f"No anchor passed min_fibers={args.min_fibers}; no outputs")
        return 1
    summary_rows = build_summary_rows(all_slots, all_full)
    box_rows = build_box_rows(all_slots)
    per_anchor_tsv, summary_tsv = write_offset_tables(args, rows, summary_rows)
    _plot(args, summary_rows, box_rows,
          image_formats=args.formats if args.formats else ["pdf"],
          dpi=args.dpi)
    logger.info(f"Anchors used: {len(anchor_counts)}; wrote {per_anchor_tsv}, {summary_tsv}")
    return 0


def _layout_figure() -> Tuple[Any, Any]:
    """Create the Agg-backed two-panel figure layout.

    Returns (fig, axes): axes[0] is the positioning panel, axes[1] the
    phasing-decay panel.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    return fig, axes


def _draw_positioning_panel(ax: Any, box_rows: List[Dict[str, float]],
                            slots: List[int], meds: List[float]) -> None:
    """Draw boxplot, median line and zero reference of the positioning panel.

    *box_rows* holds precomputed per-slot box statistics (see
    build_box_rows), *slots* the x positions, *meds* the median-offset line.
    Returns None.
    """
    ax.bxp(box_rows, positions=slots, widths=0.5, showfliers=False,
           medianprops={"color": "#c0392b"})
    ax.plot(slots, meds, "o-", color="#2c3e50", ms=4)
    ax.axhline(0, ls="--", lw=0.8, color="grey")


def _annotate_positioning_panel(ax: Any, sample: str) -> None:
    """Set axis labels and title of the positioning panel for *sample*.

    Returns None.
    """
    ax.set_xlabel("nucleosome slot relative to anchor (0 = anchor, ±1 = nearest)")
    ax.set_ylabel("median offset from anchor (bp)")
    ax.set_title(f"{sample} nucleosome positioning")


def _draw_decay_panel(ax: Any, slots: List[int], sds: List[float]) -> None:
    """Draw upstream/downstream offset-SD curves of the phasing-decay panel.

    *slots* gives the signed slot numbers, *sds* the matching complete-fiber
    offset standard deviations (NaN entries skipped). Returns None.
    """
    dn = [(s, sd) for s, sd in zip(slots, sds) if s > 0 and not np.isnan(sd)]
    up = [(-s, sd) for s, sd in zip(slots, sds) if s < 0 and not np.isnan(sd)]
    ax.plot([s for s, _ in dn], [sd for _, sd in dn], "o-",
            color="#8e44ad", ms=4, label="downstream")
    ax.plot([s for s, _ in up], [sd for _, sd in up], "s--",
            color="#e67e22", ms=4, label="upstream")
    ax.legend(frameon=False)


def _annotate_decay_panel(ax: Any) -> None:
    """Set axis labels and title of the phasing-decay panel. Returns None."""
    ax.set_xlabel("|slot| distance to anchor")
    ax.set_ylabel("complete-fiber offset SD (bp)")
    ax.set_title("phasing decay")


def _save_figure(fig: Any, out_base: Path, image_formats: List[PlotFormat],
                 dpi: int) -> None:
    """Save *fig* as *out_base* in every requested format, then close it.

    *dpi* applies to raster formats only. Returns None.
    """
    import matplotlib.pyplot as plt
    for fmt in image_formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Saved {out_path}")
    plt.close(fig)


def _plot(args, summary_rows, box_rows,
          image_formats: Optional[List[PlotFormat]] = None,
          dpi: int = 300) -> None:
    """Save the nucleosome positioning/phasing figure.

    image_formats : List[str], optional
        Save formats. Default ``["pdf"]``.
    """
    if image_formats is None:
        image_formats = ["pdf"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")

    slots = [r[0] for r in summary_rows]
    meds = [r[3] for r in summary_rows]
    sds = [r[6] for r in summary_rows]

    fig, axes = _layout_figure()
    _draw_positioning_panel(axes[0], box_rows, slots, meds)
    _annotate_positioning_panel(axes[0], args.sample)
    _draw_decay_panel(axes[1], slots, sds)
    _annotate_decay_panel(axes[1])
    fig.tight_layout()
    out_base = args.outdir / f"{args.sample}.nucpos"
    _save_figure(fig, out_base, image_formats, dpi)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="nucpos.py",
        description="Nucleosome positioning/phasing analysis around anchors.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("-a", "--anchors", type=Path,
                     help="anchor BED (center of each interval used as anchor)")
    src.add_argument("-g", "--gtf", type=Path,
                     help="GTF to derive TSS anchors (use with --anchor tss)")
    p.add_argument("--anchor", type=str, default="tss", choices=["tss", "bed"],
                   help="anchor source semantics")
    p.add_argument("-u", "--nuc", type=Path, required=True, help="nucleosome BED12 (.bed.gz)")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="output directory")
    p.add_argument("--sample", type=str, default="sample", help="sample name prefix")
    p.add_argument("-5", "--upstream-nucs", type=int, default=5, help="slots upstream")
    p.add_argument("-3", "--downstream-nucs", type=int, default=5, help="slots downstream")
    p.add_argument("-i", "--min-fibers", type=int, default=10,
                   help="minimum fibers per anchor to include")
    p.add_argument("-f", "--format", action="append", dest="formats",
                   metavar="FMT",
                   help="Image format (png/pdf/svg/...). Repeatable. "
                        "Default: pdf.")
    p.add_argument("--dpi", type=int, default=300,
                   help="figure dpi (raster formats only)")
    p.add_argument("-l", "--log", type=Path, default=None,
                   help="log file path (default: log to stdout)")
    p.add_argument("-n", "--dry-run", action="store_true", help="only log the plan")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    logger = _get_logger(args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if args.gtf is None and args.anchors is None:
        logger.error("provide --anchors or --gtf")
        return 1
    for f in filter(None, [args.gtf, args.anchors, args.nuc]):
        if not Path(f).exists():
            logger.error(f"input not found: {f}")
            return 1
    if args.dry_run:
        logger.info(f"[DRY-RUN] would analyze nucleosome positioning -> {args.outdir}")
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
