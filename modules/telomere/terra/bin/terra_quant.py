#!/usr/bin/env python3
"""Quantify TERRA transcription from RNA-seq BAMs on T2T-CHM13.

Implements the TERRA-QUANT quantification logic of Hsieh et al. (NAR 2025):
reads overlapping the published CHM13 TERRA transcription regions (Type I/II
chromosome-end regions split into subtelomeric and telomeric-repeat parts;
Type III interstitial telomeric sequence regions) are counted per region.
Total TERRA is the sum over Type I + Type II regions (subtelomeric + repeat
parts). Chromosome-end-specific TERRA uses only the subtelomeric part of
Type I/II regions, with the paper's per-end MAPQ cutoff (MAPQ >= 30 for
paired-end libraries, MAPQ = 255 for single-end libraries) to exclude
multi-mapping pure-repeat reads.

CPM is counts per million primary mapped alignments. The paper additionally
normalizes TERRA counts together with whole-gene counts via the YARN R
package across datasets; that cross-dataset step is not applied here.

Usage:
  python terra_quant.py -s S1=/path/S1.bam -s S2=/path/S2.bam \
      -a CHM13_terra_regions.tsv -o outdir/ \
      --stranded no --min-mapq 1 --per-end-mapq -1 \
      -f png -f pdf --dpi 300
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

try:
    from .LogUtil import setup_logger
    from .plot_util import normalize_formats, save_fig
except ImportError:
    from LogUtil import setup_logger
    from plot_util import normalize_formats, save_fig

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysam

logger = setup_logger("terra_quant", stream=sys.stdout)

REQUIRED_COLS = ("region_id", "chrom", "start", "end", "strand", "length",
                 "bioclass", "part", "end_id")
PER_END_MAPQ_PAIRED = 30
PER_END_MAPQ_SINGLE = 255
_SKIP_FLAGS = 0x4 | 0x100 | 0x800  # unmapped, secondary, supplementary
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
           "#E69F00", "#56B4E9", "#F0E442", "#000000"]

_RC: Dict[str, Any] = {
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
}


def load_regions(path: str) -> Tuple[List[Dict[str, Any]], Dict[str, List[Dict[str, Any]]]]:
    """Load the TERRA regions TSV into a list and a per-chromosome index.

    Returned regions carry 1-based ``start``/``end`` (as in the annotation)
    plus 0-based half-open ``start0``/``end0`` for pysam overlap tests.
    """
    regions: List[Dict[str, Any]] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in REQUIRED_COLS if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(
                f"TERRA annotation {path} is missing column(s) {missing}; "
                "use the CHM13_terra_regions.tsv built by "
                "Database/Reference/human/CHM13/TERRA/build_terra_regions.py")
        for i, row in enumerate(reader):
            reg = {
                "idx": i,
                "region_id": row["region_id"],
                "chrom": row["chrom"],
                "start": int(row["start"]),
                "end": int(row["end"]),
                "strand": row["strand"],
                "length": int(row["length"]),
                "bioclass": row["bioclass"],
                "part": row["part"],
                "end_id": row["end_id"],
            }
            reg["start0"] = reg["start"] - 1
            reg["end0"] = reg["end"]
            regions.append(reg)
    if not regions:
        raise ValueError(f"TERRA annotation {path} contains no regions")
    by_chrom: Dict[str, List[Dict[str, Any]]] = {}
    for reg in regions:
        by_chrom.setdefault(reg["chrom"], []).append(reg)
    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda r: r["start0"])
    return regions, by_chrom


def check_assembly(bam: pysam.AlignmentFile, regions: Sequence[Dict[str, Any]],
                   bam_path: str) -> None:
    """Fail fast when the annotation does not fit the BAM's reference contigs.

    TERRA regions are CHM13 coordinates; using them on another assembly
    (e.g. GRCh38/GRCm39) would count the wrong loci silently. Missing
    chromosomes or regions extending past the contig length raise.
    """
    lengths = dict(zip(bam.references, bam.lengths))
    missing = sorted({r["chrom"] for r in regions} - set(lengths))
    if missing:
        raise ValueError(
            f"TERRA annotation chromosomes absent from BAM {bam_path}: "
            f"{missing[:5]}; the annotation is T2T-CHM13 coordinates, so the "
            "BAM must be aligned to T2T-CHM13.")
    over = [(r["region_id"], r["chrom"], r["end"], lengths[r["chrom"]])
            for r in regions if r["end"] > lengths[r["chrom"]]]
    if over:
        rid, chrom, end, clen = over[0]
        raise ValueError(
            f"TERRA region {rid} ends at {chrom}:{end} but BAM {bam_path} "
            f"contig {chrom} is only {clen} bp — BAM and annotation are from "
            "different assemblies (annotation is T2T-CHM13).")


def _strand_ok(stranded: str, read_reverse: bool, feat_strand: str) -> bool:
    """Whether a read passes the library strandedness check (htseq -s rules)."""
    if stranded == "no":
        return True
    feat_rev = feat_strand == "-"
    return (read_reverse == feat_rev) if stranded == "yes" else (read_reverse != feat_rev)


def _detect_paired(bam_path: str, threads: int = 1) -> bool:
    """Whether the BAM looks paired-end (peek the first reads for flag 0x1)."""
    bam = pysam.AlignmentFile(bam_path, "rb", threads=max(1, threads))
    paired = False
    for i, a in enumerate(bam.fetch(until_eof=True)):
        if a.flag & 0x1:
            paired = True
            break
        if i >= 2000:
            break
    bam.close()
    return paired


def scan_bam(bam_path: str, regions: Sequence[Dict[str, Any]],
             by_chrom: Dict[str, List[Dict[str, Any]]], stranded: str,
             min_mapq: int, per_end_mapq_arg: int,
             threads: int = 1) -> Dict[str, Any]:
    """Count TERRA-region-overlapping primary alignments in one BAM.

    Returns per-region counts (``min_mapq`` filter) and per-end counts
    (``per_end_mapq`` filter; auto = 30 paired / 255 single when negative),
    plus primary mapped alignments for CPM.
    """
    paired = _detect_paired(bam_path, threads)
    per_end_mapq = (per_end_mapq_arg if per_end_mapq_arg >= 0 else
                    (PER_END_MAPQ_PAIRED if paired else PER_END_MAPQ_SINGLE))

    bam = pysam.AlignmentFile(bam_path, "rb", threads=max(1, threads))
    if not bam.has_index():
        raise ValueError(
            f"BAM {bam_path} has no index (.bai/.csi); index it (samtools index) "
            "so region overlap iteration is possible.")
    check_assembly(bam, regions, bam_path)

    n_reg = len(regions)
    counts = [0] * n_reg
    counts_pend = [0] * n_reg
    mapped_reads = 0
    counted_reads = 0

    for a in bam.fetch(until_eof=True):
        if a.flag & _SKIP_FLAGS:
            continue
        mapped_reads += 1
        if a.mapping_quality < min_mapq:
            continue
        counted_reads += 1
        regs = by_chrom.get(a.reference_name)
        if not regs:
            continue
        rstart = a.reference_start
        rend = a.reference_end if a.reference_end is not None else rstart
        read_rev = a.is_reverse
        high_mapq = a.mapping_quality >= per_end_mapq
        for reg in regs:
            if reg["start0"] >= rend:
                break
            if reg["end0"] <= rstart:
                continue
            if not _strand_ok(stranded, read_rev, reg["strand"]):
                continue
            counts[reg["idx"]] += 1
            if high_mapq:
                counts_pend[reg["idx"]] += 1
    bam.close()
    return {
        "counts": counts,
        "counts_pend": counts_pend,
        "mapped_reads": mapped_reads,
        "counted_reads": counted_reads,
        "paired": paired,
        "per_end_mapq": per_end_mapq,
    }


def _write_tsv(path: str, columns: Sequence[str], rows: Sequence[Dict[str, Any]]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in columns})


def _cpm(count: int, mapped: int) -> float:
    return round(count / mapped * 1e6, 4) if mapped else 0.0


def _design_sample_map(design: Optional[Dict]) -> Tuple[List[str], Dict[str, str]]:
    """Flattened comparisons design -> (control-first order, sample->group)."""
    order: List[str] = []
    group_of: Dict[str, str] = {}
    for comp in (design or {}).values():
        if not isinstance(comp, dict):
            continue
        cg = comp.get("control_group_name") or "control"
        eg = comp.get("experimental_group_name") or "experiment"
        for s in comp.get("control_samples") or []:
            if s not in group_of:
                group_of[s] = cg
                order.append(s)
        for s in comp.get("experimental_samples") or []:
            if s not in group_of:
                group_of[s] = eg
                order.append(s)
    return order, group_of


def _order_samples(samples: Sequence[str], design: Optional[Dict]) -> List[str]:
    order, _ = _design_sample_map(design)
    rank = {s: i for i, s in enumerate(order)}
    return sorted(samples, key=lambda s: (rank.get(s, len(rank)), s))


def _natural_end_key(end_id: str) -> Tuple[int, str, str]:
    m = re.match(r"chr(?:(\d+)|(X)|(Y))([pq])", end_id)
    if not m:
        return (999, end_id, end_id)
    num = int(m.group(1)) if m.group(1) else (100 if m.group(2) else 101)
    return (num, m.group(4), end_id)


def plot_summary(outdir: str, samples: Sequence[str], summary_rows: Dict[str, Dict[str, Any]],
                 by_end_rows: Dict[Tuple[str, str], Dict[str, Any]],
                 end_ids: Sequence[str], design: Optional[Dict],
                 formats: Sequence[str], dpi: int) -> List[str]:
    """Combined multi-sample figure: total TERRA CPM, composition, per-end heatmap."""
    ordered = _order_samples(samples, design)
    _, group_of = _design_sample_map(design)
    color_of: Dict[str, str] = {}
    colors: List[str] = []
    for s in ordered:
        key = group_of.get(s, s)
        if key not in color_of:
            color_of[key] = PALETTE[len(color_of) % len(PALETTE)]
        colors.append(color_of[key])

    ends = sorted(end_ids, key=_natural_end_key)
    n_ends = max(1, len(ends))
    with plt.rc_context(_RC):
        fig = plt.figure(figsize=(9.5, 3.4 + 0.19 * n_ends))
        gs = fig.add_gridspec(2, 2, height_ratios=[1.8, max(1.5, 0.19 * n_ends)],
                              hspace=0.34, wspace=0.30)

        ax_a = fig.add_subplot(gs[0, 0])
        vals = [float(summary_rows[s].get("total_terra_cpm", 0.0)) for s in ordered]
        xs = np.arange(len(ordered))
        ax_a.bar(xs, vals, color=colors, width=0.7)
        ax_a.set_xticks(xs)
        ax_a.set_xticklabels(ordered, rotation=45, ha="right")
        ax_a.set_ylabel("TERRA CPM")
        ax_a.set_title("Total TERRA (Type I + II, subtelo + repeat)")

        ax_b = fig.add_subplot(gs[0, 1])
        parts = [("terminal_subtelo_cpm", "terminal subtelomeric", "#0072B2"),
                 ("terminal_repeat_cpm", "terminal repeat", "#D55E00"),
                 ("its_cpm", "ITS (Type III)", "#009E73")]
        bottom = np.zeros(len(ordered))
        for col, lab, colr in parts:
            v = np.array([float(summary_rows[s].get(col, 0.0)) for s in ordered])
            ax_b.bar(xs, v, bottom=bottom, color=colr, width=0.7, label=lab)
            bottom += v
        ax_b.set_xticks(xs)
        ax_b.set_xticklabels(ordered, rotation=45, ha="right")
        ax_b.set_ylabel("TERRA CPM")
        ax_b.set_title("TERRA composition by region class", pad=24)
        ax_b.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0),
                    ncol=3, fontsize=8)

        ax_c = fig.add_subplot(gs[1, :])
        if ends:
            mat = np.zeros((len(ends), len(ordered)))
            for i, eid in enumerate(ends):
                for j, s in enumerate(ordered):
                    row = by_end_rows.get((s, eid), {})
                    mat[i, j] = float(row.get("subtelo_cpm_per_end", 0.0))
            im = ax_c.imshow(np.log1p(mat), aspect="auto", cmap="magma",
                             interpolation="nearest")
            ax_c.set_xticks(np.arange(len(ordered)))
            ax_c.set_xticklabels(ordered, rotation=45, ha="right")
            ax_c.set_yticks(np.arange(len(ends)))
            ax_c.set_yticklabels(ends, fontsize=7)
            ax_c.set_title("Per-chromosome-end TERRA (subtelomeric CPM, log1p)")
            cb = fig.colorbar(im, ax=ax_c, fraction=0.025, pad=0.01)
            cb.set_label("log1p(CPM)")
        else:
            ax_c.axis("off")
            ax_c.text(0.5, 0.5, "no chromosome-end TERRA regions annotated",
                      ha="center", va="center", transform=ax_c.transAxes)
        return save_fig(fig, os.path.join(outdir, "terra_summary"),
                        formats, dpi=dpi)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="Quantify TERRA from CHM13-aligned RNA-seq BAMs using the "
                    "TERRA-QUANT CHM13 TERRA transcription regions.")
    ap.add_argument("-s", "--sample", action="append", required=True,
                    metavar="LABEL=BAM", help="Sample label and BAM path (repeatable)")
    ap.add_argument("-a", "--annotation", required=True,
                    help="TERRA regions TSV (CHM13_terra_regions.tsv)")
    ap.add_argument("-o", "--outdir", required=True, help="Output directory")
    ap.add_argument("--stranded", choices=["no", "yes", "reverse"], default="no",
                    help="RNA-seq library strandedness (htseq -s semantics)")
    ap.add_argument("--min-mapq", type=int, default=1,
                    help="Minimum MAPQ for total TERRA counting (default 1)")
    ap.add_argument("--per-end-mapq", type=int, default=-1,
                    help="MAPQ cutoff for per-end subtelomeric counts; "
                         "-1 = auto (30 paired-end, 255 single-end)")
    ap.add_argument("-f", "--format", action="append", default=None,
                    help="Figure format (repeatable; default png)")
    ap.add_argument("--dpi", type=int, default=300, help="Raster figure DPI")
    ap.add_argument("-D", "--design", default="",
                    help="Flattened comparisons design JSON (sample order/colors)")
    ap.add_argument("-t", "--threads", type=int, default=1, help="pysam threads")
    ap.add_argument("-l", "--log", default="", help="Optional log file path")
    args = ap.parse_args(argv)

    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
        logger_outer = setup_logger("terra_quant", log_file=args.log, stream=sys.stdout)
    else:
        logger_outer = logger
    logger_outer.info("Start TERRA quantification")

    samples: List[str] = []
    bams: Dict[str, str] = {}
    for item in args.sample:
        if "=" not in item:
            raise SystemExit(f"--sample must be LABEL=BAM, got '{item}'")
        label, path = item.split("=", 1)
        if label in bams:
            raise SystemExit(f"duplicate sample label '{label}'")
        if not os.path.exists(path):
            raise SystemExit(f"BAM not found for sample {label}: {path}")
        samples.append(label)
        bams[label] = path

    design = None
    if args.design:
        try:
            design = json.loads(args.design)
        except json.JSONDecodeError as e:
            raise SystemExit(f"--design is not valid JSON ({e})")

    os.makedirs(args.outdir, exist_ok=True)
    regions, by_chrom = load_regions(args.annotation)
    logger_outer.info(
        f"Loaded {len(regions)} TERRA regions across "
        f"{len({r['end_id'] for r in regions if r['bioclass'] != 'Type_III'})} "
        f"chromosome ends; samples={len(samples)}")

    region_rows: List[Dict[str, Any]] = []
    by_end_rows: Dict[Tuple[str, str], Dict[str, Any]] = {}
    summary_rows: Dict[str, Dict[str, Any]] = {}
    terminal = [r for r in regions if r["bioclass"] in ("Type_I", "Type_II")]
    its = [r for r in regions if r["bioclass"] == "Type_III"]
    ends: List[str] = []
    for r in terminal:
        if r["end_id"] not in ends:
            ends.append(r["end_id"])

    for s in samples:
        res = scan_bam(bams[s], regions, by_chrom, args.stranded,
                       args.min_mapq, args.per_end_mapq, args.threads)
        counts = res["counts"]
        counts_pend = res["counts_pend"]
        mapped = res["mapped_reads"]
        logger_outer.info(
            f"{s}: mapped_primary={mapped} counted={res['counted_reads']} "
            f"paired={res['paired']} per_end_mapq={res['per_end_mapq']}")

        per_end_acc: Dict[str, Dict[str, int]] = {
            e: {"sub_total": 0, "sub_pend": 0, "rep_total": 0} for e in ends}
        for reg in regions:
            i = reg["idx"]
            c = counts[i]
            cp = counts_pend[i]
            region_rows.append({
                "sample": s, "region_id": reg["region_id"], "chrom": reg["chrom"],
                "start": reg["start"], "end": reg["end"], "strand": reg["strand"],
                "length": reg["length"], "bioclass": reg["bioclass"],
                "part": reg["part"], "end_id": reg["end_id"],
                "count": c, "cpm": _cpm(c, mapped),
                "count_per_end": cp, "cpm_per_end": _cpm(cp, mapped),
            })
            if reg["bioclass"] in ("Type_I", "Type_II"):
                acc = per_end_acc[reg["end_id"]]
                if reg["part"] == "subtelo":
                    acc["sub_total"] += c
                    acc["sub_pend"] += cp
                elif reg["part"] == "repeat":
                    acc["rep_total"] += c
        for e in ends:
            acc = per_end_acc[e]
            bioclass = "Type_II" if e in ("chr10p", "chr17p") else "Type_I"
            by_end_rows[(s, e)] = {
                "sample": s, "end_id": e, "bioclass": bioclass,
                "subtelo_count": acc["sub_total"],
                "subtelo_cpm": _cpm(acc["sub_total"], mapped),
                "subtelo_count_per_end": acc["sub_pend"],
                "subtelo_cpm_per_end": _cpm(acc["sub_pend"], mapped),
                "repeat_count": acc["rep_total"],
                "repeat_cpm": _cpm(acc["rep_total"], mapped),
            }

        tot_count = sum(counts[r["idx"]] for r in terminal)
        sub_count = sum(counts[r["idx"]] for r in terminal if r["part"] == "subtelo")
        rep_count = sum(counts[r["idx"]] for r in terminal if r["part"] == "repeat")
        its_count = sum(counts[r["idx"]] for r in its)
        summary_rows[s] = {
            "sample": s,
            "mapped_reads": mapped,
            "counted_reads": res["counted_reads"],
            "paired": str(res["paired"]).lower(),
            "per_end_mapq": res["per_end_mapq"],
            "stranded": args.stranded,
            "total_terra_count": tot_count,
            "total_terra_cpm": _cpm(tot_count, mapped),
            "terminal_subtelo_count": sub_count,
            "terminal_subtelo_cpm": _cpm(sub_count, mapped),
            "terminal_repeat_count": rep_count,
            "terminal_repeat_cpm": _cpm(rep_count, mapped),
            "its_count": its_count,
            "its_cpm": _cpm(its_count, mapped),
        }

    region_cols = ("sample", "region_id", "chrom", "start", "end", "strand",
                   "length", "bioclass", "part", "end_id",
                   "count", "cpm", "count_per_end", "cpm_per_end")
    end_cols = ("sample", "end_id", "bioclass", "subtelo_count", "subtelo_cpm",
                "subtelo_count_per_end", "subtelo_cpm_per_end",
                "repeat_count", "repeat_cpm")
    summary_cols = ("sample", "mapped_reads", "counted_reads", "paired",
                    "per_end_mapq", "stranded", "total_terra_count",
                    "total_terra_cpm", "terminal_subtelo_count",
                    "terminal_subtelo_cpm", "terminal_repeat_count",
                    "terminal_repeat_cpm", "its_count", "its_cpm")

    _write_tsv(os.path.join(args.outdir, "terra_region_counts.tsv"),
               region_cols, region_rows)
    _write_tsv(os.path.join(args.outdir, "terra_by_end.tsv"), end_cols,
               [by_end_rows[(s, e)] for s in samples for e in
                sorted(ends, key=_natural_end_key)])
    _write_tsv(os.path.join(args.outdir, "terra_summary.tsv"), summary_cols,
               [summary_rows[s] for s in samples])

    fmts = normalize_formats(args.format)
    written = plot_summary(args.outdir, samples, summary_rows, by_end_rows,
                           ends, design, fmts, args.dpi)
    logger_outer.info(f"Wrote tables and {len(written)} figure file(s) to {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
