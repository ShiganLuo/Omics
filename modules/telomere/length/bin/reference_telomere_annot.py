#!/usr/bin/env python3
"""Reference telomere annotation: terminal tracts, per-arm lengths, ITS blacklist.

Scans a reference genome FASTA genome-wide for telomeric repeat tracts
(CCN TTAGGG/CCCTAA clusters) and classifies each tract as:

  - terminal: touches a chromosome end (within --end_proximity bp) -> the
    reference telomere of that chromosome arm
  - interstitial (ITS): everything else -> blacklist for read-level filtering

Outputs are shared by the other length-module methods:
  - <ref>_ref_arm_telomeres.tsv  per-arm reference telomere lengths
    (arm_id = <chrom_label>:5end/:3end; used by scan_assembly_telomere.py
    for sample-vs-reference comparison)
  - <ref>_its_blacklist.bed      interstitial telomeric tracts
  - <ref>_genome_size.txt        genome size in bp (used by
    read_density_telomere.py for coverage normalization)
  - <ref>_genome_tel_gc_length.txt  cumulative bp of 100-bp windows with
    GC content 48-52% (TelSeq genome length at telomeric GC; used by
    telseq_telomere.py)

Usage:
    python reference_telomere_annot.py --fasta ref.fa --ref_name Mmul_T2T \
        --output_dir results/
"""
from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

try:
    from .LogUtil import setup_logger
    from .plot_util import save_fig
except ImportError:
    from LogUtil import setup_logger
    from plot_util import save_fig

logger = setup_logger("reference_telomere_annot", stream=sys.stdout)

TEL_PATTERN = re.compile(r"(CCCTAA|TTAGGG)")
CHROM_LABEL_PATTERN = re.compile(r"chromosome\s+([A-Za-z0-9]+)")
DEFAULT_END_PROXIMITY = 500
DEFAULT_MIN_TRACT = 100
DEFAULT_MAX_GAP = 30
TEL_GC_WINDOW = 100
TEL_GC_LOWER = 0.48
TEL_GC_UPPER = 0.52


def genome_length_at_tel_gc(records: List[Tuple[str, str, str]],
                            window: int = TEL_GC_WINDOW,
                            gc_lower: float = TEL_GC_LOWER,
                            gc_upper: float = TEL_GC_UPPER) -> int:
    """Cumulative bp of non-overlapping windows whose GC is in [lower, upper).

    Mirrors the TelSeq genome-length-at-telomeric-GC constant (Ding et al.,
    NAR 2014: 332,720,800 bp for human 100-bp reads) computed from the
    reference itself, so non-human genomes use their own value.
    """
    import numpy as np

    kept = 0
    for _seqname, _label, seq in records:
        n = (len(seq) // window) * window
        if n <= 0:
            continue
        arr = np.frombuffer(seq[:n].encode("ascii", "ignore"), dtype=np.uint8)
        arr = arr.reshape(-1, window)
        gc = ((arr == ord("G")) | (arr == ord("C"))).sum(axis=1) / window
        kept += int(((gc >= gc_lower) & (gc < gc_upper)).sum()) * window
    return kept


@dataclass
class TelTract:
    """One telomeric repeat tract on the reference."""
    seqname: str
    start: int
    end: int
    tel_bases: int
    motif: str
    is_terminal: bool
    dist_to_end: int
    near_end: str  # "5end" / "3end" / "" (interstitial)


def parse_fasta(fasta_path: str) -> List[Tuple[str, str, str]]:
    """Stream FASTA -> list of (seqname, chrom_label, sequence_upper).

    chrom_label is parsed from the header description ("chromosome 1" -> "chr1");
    falls back to the seqname when no description match.
    """
    records: List[Tuple[str, str, str]] = []
    name: Optional[str] = None
    label = ""
    seq_parts: List[str] = []

    def _flush():
        if name is not None:
            records.append((name, label, "".join(seq_parts).upper()))

    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                _flush()
                header = line[1:].strip()
                name = header.split()[0]
                m = CHROM_LABEL_PATTERN.search(header)
                label = f"chr{m.group(1)}" if m else name
                seq_parts = []
            else:
                seq_parts.append(line.strip())
    _flush()
    return records


def find_tracts(seq: str, max_gap: int, min_tract: int) -> List[Tuple[int, int, int, str]]:
    """Cluster telomeric k-mers into tracts.

    Returns list of (start, end, tel_bases, motif) for clusters with
    tel_bases >= min_tract.
    """
    hits = [(m.start(), m.end()) for m in TEL_PATTERN.finditer(seq)]
    if not hits:
        return []

    clusters: List[List[Tuple[int, int]]] = []
    current = [hits[0]]
    for s, e in hits[1:]:
        if s - current[-1][1] < max_gap:
            current.append((s, e))
        else:
            clusters.append(current)
            current = [(s, e)]
    clusters.append(current)

    tracts = []
    for cluster in clusters:
        tel_bases = sum(e - s for s, e in cluster)
        if tel_bases < min_tract:
            continue
        start, end = cluster[0][0], cluster[-1][1]
        region = seq[start:end]
        motif = "CCCTAA" if region.count("CCCTAA") >= region.count("TTAGGG") else "TTAGGG"
        tracts.append((start, end, tel_bases, motif))
    return tracts


def annotate_reference(records: List[Tuple[str, str, str]], max_gap: int,
                       min_tract: int, end_proximity: int
                       ) -> Tuple[List[TelTract], int]:
    """Scan all sequences; classify terminal vs interstitial tracts."""
    tracts_all: List[TelTract] = []
    genome_size = 0
    logger.info(f"Scanning {len(records)} sequences for telomeric tracts "
                f"(max_gap={max_gap}, min_tract={min_tract}, "
                f"end_proximity={end_proximity})")

    for seqname, _label, seq in records:
        n = len(seq)
        genome_size += n
        for start, end, tel_bases, motif in find_tracts(seq, max_gap, min_tract):
            dist5 = start
            dist3 = n - end
            dist = min(dist5, dist3)
            is_terminal = dist <= end_proximity
            near = ""
            if is_terminal:
                near = "5end" if dist5 <= dist3 else "3end"
            tracts_all.append(TelTract(
                seqname=seqname, start=start, end=end, tel_bases=tel_bases,
                motif=motif, is_terminal=is_terminal, dist_to_end=dist,
                near_end=near))

    logger.info(f"Genome size: {genome_size:,} bp; "
                f"{sum(t.is_terminal for t in tracts_all)} terminal / "
                f"{sum(not t.is_terminal for t in tracts_all)} interstitial tracts")
    return tracts_all, genome_size


def write_outputs(tracts: List[TelTract], genome_size: int,
                  records: List[Tuple[str, str, str]],
                  ref_name: str, output_dir: Path,
                  formats: Optional[List[str]] = None,
                  dpi: int = 300,
                  tel_gc_length: int = 0) -> None:
    """Write BED/TSV/size outputs + stats + per-arm figure."""
    output_dir.mkdir(parents=True, exist_ok=True)
    label_of = {name: label for name, label, _ in records}

    bed_path = output_dir / f"{ref_name}_telomere_tracts.bed"
    with open(bed_path, "w") as f:
        f.write("#chrom\tstart\tend\tname\ttel_bases\tstrand\tspan\tmotif\tclass\tdist_to_end\n")
        for i, t in enumerate(tracts):
            cls = "terminal" if t.is_terminal else "interstitial"
            f.write(f"{t.seqname}\t{t.start}\t{t.end}\ttel_{cls}_{i}\t{t.tel_bases}\t.\t"
                    f"{t.end - t.start}\t{t.motif}\t{cls}\t{t.dist_to_end}\n")
    logger.info(f"Wrote: {bed_path}")

    its_path = output_dir / f"{ref_name}_its_blacklist.bed"
    with open(its_path, "w") as f:
        f.write("#chrom\tstart\tend\tname\ttel_bases\tstrand\n")
        for i, t in enumerate(x for x in tracts if not x.is_terminal):
            f.write(f"{t.seqname}\t{t.start}\t{t.end}\tITS_{i}\t{t.tel_bases}\t.\n")
    logger.info(f"Wrote: {its_path}")

    arm_rows: List[Dict] = []
    for t in (x for x in tracts if x.is_terminal):
        label = label_of.get(t.seqname, t.seqname)
        arm_rows.append({
            "arm_id": f"{label}:{t.near_end}",
            "seqname": t.seqname,
            "chrom_label": label,
            "end": t.near_end,
            "tel_length": t.end - t.start,
            "tel_bases": t.tel_bases,
            "tel_start": t.start,
            "tel_end": t.end,
            "dist_to_end": t.dist_to_end,
        })
    arm_rows.sort(key=lambda r: (r["arm_id"]))

    arm_path = output_dir / f"{ref_name}_ref_arm_telomeres.tsv"
    with open(arm_path, "w") as f:
        cols = ["arm_id", "seqname", "chrom_label", "end", "tel_length",
                "tel_bases", "tel_start", "tel_end", "dist_to_end"]
        f.write("\t".join(cols) + "\n")
        for r in arm_rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    logger.info(f"Wrote: {arm_path}")

    size_path = output_dir / f"{ref_name}_genome_size.txt"
    size_path.write_text(f"{genome_size}\n")
    logger.info(f"Wrote: {size_path}")

    gc_path = output_dir / f"{ref_name}_genome_tel_gc_length.txt"
    gc_path.write_text(f"{tel_gc_length}\n")
    logger.info(f"Wrote: {gc_path}")

    stats_path = output_dir / f"{ref_name}_ref_telomere_stats.txt"
    terminal = [t for t in tracts if t.is_terminal]
    inter = [t for t in tracts if not t.is_terminal]
    with open(stats_path, "w") as f:
        f.write(f"Reference: {ref_name}\n")
        f.write(f"Method: Reference telomere tract scan\n\n")
        f.write(f"Genome size: {genome_size:,} bp\n")
        f.write(f"Genome length at telomeric GC ({TEL_GC_LOWER:g}-{TEL_GC_UPPER:g}, "
                f"{TEL_GC_WINDOW} bp windows): {tel_gc_length:,} bp\n")
        f.write(f"Chromosomes: {len(records)}\n\n")
        f.write(f"Terminal tracts (telomeres):     {len(terminal)}\n")
        f.write(f"Interstitial tracts (ITS):       {len(inter)}\n")
        f.write(f"ITS total telomeric bp:          {sum(t.tel_bases for t in inter):,}\n\n")
        if terminal:
            lens = sorted(t.end - t.start for t in terminal)
            import numpy as np
            arr = np.array(lens)
            f.write("=== Reference Telomere Length (terminal tracts) ===\n")
            f.write(f"  Count:   {len(arr)}\n")
            f.write(f"  Mean:    {np.mean(arr):.0f} bp\n")
            f.write(f"  Median:  {np.median(arr):.0f} bp\n")
            f.write(f"  Min:     {np.min(arr)} bp\n")
            f.write(f"  Max:     {np.max(arr)} bp\n\n")
            f.write("=== Per-Arm Reference Telomere Length ===\n")
            f.write(f"{'Arm':<14} {'Length':>10} {'Tel_bases':>10} {'Dist_end':>9}\n")
            for r in arm_rows:
                f.write(f"{r['arm_id']:<14} {r['tel_length']:>10,} "
                        f"{r['tel_bases']:>10,} {r['dist_to_end']:>9}\n")
    logger.info(f"Wrote: {stats_path}")

    fig_base = str(output_dir / f"{ref_name}_ref_telomere_lengths")
    for _p in plot_arm_lengths(arm_rows, inter, ref_name, fig_base, formats, dpi):
        logger.info(f"Wrote: {_p}")


def plot_arm_lengths(arm_rows: List[Dict], inter: List[TelTract],
                     ref_name: str, out_base: str,
                     formats: Optional[List[str]] = None,
                     dpi: int = 300) -> List[str]:
    """Per-arm reference telomere lengths + ITS length distribution."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))

    ax = axes[0]
    if arm_rows:
        xs = [r["arm_id"] for r in arm_rows]
        ys = [r["tel_length"] for r in arm_rows]
        ax.bar(range(len(xs)), ys, color="#3C6E9F")
        ax.set_xticks(range(len(xs)))
        ax.set_xticklabels(xs, rotation=90, fontsize=7)
    ax.set_ylabel("Telomere tract length (bp)")
    ax.set_title(f"Reference telomere length per arm (n={len(arm_rows)})")

    ax = axes[1]
    its_lens = [t.end - t.start for t in inter]
    if its_lens:
        ax.hist(its_lens, bins=40, color="#C0504D", edgecolor="none")
        ax.set_xscale("log")
    ax.set_xlabel("ITS tract span (log, bp)")
    ax.set_ylabel("Count")
    ax.set_title(f"Interstitial telomeric tracts (n={len(inter)})")

    fig.suptitle(f"Reference telomere annotation — {ref_name}", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    written = save_fig(fig, out_base, formats, dpi=dpi)
    plt.close(fig)
    return written


def main():
    global logger
    parser = argparse.ArgumentParser(
        description="Annotate reference telomeric tracts (terminal + ITS)")
    parser.add_argument("-f", "--fasta", required=True,
                        help="Reference genome FASTA")
    parser.add_argument("-n", "--ref_name", default="",
                        help="Reference name prefix for outputs (default: FASTA stem)")
    parser.add_argument("-o", "--output_dir", default="results",
                        help="Output directory")
    parser.add_argument("-p", "--end_proximity", type=int, default=DEFAULT_END_PROXIMITY,
                        help=f"Max distance from chromosome end for a terminal tract "
                             f"(default: {DEFAULT_END_PROXIMITY})")
    parser.add_argument("-t", "--min_tract", type=int, default=DEFAULT_MIN_TRACT,
                        help=f"Minimum telomeric bp per tract (default: {DEFAULT_MIN_TRACT})")
    parser.add_argument("-g", "--max_gap", type=int, default=DEFAULT_MAX_GAP,
                        help=f"Max gap between k-mers within a tract (default: {DEFAULT_MAX_GAP})")
    parser.add_argument("--gc_window", type=int, default=TEL_GC_WINDOW,
                        help=f"Window length for telomeric-GC genome length "
                             f"(default: {TEL_GC_WINDOW})")
    parser.add_argument("--gc_lower", type=float, default=TEL_GC_LOWER,
                        help=f"Telomeric GC lower bound (default: {TEL_GC_LOWER})")
    parser.add_argument("--gc_upper", type=float, default=TEL_GC_UPPER,
                        help=f"Telomeric GC upper bound (default: {TEL_GC_UPPER})")
    parser.add_argument("-l", "--log", default="",
                        help="Optional log file path")
    parser.add_argument("-F", "--format", action="append", dest="formats", metavar="FMT",
                        help="Output figure format(s), repeatable (default png)")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Figure dpi for raster formats (default: 300)")
    args = parser.parse_args()

    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("reference_telomere_annot", log_file=args.log,
                              stream=sys.stdout)

    ref_name = args.ref_name or Path(args.fasta).stem
    records = parse_fasta(args.fasta)
    tracts, genome_size = annotate_reference(
        records, max_gap=args.max_gap, min_tract=args.min_tract,
        end_proximity=args.end_proximity)
    tel_gc_length = genome_length_at_tel_gc(records, window=args.gc_window,
                                            gc_lower=args.gc_lower,
                                            gc_upper=args.gc_upper)
    logger.info(f"Genome length at telomeric GC ({args.gc_lower:g}-{args.gc_upper:g}): "
                f"{tel_gc_length:,} bp")
    write_outputs(tracts, genome_size, records, ref_name, Path(args.output_dir),
                  args.formats, dpi=args.dpi, tel_gc_length=tel_gc_length)


if __name__ == "__main__":
    main()
