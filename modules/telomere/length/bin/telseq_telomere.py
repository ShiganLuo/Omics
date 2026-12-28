#!/usr/bin/env python3
"""TelSeq: estimate mean telomere length from a BAM (Ding et al., NAR 2014).

Counts reads containing >= k non-overlapping TTAGGG/CCCTAA motifs (default
k=7), normalizes against reads whose GC content falls in the telomeric range
(48-52%, default) to remove GC-dependent sampling bias, then converts to a
mean telomere length per chromosome end:

    TL (kb) = (n_tel / n_gc) * genome_length_at_tel_gc / 1000 / n_chrom_arms

where genome_length_at_tel_gc is the cumulative reference length of regions at
telomeric GC (reference_telomere_annot.py) and n_chrom_arms is the diploid
chromosome count (human 46, mouse 40).

Works on WGS/WES (aligned or unaligned reads) and long-read (HiFi) BAMs; the
original C++ implementation caps the motif count at read_length/6, which would
discard long telomeric reads -- long-read handling counts the full read instead.

Usage:
    python telseq_telomere.py --bam s1.bam --sample_name s1 \
        --output_dir out/telseq/s1 --n_chrom_arms 40 \
        --genome_length_at_tel_gc 332720800 -F png
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import List, Optional, Tuple

try:
    from .LogUtil import setup_logger
    from .plot_util import save_fig
except ImportError:
    from LogUtil import setup_logger
    from plot_util import save_fig

logger = setup_logger("telseq_telomere", stream=sys.stdout)

MOTIF_FWD = "TTAGGG"
MOTIF_REV = "CCCTAA"


def count_motifs(seq: str) -> int:
    """Non-overlapping TTAGGG / CCCTAA motif count (the larger of the two)."""
    return max(seq.count(MOTIF_FWD), seq.count(MOTIF_REV))


def gc_fraction(seq: str) -> float:
    """GC fraction over the full read length (matches TelSeq calcGC)."""
    if not seq:
        return 0.0
    return (seq.count("C") + seq.count("G")) / len(seq)


def _chunk_motif_counts(a, motif: bytes):
    """Per-row motif start counts for an (n_chunks, chunk_size) uint8 array."""
    import numpy as np
    n, w = a.shape
    if w < len(motif):
        return np.zeros(n, dtype=np.int32)
    m = np.ones((n, w - len(motif) + 1), dtype=bool)
    for j, b in enumerate(motif):
        m &= (a[:, j: w - len(motif) + 1 + j] == b)
    return m.sum(axis=1)


def _scan_chunked(rec_seq, chunk_size: int, k: int, gc_lower: float,
                  gc_upper: float, dist: dict):
    """Split one read into non-overlapping chunks and score each chunk.

    Returns (n_chunks, n_tel, n_gc).  Chunking simulates the 100-bp
    short-read design TelSeq was calibrated on (k=7 = 42 bp of telomeric
    repeat); needed for long reads where full-read 6-mer counts pick up
    random / interstitial background.
    """
    import numpy as np
    arr = np.frombuffer(rec_seq.encode("ascii", "ignore"), dtype=np.uint8)
    n = len(arr) // chunk_size
    if n == 0:
        return 0, 0, 0
    a = arr[: n * chunk_size].reshape(n, chunk_size)
    gc = ((a == 67) | (a == 71)).sum(axis=1)
    frac = gc.astype(np.float32) / float(chunk_size)
    n_gc = int(((frac >= gc_lower) & (frac < gc_upper)).sum())
    c = np.maximum(_chunk_motif_counts(a, b"TTAGGG"),
                   _chunk_motif_counts(a, b"CCCTAA"))
    n_tel = int((c >= k).sum())
    vals, cnts = np.unique(c, return_counts=True)
    for v, cn in zip(vals.tolist(), cnts.tolist()):
        dist[v] = dist.get(v, 0) + cn
    return n, n_tel, n_gc


def scan_bam(bam_path: str, k: int, gc_lower: float, gc_upper: float,
             threads: int = 1, scale_k_by_length: bool = False,
             chunk_size: int = 0):
    """Scan every record in a BAM.

    Returns (stats dict, dist dict). No flag filtering: follows TelSeq, which
    counts all alignment records with a sequence.  Also records mapped /
    unmapped / missing-SEQ record counts as a BAM QC check (unmapped reads are
    where telomeric reads mostly live; an aligned-only BAM underestimates TL).
    """
    import pysam

    total = 0
    tel = 0
    gc_tel = 0
    mapped = 0
    unmapped = 0
    missing_seq = 0
    records = 0
    dist: dict = {}
    with pysam.AlignmentFile(bam_path, "rb", check_sq=False,
                             threads=max(1, int(threads))) as af:
        for rec in af.fetch(until_eof=True):
            if rec.is_unmapped:
                unmapped += 1
            else:
                mapped += 1
            seq = rec.query_sequence
            if not seq:
                missing_seq += 1
                continue
            records += 1
            if chunk_size and chunk_size > 0:
                n, nt, ng = _scan_chunked(seq, chunk_size, k, gc_lower,
                                          gc_upper, dist)
                total += n
                tel += nt
                gc_tel += ng
                continue
            total += 1
            c = count_motifs(seq)
            dist[c] = dist.get(c, 0) + 1
            k_eff = k
            if scale_k_by_length:
                k_eff = max(k, math.ceil(k * len(seq) / 100.0))
            if c >= k_eff:
                tel += 1
            gc = gc_fraction(seq)
            if gc_lower <= gc < gc_upper:
                gc_tel += 1
    stats = {"total": total, "tel": tel, "gc_tel": gc_tel,
             "mapped": mapped, "unmapped": unmapped,
             "missing_seq": missing_seq, "records": records,
             "chunk_size": chunk_size,
             "max_bin": max(dist) if dist else 0}
    unit = f"{chunk_size}-bp chunks" if chunk_size else "reads"
    logger.info(f"Scanned {records:,} BAM records -> {total:,} {unit} from "
                f"{bam_path}: telomeric(>= {k} motifs)={tel:,}, "
                f"GC range={gc_tel:,}; mapped={mapped:,}, unmapped={unmapped:,}, "
                f"missing_seq={missing_seq:,}")
    if total > 0 and unmapped == 0:
        logger.warning(
            "Input BAM has 0 unmapped reads (flag 0x4): it may have been "
            "filtered (e.g. samtools view -F 4 / mapped-only export). "
            "Telomeric reads are mostly unmapped or soft-clipped, so the "
            "TelSeq estimate is likely underestimated; check with "
            "`samtools flagstat`.")
    if missing_seq > 0:
        logger.warning(
            f"{missing_seq:,} BAM records carry no SEQ (sequence stripped); "
            f"they are skipped and their telomeric signal is lost.")
    return stats, dist


def plot_sample(sample: str, k: int, total: int, tel: int, gc_tel: int,
                dist: dict, tl_kb: Optional[float], out_base: str,
                formats: Optional[List[str]] = None, dpi: int = 300,
                unit: str = "reads") -> List[str]:
    """Per-sample figure: motif-count distribution + telomere length estimate."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))

    ax = axes[0]
    xs = sorted(dist)
    if xs:
        cap = min(max(xs), max(k + 5, 30))
        counts = [sum(dist[c] for c in xs if c == i) for i in range(cap + 1)]
        counts[cap] += sum(dist[c] for c in xs if c > cap)
        ax.bar(range(cap + 1), counts, color="#4C72B0")
        ax.set_yscale("log")
        ax.axvline(k - 0.5, color="#C44E52", linestyle="--",
                   label=f"threshold k={k}")
        ax.set_xlabel(f"Telomeric motifs per {unit} (TTAGGG / CCCTAA)")
        ax.set_ylabel(f"{unit.capitalize()} (log)")
        ax.set_title(f"Motif-count distribution (n={total:,} {unit})")
        ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    if tl_kb is not None:
        ax.bar([0], [tl_kb], color="#55A868", width=0.5)
        ax.annotate(f"{tl_kb:.2f} kb", (0, tl_kb), xytext=(0, 6),
                    textcoords="offset points", ha="center", fontsize=11,
                    fontweight="bold")
        ax.set_ylim(0, max(tl_kb * 1.25, 1.0))
    else:
        ax.text(0.5, 0.5, "NA", ha="center", va="center", transform=ax.transAxes)
    ax.set_xticks([0])
    ax.set_xticklabels([sample])
    ax.set_ylabel("Mean telomere length (kb)")
    ax.set_title(f"TelSeq estimate (tel reads={tel:,}; GC reads={gc_tel:,})")
    ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle(f"TelSeq — {sample}", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    written = save_fig(fig, out_base, formats, dpi=dpi)
    plt.close(fig)
    return written


def main() -> None:
    parser = argparse.ArgumentParser(description="TelSeq telomere length from BAM")
    parser.add_argument("-b", "--bam", required=True, help="Input BAM (any read set)")
    parser.add_argument("-s", "--sample_name", required=True, help="Sample name")
    parser.add_argument("-o", "--output_dir", default="results", help="Output directory")
    parser.add_argument("-n", "--n_chrom_arms", type=int, default=46,
                        help="Diploid chromosome count = telomere ends (default 46)")
    parser.add_argument("--genome_length_at_tel_gc", type=int, required=True,
                        help="Reference length (bp) at telomeric GC content "
                             "(ref_annot reference_genome_tel_gc_length.txt)")
    parser.add_argument("-k", "--k", type=int, default=7,
                        help="Minimum TTAGGG/CCCTAA motif count for a telomeric "
                             "read (default 7)")
    parser.add_argument("--gc_lower", type=float, default=0.48,
                        help="Telomeric GC range lower bound (default 0.48)")
    parser.add_argument("--gc_upper", type=float, default=0.52,
                        help="Telomeric GC range upper bound (default 0.52)")
    parser.add_argument("-F", "--format", action="append", dest="formats",
                        metavar="FMT", help="Output figure format(s), repeatable")
    parser.add_argument("--dpi", type=int, default=300, help="Figure dpi")
    parser.add_argument("-t", "--threads", type=int, default=1,
                        help="BGZF decompression threads (default 1)")
    parser.add_argument("--scale_k_by_length", action="store_true",
                        help="Scale the motif threshold with read length "
                             "(k_eff = max(k, ceil(k * L / 100)))")
    parser.add_argument("--chunk_size", type=int, default=0,
                        help="Split each read into non-overlapping chunks of "
                             "this size (bp) and score chunks as reads; use "
                             "100 for long-read BAMs to restore the TelSeq "
                             "100-bp short-read design (default 0 = score "
                             "whole reads)")
    parser.add_argument("-l", "--log", default="", help="Optional log file path")
    args = parser.parse_args()

    global logger
    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("telseq_telomere", log_file=args.log,
                              stream=sys.stdout)

    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    stats, dist = scan_bam(args.bam, args.k, args.gc_lower, args.gc_upper,
                           threads=args.threads,
                           scale_k_by_length=args.scale_k_by_length,
                           chunk_size=args.chunk_size)
    total = stats["total"]
    tel = stats["tel"]
    gc_tel = stats["gc_tel"]

    if total == 0 or gc_tel == 0:
        tl_kb = None
        logger.warning("No GC-range reads (or no reads at all); "
                       "telomere length is NA (TelSeq: unknown).")
    elif tel == 0:
        tl_kb = 0.0
        logger.warning(f"No read contains >= {args.k} telomeric motifs; "
                       f"telomere length estimate is 0.")
    else:
        tl_kb = ((tel / gc_tel) * args.genome_length_at_tel_gc
                 / 1000.0 / args.n_chrom_arms)
    tl_bp = None if tl_kb is None else tl_kb * 1000.0
    t_k = tel / total if total else 0.0
    s = gc_tel / total if total else 0.0

    tsv_path = outdir / f"{args.sample_name}_telseq.tsv"
    cols = ["sample_id", "telomere_length_kb", "telomere_length_bp",
            "telomeric_reads", "gc_tel_reads", "total_reads", "t_k", "s",
            "motif_k", "gc_lower", "gc_upper", "genome_length_at_tel_gc",
            "n_chrom_arms", "mapped_records", "unmapped_records",
            "records_without_seq", "chunk_size", "records_scanned"]
    with open(tsv_path, "w") as f:
        f.write("\t".join(cols) + "\n")
        f.write("\t".join([
            args.sample_name,
            "NA" if tl_kb is None else f"{tl_kb:.4f}",
            "NA" if tl_bp is None else f"{tl_bp:.1f}",
            str(tel), str(gc_tel), str(total),
            f"{t_k:.6g}", f"{s:.6g}", str(args.k),
            f"{args.gc_lower:g}", f"{args.gc_upper:g}",
            str(args.genome_length_at_tel_gc), str(args.n_chrom_arms),
            str(stats["mapped"]), str(stats["unmapped"]),
            str(stats["missing_seq"]),
            str(stats["chunk_size"]), str(stats["records"]),
        ]) + "\n")
    logger.info(f"Wrote: {tsv_path}")

    stats_path = outdir / f"{args.sample_name}_telseq_stats.txt"
    with open(stats_path, "w") as f:
        f.write(f"Sample: {args.sample_name}\n")
        f.write("Method: TelSeq (Ding et al. 2014, Nucleic Acids Res 42(9):e75)\n")
        f.write(f"BAM: {args.bam}\n\n")
        if args.chunk_size and args.chunk_size > 0:
            f.write(f"Counting unit: {args.chunk_size}-bp non-overlapping "
                    f"chunks from read sequences (records={stats['records']:,}, "
                    f"chunks={total:,})\n")
        else:
            f.write(f"Total reads: {total:,}\n")
        f.write(f"BAM records: mapped={stats['mapped']:,}, "
                f"unmapped(flag 0x4)={stats['unmapped']:,}, "
                f"missing_seq={stats['missing_seq']:,}\n")
        if total > 0 and stats["unmapped"] == 0:
            f.write("BAM QC WARNING: 0 unmapped records - input BAM may have "
                    "dropped unmapped reads (samtools flagstat to verify); "
                    "TelSeq estimate likely underestimated.\n")
        if stats["missing_seq"] > 0:
            f.write("BAM QC WARNING: records without SEQ were skipped.\n")
        f.write(f"Telomeric reads (>= {args.k} motifs): {tel:,} "
                f"(t_k = {t_k:.6g})\n")
        f.write(f"Telomeric-GC reads ({args.gc_lower:g}-{args.gc_upper:g}): "
                f"{gc_tel:,} (s = {s:.6g})\n")
        if args.scale_k_by_length:
            f.write(f"Motif threshold k: {args.k} (scaled by read length: "
                    f"k_eff = max(k, ceil(k * L / 100)))\n")
        else:
            f.write(f"Motif threshold k: {args.k} (fixed)\n")
        f.write(f"Genome length at telomeric GC: "
                f"{args.genome_length_at_tel_gc:,} bp\n")
        f.write(f"Chromosome ends (n_chrom_arms): {args.n_chrom_arms}\n")
        f.write(f"Telomere length estimate: "
                f"{'NA' if tl_kb is None else f'{tl_kb:.4f} kb'}\n\n")
        f.write("=== Motif count distribution ===\n")
        for c in sorted(dist):
            f.write(f"  motifs={c:<4} reads={dist[c]:,}\n")
    logger.info(f"Wrote: {stats_path}")

    fig_base = str(outdir / f"{args.sample_name}_telseq")
    _unit = "chunk" if (args.chunk_size and args.chunk_size > 0) else "read"
    for _p in plot_sample(args.sample_name, args.k, total, tel, gc_tel, dist,
                          tl_kb, fig_base, args.formats, args.dpi,
                          unit=_unit):
        logger.info(f"Wrote: {_p}")


if __name__ == "__main__":
    main()
