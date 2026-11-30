#!/usr/bin/env python3
"""Estimate genome-wide average telomere length from read-level k-mer density.

Approach B: Count telomeric k-mers (CCCTAA/TTAGGG) across all HiFi reads.
Divide total telomeric bp by estimated number of chromosome arms to get
average telomere length per arm.

This gives a genome-wide average, not per-chromosome-arm measurements.

Usage:
    python read_density_telomere.py --bam input.bam --sample_name SAMPLE --output results/
    python read_density_telomere.py --bam input.bam --sample_name SAMPLE --output results/ \
        --n_chrom_arms 40 --min_read_length 5000 --genome_size 3115120525

The per-arm average is coverage-normalized: genomic telomeric bp =
total_tel_bp / sequencing coverage, where coverage = total_all_bp / genome
size. Pass --genome_size (or --genome_fasta) so this correction is applied;
without it the per-arm metric is not reported.
"""
from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

import numpy as np
import pysam
try:
    from .LogUtil import setup_logger
    from .plot_util import normalize_formats, save_fig
except ImportError:
    from LogUtil import setup_logger
    from plot_util import normalize_formats, save_fig

import matplotlib.pyplot as plt

logger = setup_logger("read_density_telomere", stream=sys.stdout)



TEL_KMER_FWD = "CCCTAA"
TEL_KMER_REV = "TTAGGG"
DEFAULT_N_CHROM_ARMS = 40
DEFAULT_MIN_READ_LENGTH = 5000
DEFAULT_MIN_TEL_KMERS = 16


@dataclass
class ReadTelStats:
    """Telomere statistics for a single read."""
    read_name: str
    read_length: int
    tel_kmer_count: int
    tel_bp_estimate: int
    tel_fraction: float
    has_terminal_tel: bool
    terminal_tel_len: int


def count_tel_kmers(seq: str) -> tuple[int, list[tuple[int, int]]]:
    """Count telomeric k-mers and find their positions.

    Returns:
        (total_kmer_count, list of (start, end) positions)
    """
    positions = []
    seq_upper = seq.upper()
    for m in re.finditer(r"(CCCTAA|TTAGGG)", seq_upper):
        positions.append((m.start(), m.end()))
    return len(positions), positions


def find_terminal_telomere(seq: str, positions: list[tuple[int, int]],
                           max_gap: int = 30) -> int:
    """Find the length of terminal telomeric region.

    Clusters telomeric k-mers near the read end (within 500bp) and
    returns the total length of the terminal telomeric stretch.
    """
    if not positions:
        return 0

    read_len = len(seq)
    terminal_positions = [p for p in positions if p[0] > read_len - 500]
    if not terminal_positions:
        terminal_positions = [p for p in positions if p[1] < 500]
    if not terminal_positions:
        return 0

    clusters = []
    current_cluster = [terminal_positions[0]]
    for pos in terminal_positions[1:]:
        if pos[0] - current_cluster[-1][1] < max_gap:
            current_cluster.append(pos)
        else:
            clusters.append(current_cluster)
            current_cluster = [pos]
    clusters.append(current_cluster)

    best_len = 0
    for cluster in clusters:
        start = cluster[0][0]
        end = cluster[-1][1]
        tel_len = end - start
        best_len = max(best_len, tel_len)

    return best_len


def analyze_reads(bam_path: str, min_read_length: int,
                  min_tel_kmers: int) -> tuple[list[ReadTelStats], int]:
    """Analyze all reads in a BAM file for telomeric content."""
    results = []
    n_total = 0
    n_tel = 0
    total_all_bp = 0

    logger.info(f"Reading BAM: {bam_path}")
    logger.info(f"  min_read_length={min_read_length}, min_tel_kmers={min_tel_kmers}")

    with pysam.AlignmentFile(bam_path, "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped and read.query_sequence is None:
                continue
            n_total += 1
            if n_total % 500000 == 0:
                logger.info(f"  Processed {n_total:,} reads, {n_tel:,} with telomere...")

            seq = read.query_sequence
            if seq is None or len(seq) < min_read_length:
                continue

            total_all_bp += len(seq)
            kmer_count, positions = count_tel_kmers(seq)
            if kmer_count < min_tel_kmers:
                continue

            n_tel += 1
            read_len = len(seq)
            tel_bp = kmer_count * 6
            tel_frac = tel_bp / read_len if read_len > 0 else 0
            terminal_len = find_terminal_telomere(seq, positions)
            has_terminal = terminal_len > 0

            results.append(ReadTelStats(
                read_name=read.query_name,
                read_length=read_len,
                tel_kmer_count=kmer_count,
                tel_bp_estimate=tel_bp,
                tel_fraction=tel_frac,
                has_terminal_tel=has_terminal,
                terminal_tel_len=terminal_len
            ))

    logger.info(f"Done. Total reads: {n_total:,}, with telomere: {n_tel:,}")
    return results, total_all_bp


def plot_telomere_content(results: list[ReadTelStats], sample_name: str,
                          out_base: str, total_all_bp: int,
                          n_chrom_arms: int,
                          formats: Optional[List[str]] = None,
                          dpi: int = 300) -> List[str]:
    """Figure 1: telomere content / length distribution (multi-format).

    Panels: (1) per-read telomeric bp distribution (length proxy);
    (2) terminal telomere length (anchored reads); (3) genome-wide telomeric
    fraction (content). Deliberately separates content (panel 3) from length
    (panels 1-2) — they are not the same quantity.
    """
    if not results:
        return []
    tel_bps = [r.tel_bp_estimate for r in results]
    term = [r.terminal_tel_len for r in results
            if r.has_terminal_tel and r.terminal_tel_len > 0]
    total_tel_bp = sum(r.tel_bp_estimate for r in results)
    gwf = total_tel_bp / total_all_bp if total_all_bp else 0.0

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    ax = axes[0]
    positive = [x for x in tel_bps if x > 0]
    if positive:
        ax.hist(positive, bins=60, color="#4C9F70", edgecolor="none")
        ax.set_xscale("log")
    ax.set_xlabel("Telomeric bp per read (log)")
    ax.set_ylabel("Reads")
    ax.set_title("Per-read telomeric tract\n(length proxy)")

    ax = axes[1]
    if term:
        ax.hist(term, bins=40, color="#C0504D", edgecolor="none")
    ax.set_xlabel("Terminal telomere length (bp)")
    ax.set_ylabel("Reads")
    ax.set_title(f"Terminal telomere length\n(anchored reads, n={len(term)})")

    ax = axes[2]
    ax.bar([sample_name], [gwf], color="#3C6E9F")
    ax.set_ylabel("Genome-wide telomeric fraction")
    ax.set_title("Genome-wide telomere content\n(content ≠ length)")

    fig.suptitle(f"Telomere content & length — {sample_name}", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    written = save_fig(fig, out_base, formats, dpi=dpi)
    plt.close(fig)
    return written


def write_results(results: list[ReadTelStats], sample_name: str,
                  output_dir: Path, n_chrom_arms: int,
                  total_all_bp: int = 0,
                  genome_size: int = 0,
                  formats: Optional[List[str]] = None,
                  dpi: int = 300):
    """Write results to TSV and summary files."""
    output_dir.mkdir(parents=True, exist_ok=True)

    detail_path = output_dir / f"{sample_name}_read_telomere.tsv"
    with open(detail_path, "w") as f:
        f.write("read_name\tread_length\ttel_kmer_count\ttel_bp_estimate\t"
                "tel_fraction\thas_terminal_tel\tterminal_tel_len\n")
        for r in results:
            f.write(f"{r.read_name}\t{r.read_length}\t{r.tel_kmer_count}\t"
                    f"{r.tel_bp_estimate}\t{r.tel_fraction:.4f}\t"
                    f"{r.has_terminal_tel}\t{r.terminal_tel_len}\n")
    logger.info(f"Wrote: {detail_path}")

    stats_path = output_dir / f"{sample_name}_read_telomere_stats.txt"
    with open(stats_path, "w") as f:
        f.write(f"Sample: {sample_name}\n")
        f.write(f"Method: Read-level k-mer density estimation\n")
        f.write(f"N_chromosome_arms: {n_chrom_arms}\n\n")

        f.write(f"Reads with telomeric signal: {len(results)}\n\n")

        if not results:
            f.write("No reads with telomeric signal found.\n")
            logger.info(f"Wrote: {stats_path}")
            with open(stats_path) as ff:
                logger.info(ff.read())
            return

        total_tel_bp = sum(r.tel_bp_estimate for r in results)
        total_read_bp = sum(r.read_length for r in results)

        f.write("=== Genome-wide Telomere Content ===\n")
        f.write(f"  Total telomeric bp:     {total_tel_bp:>15,} bp\n")
        f.write(f"  Total read bp:          {total_read_bp:>15,} bp\n")
        f.write(f"  Telomeric fraction:     {total_tel_bp/total_read_bp:.6f}\n")
        if total_all_bp:
            f.write(f"  Total all read bp:      {total_all_bp:>15,} bp\n")
            f.write(f"  Genome-wide tel frac:   {total_tel_bp/total_all_bp:.6e}"
                    f"   (total_tel_bp / all_read_bp; coverage-independent)\n")
        if genome_size and total_all_bp:
            coverage = total_all_bp / genome_size
            genomic_tel_bp = total_tel_bp / coverage
            f.write(f"  Genome size:            {genome_size:>15,} bp\n")
            f.write(f"  Sequencing coverage:    {coverage:>15.1f} x\n")
            f.write(f"  Genomic telomeric bp:   {genomic_tel_bp:>15,.0f} bp"
                    f"   (total_tel_bp / coverage)\n")
            f.write(f"  Avg telomere per arm:   {genomic_tel_bp / n_chrom_arms:>15,.0f} bp"
                    f"   (coverage-normalized; includes ITS)\n\n")
        else:
            f.write("  Avg telomere per arm:   n/a "
                    "(pass --genome_size or --genome_fasta for coverage normalization)\n\n")

        tel_bps = np.array([r.tel_bp_estimate for r in results])
        tel_fracs = np.array([r.tel_fraction for r in results])

        f.write("=== Per-Read Telomeric Content ===\n")
        f.write(f"  Telomeric bp per read:\n")
        f.write(f"    Mean:    {np.mean(tel_bps):.0f} bp\n")
        f.write(f"    Median:  {np.median(tel_bps):.0f} bp\n")
        f.write(f"    Max:     {np.max(tel_bps):.0f} bp\n")
        f.write(f"  Telomeric fraction per read:\n")
        f.write(f"    Mean:    {np.mean(tel_fracs):.4f}\n")
        f.write(f"    Median:  {np.median(tel_fracs):.4f}\n\n")

        terminal_reads = [r for r in results if r.has_terminal_tel and r.terminal_tel_len > 0]
        f.write(f"Reads with terminal telomere: {len(terminal_reads)}\n\n")

        if terminal_reads:
            terminal_lens = np.array([r.terminal_tel_len for r in terminal_reads])
            f.write("=== Terminal Telomere Length (reads with telomere at end) ===\n")
            f.write(f"  Count:   {len(terminal_lens)}\n")
            f.write(f"  Mean:    {np.mean(terminal_lens):.0f} bp\n")
            f.write(f"  Median:  {np.median(terminal_lens):.0f} bp\n")
            f.write(f"  Std:     {np.std(terminal_lens):.0f} bp\n")
            f.write(f"  Min:     {np.min(terminal_lens):.0f} bp\n")
            f.write(f"  Max:     {np.max(terminal_lens):.0f} bp\n")
            f.write(f"  Q25:     {np.percentile(terminal_lens, 25):.0f} bp\n")
            f.write(f"  Q75:     {np.percentile(terminal_lens, 75):.0f} bp\n\n")

            f.write("=== Terminal Telomere Length Distribution ===\n")
            thresholds = [0, 500, 1000, 5000, 10000, 20000, 50000, 100000]
            for i in range(len(thresholds) - 1):
                lo, hi = thresholds[i], thresholds[i + 1]
                count = sum(1 for x in terminal_lens if lo <= x < hi)
                f.write(f"  {lo:>8,} - {hi:>8,} bp:  {count}\n")
            count = sum(1 for x in terminal_lens if x >= thresholds[-1])
            f.write(f"  >{thresholds[-1]:>7,} bp:  {count}\n")

    logger.info(f"Wrote: {stats_path}")

    with open(stats_path) as f:
        logger.info(f.read())

    plot_base = str(output_dir / f"{sample_name}_read_telomere_content")
    for _p in plot_telomere_content(results, sample_name, plot_base,
                                    total_all_bp, n_chrom_arms, formats,
                                    dpi=dpi):
        logger.info(f"Wrote: {_p}")


def main():
    global logger
    parser = argparse.ArgumentParser(
        description="Estimate genome-wide telomere length from read-level k-mer density")
    parser.add_argument("-b", "--bam", required=True,
                        help="Input BAM file")
    parser.add_argument("-s", "--sample_name", required=True,
                        help="Sample name for output files")
    parser.add_argument("-o", "--output_dir", default="results",
                        help="Output directory")
    parser.add_argument("-n", "--n_chrom_arms", type=int, default=DEFAULT_N_CHROM_ARMS,
                        help=f"Number of chromosome arms (default: {DEFAULT_N_CHROM_ARMS})")
    parser.add_argument("--genome_size", type=int, default=0,
                        help="Genome size in bp, for coverage normalization")
    parser.add_argument("--genome_fasta", default="",
                        help="Reference FASTA to derive genome size from "
                             "(alternative to --genome_size)")
    parser.add_argument("-m", "--min_read_length", type=int, default=DEFAULT_MIN_READ_LENGTH,
                        help=f"Minimum read length (default: {DEFAULT_MIN_READ_LENGTH})")
    parser.add_argument("-k", "--min_tel_kmers", type=int, default=DEFAULT_MIN_TEL_KMERS,
                        help=f"Minimum telomeric k-mers per read (default: {DEFAULT_MIN_TEL_KMERS})")
    parser.add_argument("-l", "--log", default="",
                        help="Optional log file path (default: log to stdout only)")
    parser.add_argument("-F", "--format", action="append", dest="formats", metavar="FMT",
                        help="Output figure format(s), repeatable (default: png). "
                             "e.g. -f png -f pdf -f svg")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Figure dpi for raster formats (default: 300)")
    args = parser.parse_args()

    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("read_density_telomere", log_file=args.log, stream=sys.stdout)

    genome_size = args.genome_size
    if not genome_size and args.genome_fasta:
        with open(args.genome_fasta) as f:
            genome_size = sum(len(line.strip()) for line in f
                              if not line.startswith(">"))
        logger.info(f"Genome size from {args.genome_fasta}: {genome_size:,} bp")

    results, total_all_bp = analyze_reads(
        args.bam,
        min_read_length=args.min_read_length,
        min_tel_kmers=args.min_tel_kmers
    )
    write_results(results, args.sample_name, Path(args.output_dir),
                  args.n_chrom_arms, total_all_bp, genome_size, args.formats,
                  dpi=args.dpi)


if __name__ == "__main__":
    main()