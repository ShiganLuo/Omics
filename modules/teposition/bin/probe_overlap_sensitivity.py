#!/usr/bin/env python3
"""Overlap-length sensitivity for BAM read support over TE copies.

For each copy in the per-copy table and each sample BAM, count primary
reads (and MAPQ-unique reads) whose alignment overlap with the copy
interval is at least T bp, for T in {1, 10, 25, 50, 100}. Also record the
overlap-length histogram of unique reads.
"""
import argparse
import json
import logging
from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import pysam

logger = logging.getLogger(__name__)

THRESHOLDS: List[int] = [1, 10, 25, 50, 100]
HIST_BINS: List[Tuple[int, int]] = [
    (1, 4), (5, 9), (10, 24), (25, 49), (50, 99), (100, 10**9),
]


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a tab-separated table into a list of row dicts."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def count_entry(
    bam: pysam.AlignmentFile,
    chrom: str,
    start: int,
    end: int,
) -> Tuple[Dict[int, int], Dict[int, int], Dict[Tuple[int, int], int]]:
    """Count reads and unique reads per overlap threshold for one entry.

    Returns (reads_by_threshold, unique_by_threshold, hist_by_bin) where
    hist_by_bin tallies unique reads by overlap-length bin.
    """
    e_start = start - 1
    e_end = end
    reads = {t: 0 for t in THRESHOLDS}
    uniq = {t: 0 for t in THRESHOLDS}
    hist: Dict[Tuple[int, int], int] = defaultdict(int)
    for read in bam.fetch(chrom, e_start, e_end):
        if read.is_secondary or read.is_supplementary:
            continue
        ov = min(read.reference_end, e_end) - max(read.reference_start, e_start)
        for t in THRESHOLDS:
            if ov >= t:
                reads[t] += 1
                if read.mapping_quality >= 250:
                    uniq[t] += 1
        if ov >= 1 and read.mapping_quality >= 250:
            for lo, hi in HIST_BINS:
                if lo <= ov <= hi:
                    hist[(lo, hi)] += 1
                    break
    return reads, uniq, hist


def write_sensitivity(
    path: str,
    rows: Sequence[Dict[str, str]],
    sample_bams: Dict[str, str],
) -> Dict[Tuple[int, int, str], int]:
    """Write the per-entry sensitivity table and return the histogram."""
    out_cols = (["copy_id", "sample"]
                + ["reads_T%d" % t for t in THRESHOLDS]
                + ["unique_T%d" % t for t in THRESHOLDS])
    hist: Dict[Tuple[int, int, str], int] = defaultdict(int)
    with open(path, "w") as fh:
        fh.write("\t".join(out_cols) + "\n")
        for sample, bam_path in sample_bams.items():
            bam = pysam.AlignmentFile(bam_path, "rb")
            try:
                for r in rows:
                    chrom = r["chrom"]
                    if chrom not in bam.references:
                        fh.write("\t".join([r["copy_id"], sample]
                                           + ["NA"] * (2 * len(THRESHOLDS))) + "\n")
                        continue
                    reads, uniq, entry_hist = count_entry(
                        bam, chrom, int(r["start"]), int(r["end"]))
                    for (lo, hi), n in entry_hist.items():
                        hist[(lo, hi, sample)] += n
                    fh.write("\t".join([r["copy_id"], sample]
                                       + [str(reads[t]) for t in THRESHOLDS]
                                       + [str(uniq[t]) for t in THRESHOLDS]) + "\n")
            finally:
                bam.close()
    return hist


def write_hist(
    path: str,
    hist: Dict[Tuple[int, int, str], int],
    samples: Sequence[str],
) -> None:
    """Write the overlap-length histogram of unique reads per sample."""
    with open(path, "w") as hh:
        hh.write("overlap_bin\t" + "\t".join(samples) + "\n")
        for lo, hi in HIST_BINS:
            label = "%d-%d%s" % (lo, hi, "" if hi < 10**9 else "+")
            counts = [str(hist.get((lo, hi, s), 0)) for s in samples]
            hh.write(label + "\t" + "\t".join(counts) + "\n")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Overlap-length sensitivity for BAM read support.")
    parser.add_argument("--per-copy-tsv", required=True,
                        help="Per-copy read-support TSV.")
    parser.add_argument("--sample-bams", required=True,
                        help="JSON dict mapping sample id to BAM path.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output per-entry sensitivity TSV.")
    parser.add_argument("--out-hist", required=True,
                        help="Output overlap-length histogram TSV.")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the overlap sensitivity probe end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    rows = read_tsv(args.per_copy_tsv)
    sample_bams: Dict[str, str] = json.loads(args.sample_bams)
    hist = write_sensitivity(args.out_tsv, rows, sample_bams)
    write_hist(args.out_hist, hist, list(sample_bams))
    logger.info("Wrote %s and %s", args.out_tsv, args.out_hist)


if __name__ == "__main__":
    main()
