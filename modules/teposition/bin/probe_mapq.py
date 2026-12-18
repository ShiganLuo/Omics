#!/usr/bin/env python3
"""Aggregate MAPQ distribution of primary reads overlapping TE copies.

For each sample BAM and each copy in the per-copy table, count primary
alignments overlapping the interval and tally them by MAPQ value and
position category.
"""
import argparse
import json
import logging
from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import pysam

logger = logging.getLogger(__name__)

OUT_COLS: List[str] = ["mapq", "sample", "primary_category", "n_reads"]


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a tab-separated table into a list of row dicts."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def count_mapq(
    rows: Sequence[Dict[str, str]],
    sample_bams: Dict[str, str],
) -> Dict[Tuple[int, str, str], int]:
    """Tally primary reads by (mapq, sample, primary_category)."""
    counts: Dict[Tuple[int, str, str], int] = defaultdict(int)
    for sample, bam_path in sample_bams.items():
        bam = pysam.AlignmentFile(bam_path, "rb")
        try:
            for r in rows:
                chrom = r["chrom"]
                if chrom not in bam.references:
                    continue
                for read in bam.fetch(chrom, int(r["start"]) - 1, int(r["end"])):
                    if read.is_secondary or read.is_supplementary:
                        continue
                    counts[(read.mapping_quality, sample, r["primary_category"])] += 1
        finally:
            bam.close()
    return counts


def write_tsv(path: str, counts: Dict[Tuple[int, str, str], int]) -> None:
    """Write the MAPQ distribution table sorted by mapq, sample, category."""
    with open(path, "w") as fh:
        fh.write("\t".join(OUT_COLS) + "\n")
        for (q, s, c) in sorted(counts, key=lambda k: (k[0], k[1], k[2])):
            fh.write(f"{q}\t{s}\t{c}\t{counts[(q, s, c)]}\n")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Aggregate MAPQ distribution of reads over TE copies.")
    parser.add_argument("--per-copy-tsv", required=True,
                        help="Per-copy read-support TSV.")
    parser.add_argument("--sample-bams", required=True,
                        help="JSON dict mapping sample id to BAM path.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output MAPQ distribution TSV.")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the MAPQ distribution probe end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    rows = read_tsv(args.per_copy_tsv)
    sample_bams: Dict[str, str] = json.loads(args.sample_bams)
    counts = count_mapq(rows, sample_bams)
    write_tsv(args.out_tsv, counts)
    logger.info("Wrote %s", args.out_tsv)


if __name__ == "__main__":
    main()
