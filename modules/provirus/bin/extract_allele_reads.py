#!/usr/bin/env python3
"""Extract the primary reads of one provirus locus into a per-sample FASTA.

Read-only on the BAM. One record per molecule (deduped by read name, primary
alignments only). The BAM SEQ is written as stored (reverse-strand reads are
already reverse-complemented in the BAM); assembly is orientation-agnostic.
Also writes a per-read TSV with reference span, spanning status and any
>= 20 bp indel inside the locus span.

Usage:
  extract_allele_reads.py --loci-tsv provirus_loci_t2t.tsv --locus-id L
      --bam sample.bam --sample S [--fetch-pad 5000] [--flank 500]
      --out-fasta S.reads.fa --out-tsv S.reads.tsv
"""
import argparse
import csv
import logging
from typing import Dict, List, Optional

import pysam

Row = Dict[str, str]


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("extract_allele_reads")


def load_locus(path: str, locus_id: str) -> Row:
    """Return the T2T-resolved row of one locus; raise when it is unusable."""
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["locus_id"] != locus_id:
                continue
            if row["t2t_chrom"] == "NA" or row["t2t_start"] == "NA":
                raise ValueError(f"locus {locus_id} has no resolved T2T "
                                 f"coordinates in {path}")
            return row
    raise ValueError(f"locus {locus_id} is not in {path}")


def big_indels(read: pysam.AlignedSegment, start: int, end: int) -> str:
    """Comma-joined >= 20 bp indels of one read inside the locus span."""
    out: List[str] = []
    ref_pos = read.reference_start
    for op, length in (read.cigartuples or []):
        if op in (0, 7, 8):
            ref_pos += length
        elif op == 2:
            if ref_pos < end and ref_pos + length > start and length >= 20:
                out.append(f"D{length}@{ref_pos + 1}")
            ref_pos += length
        elif op == 1:
            if start <= ref_pos <= end and length >= 20:
                out.append(f"I{length}@{ref_pos + 1}")
    return ",".join(out) or "-"


def write_reads(bam: pysam.AlignmentFile, locus: Row, sample: str,
                fetch_pad: int, flank: int,
                out_fasta: str) -> List[List[object]]:
    """Write the locus reads to FASTA and return their TSV rows."""
    chrom = locus["t2t_chrom"]
    start, end = int(locus["t2t_start"]), int(locus["t2t_end"])
    seen = set()
    rows: List[List[object]] = []
    with open(out_fasta, "w") as fa:
        for read in bam.fetch(chrom, max(0, start - 1 - fetch_pad),
                              end + fetch_pad):
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            if read.query_name in seen or read.query_sequence is None:
                continue
            seen.add(read.query_name)
            ref_s, ref_e = read.reference_start + 1, read.reference_end
            spans = "yes" if (read.reference_start <= start - 1 - flank
                              and read.reference_end >= end + flank) else "no"
            seq = read.query_sequence
            fa.write(f">{sample}|{read.query_name} ref={chrom}:{ref_s}-{ref_e} "
                     f"strand={'-' if read.is_reverse else '+'} "
                     f"mapq={read.mapping_quality} len={len(seq)}\n")
            for i in range(0, len(seq), 80):
                fa.write(seq[i:i + 80] + "\n")
            rows.append([read.query_name, read.mapping_quality, len(seq),
                         ref_s, ref_e, "-" if read.is_reverse else "+",
                         spans, big_indels(read, start, end),
                         read.get_tag("NM") if read.has_tag("NM") else "NA"])
    return rows


def write_tsv(path: str, sample: str, rows: List[List[object]]) -> None:
    """Write the per-read TSV."""
    with open(path, "w") as fh:
        fh.write("sample\tread_name\tmapq\tread_len\tref_start\tref_end\t"
                 "strand\tspans_locus\tbig_indel_in_locus\tNM\n")
        for row in rows:
            fh.write(sample + "\t" + "\t".join(map(str, row)) + "\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Extract the primary reads of one provirus locus.")
    parser.add_argument("--loci-tsv", required=True,
                        help="T2T-resolved loci TSV (provirus_loci_t2t.tsv).")
    parser.add_argument("--locus-id", required=True,
                        help="locus_id to extract.")
    parser.add_argument("--bam", required=True, help="Sample BAM.")
    parser.add_argument("--sample", required=True, help="Sample id.")
    parser.add_argument("--fetch-pad", type=int, default=5000,
                        help="Bases added on both sides of the locus when "
                             "fetching reads (default 5000).")
    parser.add_argument("--flank", type=int, default=500,
                        help="Bases a read must cover beyond the locus to "
                             "count as spanning (default 500).")
    parser.add_argument("--out-fasta", required=True,
                        help="Output reads FASTA.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output per-read TSV.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    locus = load_locus(args.loci_tsv, args.locus_id)
    with pysam.AlignmentFile(args.bam, "rb") as bam:
        rows = write_reads(bam, locus, args.sample, args.fetch_pad,
                           args.flank, args.out_fasta)
    write_tsv(args.out_tsv, args.sample, rows)
    n_span = sum(1 for r in rows if r[6] == "yes")
    logger.info(f"{args.sample} {args.locus_id}: {len(rows)} molecules "
                f"({n_span} span locus +/-{args.flank} bp) -> {args.out_fasta}")


if __name__ == "__main__":
    main()
