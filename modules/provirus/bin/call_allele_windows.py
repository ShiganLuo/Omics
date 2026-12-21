#!/usr/bin/env python3
"""Call the assembled allele windows of one locus in one sample's contigs.

Megablasts the T2T locus query (locus span +/- query-pad, read from the
indexed T2T reference) against the sample's contigs, keeps the full-length
hits and writes the corresponding padded contig windows as FASTA records plus
a TSV of the hits. One record per qualifying hit, i.e. one per assembled
allele; the record id is sample|contig|window_start-window_end.

Usage:
  call_allele_windows.py --loci-tsv provirus_loci_t2t.tsv --locus-id L
      --t2t-fasta t2t.fa --contigs sample.p_ctg.fa --sample S
      [--query-pad 1000] [--min-len N] [--min-len-frac 0.8]
      [--min-pident 99.0] [--pad 1500]
      --out-query S.locus_query.fa --out-fasta S.windows.fa
      --out-tsv S.windows.tsv
"""
import argparse
import csv
import logging
import os
import shlex
import subprocess
import sys
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _provirus_fasta import (fetch_region, load_fai, read_fasta,  # noqa: E402
                             write_fasta)

Row = Dict[str, str]
Hit = Tuple[str, float, int, int, int, int, int]


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("call_allele_windows")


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


def write_query(locus: Row, t2t_fasta: str, query_pad: int,
                out_query: str) -> int:
    """Write the locus query FASTA (locus span +/- query-pad); return length."""
    index = load_fai(t2t_fasta)
    chrom = locus["t2t_chrom"]
    start, end = int(locus["t2t_start"]), int(locus["t2t_end"])
    seq = fetch_region(index, t2t_fasta, chrom,
                       start - 1 - query_pad, end + query_pad)
    write_fasta(out_query, {locus["locus_id"]: seq})
    return len(seq)


def run_megablast(query: str, contigs: str, blast_sif: str) -> str:
    """Return the megablast hit table of the locus query against the contigs."""
    cmd = [*shlex.split(blast_sif), "blastn", "-task", "megablast",
           "-query", query, "-subject", contigs, "-evalue", "1e-20",
           "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send "
                      "bitscore"]
    return subprocess.run(cmd, check=True, capture_output=True,
                          text=True).stdout


def parse_hits(out: str, min_len: int, min_pident: float) -> List[Hit]:
    """Keep the full-length hits and return them sorted by contig position."""
    hits: List[Hit] = []
    for line in out.strip().split("\n"):
        if not line:
            continue
        f = line.split("\t")
        pident, length = float(f[2]), int(f[3])
        if length < min_len or pident < min_pident:
            continue
        hits.append((f[1], pident, length, int(f[4]), int(f[5]),
                     int(f[6]), int(f[7])))
    hits.sort(key=lambda h: (h[0], h[5]))
    return hits


def write_windows(hits: List[Hit], contigs: Dict[str, str], sample: str,
                  pad: int, out_fasta: str, out_tsv: str) -> None:
    """Write one padded contig window per hit, as FASTA and as a hit TSV."""
    rows: List[str] = ["sample\tcontig\tcontig_len\tpident\taln_len\t"
                       "query_start\tquery_end\tcontig_start\tcontig_end\t"
                       "window_start\twindow_end\twindow_len"]
    with open(out_fasta, "w") as fa:
        for ctg, pident, length, qs, qe, cs, ce in hits:
            lo, hi = min(cs, ce), max(cs, ce)
            w_lo = max(1, lo - pad)
            w_hi = min(len(contigs[ctg]), hi + pad)
            seq = contigs[ctg][w_lo - 1:w_hi]
            fa.write(f">{sample}|{ctg}|{w_lo}-{w_hi}\n")
            for i in range(0, len(seq), 80):
                fa.write(seq[i:i + 80] + "\n")
            rows.append("\t".join(map(str, [
                sample, ctg, len(contigs[ctg]), pident, length, qs, qe,
                cs, ce, w_lo, w_hi, len(seq)])))
    with open(out_tsv, "w") as fh:
        fh.write("\n".join(rows) + "\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Call the assembled allele windows of one locus.")
    parser.add_argument("--loci-tsv", required=True,
                        help="T2T-resolved loci TSV (provirus_loci_t2t.tsv).")
    parser.add_argument("--locus-id", required=True, help="locus_id to call.")
    parser.add_argument("--t2t-fasta", required=True,
                        help="T2T reference FASTA with a .fai index.")
    parser.add_argument("--contigs", required=True,
                        help="Sample contigs FASTA (hifiasm primary contigs).")
    parser.add_argument("--sample", required=True, help="Sample id.")
    parser.add_argument("--query-pad", type=int, default=1000,
                        help="Bases added on both sides of the locus span in "
                             "the megablast query (default 1000).")
    parser.add_argument("--min-len", type=int, default=None,
                        help="Minimum aligned length of a qualifying hit; "
                             "default is min-len-frac of the query length.")
    parser.add_argument("--min-len-frac", type=float, default=0.8,
                        help="Fraction of the locus query length a hit must "
                             "cover when --min-len is not given (default 0.8).")
    parser.add_argument("--min-pident", type=float, default=99.0,
                        help="Minimum percent identity of a qualifying hit "
                             "(default 99.0).")
    parser.add_argument("--pad", type=int, default=1500,
                        help="Bases added on both sides of the hit when "
                             "cutting the contig window (default 1500).")
    parser.add_argument("--out-query", required=True,
                        help="Output locus query FASTA.")
    parser.add_argument("--out-fasta", required=True,
                        help="Output allele windows FASTA.")
    parser.add_argument("--out-tsv", required=True, help="Output hit TSV.")
    parser.add_argument("--blast-sif", default="",
                        help="Command prefix providing blastn (empty when "
                             "blastn is on PATH).")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    locus = load_locus(args.loci_tsv, args.locus_id)
    query_len = write_query(locus, args.t2t_fasta, args.query_pad,
                            args.out_query)
    min_len = (args.min_len if args.min_len is not None
               else max(1, int(args.min_len_frac * query_len)))
    logger.info(f"{args.locus_id}: query {query_len} bp, min aligned length "
                f"{min_len} bp")
    contigs = read_fasta(args.contigs)
    hits = parse_hits(run_megablast(args.out_query, args.contigs,
                                    args.blast_sif),
                      min_len, args.min_pident)
    write_windows(hits, contigs, args.sample, args.pad, args.out_fasta,
                  args.out_tsv)
    logger.info(f"{args.sample} {args.locus_id}: {len(hits)} full-length "
                f"locus hit(s) -> {args.out_fasta}")


if __name__ == "__main__":
    main()