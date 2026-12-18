#!/usr/bin/env python3
"""Assess provirus structure per locus and sample from fiber-seq reads.

For each locus (T2T coordinates) and each sample: reads overlapping the
locus +/- fetch-pad (primary alignments, dedup by name), spanning
molecules covering [start-flank-pad, end+flank-pad], per-molecule
aligned-block coverage and largest internal gap, and empty-allele
molecules with deletions covering >= 80% of the span. Verdict per
locus/sample: carried-complete / carried-partial / not-carried /
no-coverage.
"""
import argparse
import json
import logging
from typing import Dict, List, Optional, Tuple

import pysam


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("assess_fiber_reads")


def aligned_in(read: pysam.AlignedSegment, start: int,
               end: int) -> Tuple[int, int]:
    """Total aligned bp and largest gap of read within [start, end]."""
    blocks = [b for b in read.get_blocks() if b[1] > start and b[0] < end]
    if not blocks:
        return 0, end - start + 1
    blocks.sort()
    covered = 0
    gap = 0
    cur = start
    for b0, b1 in blocks:
        s, e = max(b0, start), min(b1, end)
        if s > cur:
            gap = max(gap, s - cur)
        if e > s:
            covered += e - s
        cur = max(cur, e)
    if cur < end:
        gap = max(gap, end - cur)
    return covered, gap


def deletion_bp(read: pysam.AlignedSegment, start: int, end: int) -> int:
    """Sum of D operations whose reference span lies inside [start, end]."""
    total = 0
    ref = read.reference_start
    for op, ln in read.cigartuples:
        if op in (0, 2, 3, 7, 8):
            if op == 2 and ref + ln > start and ref < end:
                s, e = max(ref, start), min(ref + ln, end)
                total += e - s
            ref += ln
    return total


def load_loci(path: str) -> List[Dict[str, str]]:
    """Load loci rows that have resolved T2T coordinates."""
    loci: List[Dict[str, str]] = []
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(h, line.rstrip("\n").split("\t")))
            if r["t2t_chrom"] != "NA" and r["t2t_start"] != "NA":
                loci.append(r)
    return loci


def assess_locus(bam: pysam.AlignmentFile, locus: Dict[str, str],
                 sample: str, note: str, flank_pad: int,
                 fetch_pad: int) -> Tuple[List[str], List[List[object]]]:
    """Compute per-locus x per-sample metrics and verdict; return (row, mol_rows)."""
    chrom = locus["t2t_chrom"]
    start, end = int(locus["t2t_start"]), int(locus["t2t_end"])
    span = end - start + 1
    fs, fe = start - fetch_pad, end + fetch_pad
    n_overlap = 0
    names: Dict[str, pysam.AlignedSegment] = {}
    for read in bam.fetch(chrom, fs, fe):
        if read.is_secondary or read.is_supplementary:
            continue
        n_overlap += 1
        if read.query_name in names:
            continue
        names[read.query_name] = read
    n_span = 0
    complete = 0
    cov_fracs: List[float] = []
    empty_alleles = 0
    mol_rows: List[List[object]] = []
    for name, read in names.items():
        rs, re_ = read.reference_start, read.reference_end
        if rs is None or re_ is None:
            continue
        if rs <= start - flank_pad and re_ >= end + flank_pad:
            n_span += 1
            cov, gap = aligned_in(read, start, end)
            frac = cov / span
            cov_fracs.append(frac)
            delbp = deletion_bp(read, start, end)
            mol_rows.append([locus["locus_id"], sample, name,
                             read.query_length, rs, re_,
                             round(frac, 3), gap, delbp])
            if frac >= 0.95 and gap <= 50:
                complete += 1
            if delbp >= 0.8 * span:
                empty_alleles += 1
    med_cov = (sorted(cov_fracs)[len(cov_fracs) // 2] if cov_fracs else None)
    if n_span == 0:
        verdict = ("no-spanning-read" if n_overlap else "no-coverage")
    elif complete >= max(2, 0.5 * n_span):
        verdict = "carried-complete"
    elif empty_alleles >= 1 and complete == 0:
        verdict = "not-carried(empty-allele-reads)"
    elif complete > 0:
        verdict = "carried-mixed"
    else:
        verdict = "carried-partial-or-rearranged"
    row = [locus["locus_id"], locus["kind"], locus["chrom_mmul10"],
           locus["mm10_span_bp"], chrom, locus["t2t_start"], locus["t2t_end"],
           str(span), sample, note, str(n_overlap), str(n_span), str(complete),
           str(empty_alleles),
           (f"{med_cov:.3f}" if med_cov is not None else "NA"), verdict]
    return row, mol_rows


def write_reads_tsv(path: str, rows: List[List[str]]) -> None:
    """Write the per-locus x per-sample metrics TSV."""
    with open(path, "w") as fh:
        fh.write("locus_id\tkind\tchrom_mmul10\tmm10_span_bp\tt2t_chrom\t"
                 "t2t_start\tt2t_end\tt2t_span_bp\tsample\tsample_note\t"
                 "n_reads_overlap\tn_spanning\tn_complete_span\t"
                 "n_empty_allele\tmedian_cov_frac\tverdict\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def write_molecules_tsv(path: str, mol_rows: List[List[object]]) -> None:
    """Write the per-molecule spanning metrics TSV."""
    with open(path, "w") as fh:
        fh.write("locus_id\tsample\tread_name\tread_length_bp\t"
                 "aln_start\taln_end\tcov_frac\tlargest_gap_bp\tdeletion_bp\n")
        for r in mol_rows:
            fh.write("\t".join(map(str, r)) + "\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Assess provirus structure per locus and sample from fiber-seq reads.")
    parser.add_argument("--loci-tsv", required=True,
                        help="T2T-resolved loci TSV.")
    parser.add_argument("--sample-bams", required=True,
                        help="JSON dict sample_id -> BAM path.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output per-locus x per-sample metrics TSV.")
    parser.add_argument("--out-molecules", required=True,
                        help="Output per-molecule spanning metrics TSV.")
    parser.add_argument("--sample-notes", default=None,
                        help="Optional JSON dict sample_id -> note string.")
    parser.add_argument("--flank-pad", type=int, default=500,
                        help="Flank padding (bp) for spanning-molecule definition.")
    parser.add_argument("--fetch-pad", type=int, default=2000,
                        help="Fetch padding (bp) around the locus.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    bams: Dict[str, str] = json.loads(args.sample_bams)
    notes: Dict[str, str] = (json.loads(args.sample_notes)
                             if args.sample_notes else {})
    loci = load_loci(args.loci_tsv)
    logger.info(f"loci with T2T coords: {len(loci)}")
    rows: List[List[str]] = []
    mol_rows: List[List[object]] = []
    for sample, bam_path in bams.items():
        bam = pysam.AlignmentFile(bam_path, "rb")
        for L in loci:
            row, mols = assess_locus(bam, L, sample, notes.get(sample, ""),
                                     args.flank_pad, args.fetch_pad)
            rows.append(row)
            mol_rows.extend(mols)
            logger.info(row)
        bam.close()
    write_reads_tsv(args.out_tsv, rows)
    write_molecules_tsv(args.out_molecules, mol_rows)
    logger.info(f"wrote {args.out_tsv} and {args.out_molecules} "
                f"({len(mol_rows)} spanning molecules)")


if __name__ == "__main__":
    main()
