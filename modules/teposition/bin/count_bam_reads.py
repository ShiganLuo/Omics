#!/usr/bin/env python3
"""Count BAM read support for TE copies in read-compatible categories.

For each copy of the requested unit whose primary category is in the
read-compatible set, fetch primary alignments overlapping the interval by
at least 1 bp and count, per sample: total reads, MAPQ-unique reads, and
distinct (CB, UB) molecules among the unique reads.
"""
import argparse
import json
import logging
import os
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import pysam

logger = logging.getLogger(__name__)

BASE_COLS: List[str] = [
    "unit", "copy_id", "chrom", "start", "end", "length_bp",
    "primary_category", "relation",
]
TOTAL_COLS: List[str] = ["n_reads_total", "n_unique_total", "n_umi_total"]
DEFAULT_CATS: List[str] = [
    "promoter_proximal", "upstream_5kb", "downstream_5kb", "intergenic",
]


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a tab-separated table into a list of row dicts."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, vals)))
    return rows


def build_out_cols(samples: Sequence[str]) -> List[str]:
    """Build the output column list for the given sample order."""
    cols = list(BASE_COLS)
    for s in samples:
        cols.extend([f"n_reads_{s}", f"n_unique_{s}", f"n_umi_{s}"])
    cols.extend(TOTAL_COLS)
    return cols


def load_targets(
    per_copy_tsv: str,
    unit: str,
    cats: Sequence[str],
) -> List[Dict[str, str]]:
    """Load per-copy rows for the requested unit and read-compatible categories."""
    cat_set = set(cats)
    rows = read_tsv(per_copy_tsv)
    return [r for r in rows
            if r["unit"] == unit and r["primary_category"] in cat_set]


def load_done_ids(out_tsv: str) -> set:
    """Return copy_ids already present in a previous output table."""
    done: set = set()
    if not os.path.exists(out_tsv):
        return done
    with open(out_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            r = dict(zip(header, vals))
            done.add(r["copy_id"])
    return done


def count_entry(
    bam: pysam.AlignmentFile,
    chrom: str,
    start: int,
    end: int,
    mapq_unique: int,
) -> Tuple[Optional[int], Optional[int], Optional[int]]:
    """Count primary alignments overlapping 1-based [start, end].

    Returns (n_reads, n_unique, n_umi); all None when the contig is absent
    from the BAM.
    """
    if chrom not in bam.references:
        return None, None, None
    n_reads = 0
    n_unique = 0
    umis: set = set()
    for read in bam.fetch(chrom, start - 1, end):
        if read.is_secondary or read.is_supplementary:
            continue
        n_reads += 1
        if read.mapping_quality >= mapq_unique:
            n_unique += 1
            cb = read.get_tag("CB") if read.has_tag("CB") else None
            ub = read.get_tag("UB") if read.has_tag("UB") else None
            if cb is not None and ub is not None:
                umis.add((cb, ub))
    return n_reads, n_unique, len(umis)


def probe_mapq(
    bam: pysam.AlignmentFile,
    chrom: str,
    start: int,
    end: int,
    label: str,
) -> None:
    """Log the MAPQ histogram for one entry (diagnostic)."""
    hist: Dict[int, int] = {}
    for read in bam.fetch(chrom, start - 1, end):
        if read.is_secondary or read.is_supplementary:
            continue
        q = read.mapping_quality
        hist[q] = hist.get(q, 0) + 1
    logger.info("%s %s:%d-%d MAPQ histogram:", label, chrom, start, end)
    for q in sorted(hist):
        logger.info("  MAPQ=%d: %d", q, hist[q])


def fmt(v: Optional[int]) -> str:
    """Format an optional count as a string, using NA for missing values."""
    return "NA" if v is None else str(v)


def total(values: Sequence[Optional[int]]) -> str:
    """Sum per-sample counts, returning NA when any sample is missing."""
    if any(v is None for v in values):
        return "NA"
    return str(sum(v for v in values if v is not None))


def build_row(
    target: Dict[str, str],
    samples: Sequence[str],
    counts: Dict[str, Tuple[Optional[int], Optional[int], Optional[int]]],
) -> List[str]:
    """Assemble one output row for a target copy across all samples."""
    row = [
        target["unit"], target["copy_id"], target["chrom"],
        target["start"], target["end"], target["length_bp"],
        target["primary_category"], target["relation"],
    ]
    for s in samples:
        n_reads, n_unique, n_umi = counts[s]
        row.extend([fmt(n_reads), fmt(n_unique), fmt(n_umi)])
    row.extend([
        total([counts[s][0] for s in samples]),
        total([counts[s][1] for s in samples]),
        total([counts[s][2] for s in samples]),
    ])
    return row


def count_targets(
    todo: Sequence[Dict[str, str]],
    bams: Dict[str, pysam.AlignmentFile],
    mapq_unique: int,
    out_tsv: str,
    out_cols: Sequence[str],
) -> None:
    """Count all pending targets and append rows to the output table."""
    samples = list(bams)
    write_header = not os.path.exists(out_tsv)
    fh = open(out_tsv, "a")
    try:
        if write_header:
            fh.write("\t".join(out_cols) + "\n")
            fh.flush()
        t0 = time.time()
        for i, t in enumerate(todo, 1):
            chrom = t["chrom"]
            start = int(t["start"])
            end = int(t["end"])
            counts = {
                s: count_entry(bams[s], chrom, start, end, mapq_unique)
                for s in samples
            }
            fh.write("\t".join(build_row(t, samples, counts)) + "\n")
            fh.flush()
            if i % 20 == 0 or i == len(todo):
                elapsed = time.time() - t0
                logger.info("  %d/%d done (%.0fs)", i, len(todo), elapsed)
    finally:
        fh.close()


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Count BAM read support for TE copies.")
    parser.add_argument("--per-copy-tsv", required=True,
                        help="Per-copy annotation TSV.")
    parser.add_argument("--sample-bams", required=True,
                        help="JSON dict mapping sample id to BAM path.")
    parser.add_argument("--unit", required=True,
                        help="TE unit to count (a TE subfamily name).")
    parser.add_argument("--out-tsv", required=True,
                        help="Output per-copy read support TSV.")
    parser.add_argument("--mapq-unique", type=int, default=250,
                        help="MAPQ threshold for unique reads (default: 250).")
    parser.add_argument("--cats", action="append", default=None,
                        help="Read-compatible categories (comma-joined or "
                             "repeatable; default: %s)." % ",".join(DEFAULT_CATS))
    return parser.parse_args(argv)


def normalize_list(values: Sequence[str]) -> List[str]:
    """Flatten repeatable and comma-joined CLI values into one list."""
    out: List[str] = []
    for v in values:
        out.extend(part.strip() for part in v.split(",") if part.strip())
    return out


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the BAM read counting pipeline end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    cats = normalize_list(args.cats) if args.cats else list(DEFAULT_CATS)
    sample_bams: Dict[str, str] = json.loads(args.sample_bams)
    samples = list(sample_bams)

    targets = load_targets(args.per_copy_tsv, args.unit, cats)
    logger.info("Target entries: %d", len(targets))

    done = load_done_ids(args.out_tsv)
    if done:
        logger.info("Resuming: %d entries already done", len(done))
    todo = [t for t in targets if t["copy_id"] not in done]
    logger.info("To count: %d", len(todo))

    bams = {s: pysam.AlignmentFile(p, "rb") for s, p in sample_bams.items()}
    try:
        if todo:
            probe_targets = sorted(
                todo, key=lambda r: int(r["length_bp"]), reverse=True)[:3]
            logger.info("MAPQ distribution probe (3 longest entries):")
            for t in probe_targets:
                for s in samples:
                    probe_mapq(bams[s], t["chrom"], int(t["start"]), int(t["end"]),
                               f"{s} {t['copy_id']}")
        count_targets(todo, bams, args.mapq_unique, args.out_tsv,
                      build_out_cols(samples))
    finally:
        for bam in bams.values():
            bam.close()
    logger.info("Wrote %s", args.out_tsv)


if __name__ == "__main__":
    main()
