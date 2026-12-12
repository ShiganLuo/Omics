#!/usr/bin/env python3
"""Convert GTF gene rows into a TSS-semantic gene BED.

Usage:
    python genes_tss_bed.py --gtf <in.gtf[.gz]> --out <genes_tss.bed> [--log <log>]

The consumer (fiberseq/rnap parse_gene_bed) reads columns
chrom, tss_start, tss_end, gene, score, strand[, tes_start, tes_end] and
takes TSS/TES as the interval midpoint (start+end)//2. Points are therefore
written as 1bp intervals: tss_start = point, tss_end = point + 1.

GTF is 1-based closed [start, end]; the 0-based point is
    plus strand:  TSS = start-1,  TES = end-1
    minus strand: TSS = end-1,    TES = start-1
Only rows with feature == "gene" are used; the name column falls back
gene_name -> gene -> gene_id. Identical rows are dropped and the result is
sorted by (chrom, tss_start); the first line is a '#' column header.
"""
import argparse
import gzip
import os
import sys
from typing import Dict, IO, List, Tuple

HEADER = ("#chrom\ttss_start\ttss_end\tgene\tscore\tstrand\t"
          "tes_start\ttes_end")


def open_gtf(path: str) -> IO:
    """Open a plain or gzipped GTF for text reading."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_attributes(attrs: str) -> Dict[str, str]:
    """Parse a GTF attribute column into a key -> value mapping."""
    parsed: Dict[str, str] = {}
    for token in attrs.split(";"):
        token = token.strip()
        if not token:
            continue
        if " " not in token:
            continue
        key, _, value = token.partition(" ")
        value = value.strip()
        if value.startswith('"') and value.endswith('"') and len(value) >= 2:
            value = value[1:-1]
        parsed[key] = value
    return parsed


def gene_name(attrs: Dict[str, str]) -> str:
    """Return the gene label, falling back gene_name -> gene -> gene_id."""
    for key in ("gene_name", "gene", "gene_id"):
        value = attrs.get(key)
        if value:
            return value
    return ""


def gtf_gene_rows(path: str) -> Tuple[List[Tuple[str, int, int, str, str]],
                                      int]:
    """Collect gene rows from *path*.

    Returns (rows, skipped): rows are (chrom, tss_point, tes_point, name,
    strand); skipped counts gene/attribute rows that could not be parsed.
    """
    rows: List[Tuple[str, int, int, str, str]] = []
    skipped = 0
    with open_gtf(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            try:
                start = int(cols[3])
                end = int(cols[4])
            except ValueError:
                skipped += 1
                continue
            attrs = parse_attributes(cols[8])
            name = gene_name(attrs)
            if not name:
                skipped += 1
                continue
            strand = cols[6]
            if strand == "-":
                tss_point = end - 1
                tes_point = start - 1
            else:
                tss_point = start - 1
                tes_point = end - 1
            rows.append((cols[0], tss_point, tes_point, name, strand))
    return rows, skipped


def write_bed(rows: List[Tuple[str, int, int, str, str]], out: str) -> int:
    """Write deduplicated, (chrom, tss_start)-sorted BED rows; return count."""
    seen = set()
    unique = []
    for chrom, tss, tes, name, strand in rows:
        row = (chrom, tss, tss + 1, name, "0", strand, tes, tes + 1)
        if row in seen:
            continue
        seen.add(row)
        unique.append(row)
    unique.sort(key=lambda r: (r[0], r[1]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as handle:
        handle.write(HEADER + "\n")
        for row in unique:
            handle.write("\t".join(str(field) for field in row) + "\n")
    return len(unique)


def main() -> int:
    """CLI entry point: parse GTF, write BED, log counts."""
    parser = argparse.ArgumentParser(
        description="Generate a TSS-semantic gene BED from a GTF")
    parser.add_argument("--gtf", required=True,
                        help="input GTF (plain or .gz)")
    parser.add_argument("--out", required=True, help="output BED path")
    parser.add_argument("-l", "--log", default=None,
                        help="append log messages to this file")
    args = parser.parse_args()

    sink: IO = open(args.log, "a") if args.log else sys.stdout

    def log(message: str, error: bool = False) -> None:
        sink.write(f"[genes_tss_bed] {message}\n")
        sink.flush()
        if error and sink is not sys.stdout:
            sys.stderr.write(f"[genes_tss_bed] {message}\n")

    try:
        if not os.path.isfile(args.gtf):
            log(f"GTF not found: {args.gtf}", error=True)
            return 1
        rows, skipped = gtf_gene_rows(args.gtf)
        if not rows:
            log(f"no gene rows found in {args.gtf}", error=True)
            return 1
        count = write_bed(rows, args.out)
        log(f"skipped unparsable gene rows: {skipped}")
        log(f"wrote {count} gene rows (header excluded) -> {args.out}")
        return 0
    finally:
        if sink is not sys.stdout:
            sink.close()


if __name__ == "__main__":
    sys.exit(main())
