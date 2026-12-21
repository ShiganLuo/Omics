#!/usr/bin/env python3
"""Merge the per-locus allele tables of a task into task-level tables.

Each per-locus table gets a leading locus_id column so the merged table stays
self-describing; header-only inputs (a locus without qualifying allele
windows) are kept as header-only contributions.

Usage:
  merge_allele_structure.py \
      --structure L1 alleles/L1/provirus_allele_structure.tsv \
      --structure L2 alleles/L2/provirus_allele_structure.tsv \
      --blocks L1 alleles/L1/provirus_allele_blocks.tsv \
      --blocks L2 alleles/L2/provirus_allele_blocks.tsv \
      --out-structure provirus_allele_structure.tsv \
      --out-blocks provirus_allele_blocks.tsv
"""
import argparse
import logging
from typing import List, Optional, Tuple


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("merge_allele_structure")


def read_rows(path: str) -> Tuple[List[str], List[List[str]]]:
    """Return the header and the data rows of one TSV."""
    with open(path) as fh:
        lines = [line.rstrip("\n") for line in fh if line.strip()]
    if not lines:
        return [], []
    return lines[0].split("\t"), [line.split("\t") for line in lines[1:]]


def merge(pairs: List[Tuple[str, str]], out_path: str) -> int:
    """Write the merged table of (locus_id, path) pairs; return row count."""
    header: List[str] = []
    rows: List[str] = []
    for locus, path in pairs:
        cols, data = read_rows(path)
        if not cols:
            continue
        if not header:
            header = ["locus_id"] + cols
        elif header != ["locus_id"] + cols:
            raise SystemExit(f"column mismatch in {path}: {cols} vs "
                             f"{header[1:]}")
        for row in data:
            rows.append("\t".join([locus] + row))
    with open(out_path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write(row + "\n")
    return len(rows)


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Merge per-locus allele tables into task-level tables.")
    parser.add_argument("--structure", nargs=2, action="append",
                        metavar=("LOCUS_ID", "TSV"), default=[],
                        help="Locus id and its provirus_allele_structure.tsv.")
    parser.add_argument("--blocks", nargs=2, action="append",
                        metavar=("LOCUS_ID", "TSV"), default=[],
                        help="Locus id and its provirus_allele_blocks.tsv.")
    parser.add_argument("--out-structure", required=True,
                        help="Output merged structure TSV.")
    parser.add_argument("--out-blocks", required=True,
                        help="Output merged blocks TSV.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    structure = [(locus, path) for locus, path in args.structure]
    blocks = [(locus, path) for locus, path in args.blocks]
    n_structure = merge(structure, args.out_structure)
    n_blocks = merge(blocks, args.out_blocks)
    logger.info(f"merged {len(structure)} locus structure table(s) -> "
                f"{n_structure} row(s); {len(blocks)} locus block table(s) -> "
                f"{n_blocks} row(s)")


if __name__ == "__main__":
    main()
