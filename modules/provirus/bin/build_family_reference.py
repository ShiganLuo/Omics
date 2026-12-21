#!/usr/bin/env python3
"""Build the default full-provirus reference of one int family.

The reference is the family's own consensus LTR + int consensus + the same
LTR again, taken from the family's TE library, and the gene map is the module
asset gene map (int-consensus coordinates) shifted onto the full provirus.
This is the module default used when no per-locus reference is configured.

Usage:
  build_family_reference.py --te-lib repbase_macerv.fa
      --int-consensus-id 'MacERV1_int#LTR/ERV1'
      --gene-map assests/gene_maps/MacERV1_int-int.tsv
      --out-fasta MacERV1_int-int_full_provirus.fa
      --out-gene-map MacERV1_int-int_full_provirus.gene_map.tsv
"""
import argparse
import logging
import os
import sys
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _provirus_fasta import write_fasta  # noqa: E402


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("build_family_reference")


def read_gene_map(path: str) -> Tuple[Dict[str, str], List[Tuple[str, int, int]]]:
    """Return the metadata and the int-consensus gene spans of a gene map."""
    meta: Dict[str, str] = {}
    genes: List[Tuple[str, int, int]] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                key, _, value = line[1:].partition(":")
                meta[key.strip()] = value.strip()
                continue
            fields = line.split("\t")
            if fields[0] == "gene":
                continue
            if len(fields) < 4 or not fields[2].strip() or not fields[3].strip():
                continue
            genes.append((fields[0], int(fields[2]), int(fields[3])))
    return meta, genes


def read_records(path: str, wanted: List[str]) -> Dict[str, str]:
    """Return the sequences of the wanted records (exact id or id prefix)."""
    wanted_ids = set(wanted)

    def is_wanted(name: str) -> bool:
        return name in wanted_ids or name.split("#")[0] in wanted_ids

    found: Dict[str, str] = {}
    name: Optional[str] = None
    chunks: List[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and is_wanted(name):
                    found[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            elif name is not None and is_wanted(name):
                chunks.append(line.strip())
        if name is not None and is_wanted(name):
            found[name] = "".join(chunks).upper()
    return found


def pick(records: Dict[str, str], label: str) -> Tuple[str, str]:
    """Return the record matching a label exactly or by its id prefix."""
    if label in records:
        return label, records[label]
    for name, seq in records.items():
        if name.split("#")[0] == label:
            return name, seq
    raise ValueError(f"record {label} is not in the TE library")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Build the default full-provirus reference of one family.")
    parser.add_argument("--te-lib", required=True,
                        help="TE library FASTA holding the family consensus.")
    parser.add_argument("--int-consensus-id", required=True,
                        help="Record id of the int consensus in the TE library.")
    parser.add_argument("--gene-map", required=True,
                        help="Module asset gene map (int-consensus coordinates).")
    parser.add_argument("--ltr-consensus-id", default="",
                        help="Record id of the LTR consensus; default is the "
                             "gene map metadata ltr_label.")
    parser.add_argument("--out-fasta", required=True,
                        help="Output full-provirus reference FASTA.")
    parser.add_argument("--out-gene-map", required=True,
                        help="Output gene map on full-provirus coordinates.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    meta, genes = read_gene_map(args.gene_map)
    ltr_label = args.ltr_consensus_id or meta.get("ltr_label", "")
    if not ltr_label:
        raise SystemExit(f"no LTR label in {args.gene_map} and no "
                         f"--ltr-consensus-id given")
    wanted = [args.int_consensus_id, ltr_label]
    records = read_records(args.te_lib, wanted)
    int_id, int_seq = pick(records, args.int_consensus_id)
    ltr_id, ltr_seq = pick(records, ltr_label)

    exp_int = int(meta.get("int_len", 0) or 0)
    exp_ltr = int(meta.get("ltr_len", 0) or 0)
    if exp_int and len(int_seq) != exp_int:
        raise SystemExit(f"int consensus {int_id} is {len(int_seq)} bp but the "
                         f"gene map declares int_len {exp_int}")
    if exp_ltr and len(ltr_seq) != exp_ltr:
        raise SystemExit(f"LTR consensus {ltr_id} is {len(ltr_seq)} bp but the "
                         f"gene map declares ltr_len {exp_ltr}")

    ltr_len, int_len = len(ltr_seq), len(int_seq)
    total = 2 * ltr_len + int_len
    family = meta.get("family_label", int_id.split("#")[0])
    ref_id = f"{int_id.split('#')[0]}_full_provirus"
    write_fasta(args.out_fasta, {ref_id: ltr_seq + int_seq + ltr_seq})

    rows = [f"# family_label: {family}",
            f"# ltr_label: {ltr_id.split('#')[0]}",
            f"# int_label: {int_id.split('#')[0]}",
            f"# ltr_len: {ltr_len}",
            f"# int_len: {int_len}",
            f"# total_len: {total}",
            "# coordinates: 0-based half-open on the full provirus",
            "gene\tstart\tend",
            f"5'LTR\t0\t{ltr_len}"]
    for gene, start, end in genes:
        rows.append(f"{gene}\t{start + ltr_len}\t{end + ltr_len}")
    rows.append(f"3'LTR\t{total - ltr_len}\t{total}")
    with open(args.out_gene_map, "w") as fh:
        fh.write("\n".join(rows) + "\n")

    logger.info(f"{family}: {ltr_id} ({ltr_len}) + {int_id} ({int_len}) + "
                f"{ltr_id} = {total} bp, {len(genes)} gene span(s) -> "
                f"{args.out_fasta}")


if __name__ == "__main__":
    main()
