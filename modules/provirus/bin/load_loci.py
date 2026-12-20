#!/usr/bin/env python3
"""Load candidate provirus loci from a loci list (the module's only entry).

Reads a loci TSV (locus_id, chrom, start, end, family; optional copy_id,
category), validates every locus against the RepeatMasker GTF (family must
match the run's int family; the span must contain int-family segments),
scans overlapping rmsk elements, and writes the three downstream inputs:
the loci TSV (same schema downstream rules consume), the locus-names TSV
and the flank BED (3 kb outer / 300 bp inner windows per locus).

Usage:
  python load_loci.py --loci-tsv candidates.tsv \
      --rmsk-gtf rheMac10_rmsk_TE.gtf --int-family HERVK-int \
      --out-loci provirus_loci.tsv --out-names provirus_locus_names.tsv \
      --out-flanks provirus_flanks.bed
"""
import argparse
import logging
import os
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger("load_loci")

Element = Tuple[str, int, int, str, str, str]  # chrom,start,end,family,copy,class

CHROM_ALIAS = {str(i): f"NC_{133405 + i}.1" for i in range(1, 21)}
CHROM_ALIAS["X"] = "NC_133426.1"
CHROM_ALIAS["Y"] = "NC_133427.1"


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("load_loci")


def parse_attrs(s: str) -> Dict[str, str]:
    """Parse GTF attribute pairs 'key "value"' into a dict."""
    attrs: Dict[str, str] = {}
    for part in s.strip().rstrip(";").split(";"):
        part = part.strip()
        if not part:
            continue
        kv = part.split(" ", 1)
        if len(kv) == 2:
            attrs[kv[0]] = kv[1].strip().strip('"')
    return attrs


def normalize_chrom(chrom: str) -> str:
    """Strip a leading 'chr' so loci tables may use either convention."""
    return chrom[3:] if chrom.startswith("chr") else chrom


def load_loci(path: str) -> List[Dict[str, str]]:
    """Load loci rows from the input TSV (header required)."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        required = ["locus_id", "chrom", "start", "end"]
        missing = [c for c in required if c not in header]
        if missing:
            raise RuntimeError(
                f"loci TSV missing required column(s): {missing}")
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def scan_elements(rmsk_gtf: str, loci: List[Dict[str, str]],
                  ) -> Dict[str, List[Element]]:
    """Scan the rmsk GTF for elements overlapping each locus span.

    Returns locus_id -> [(chrom, start, end, family, copy, class)] sorted
    by start; elements overlapping several loci are assigned to the locus
    with the largest overlap.
    """
    spans = {r["locus_id"]: (normalize_chrom(r["chrom"]),
                             int(r["start"]), int(r["end"]))
             for r in loci}
    elems: Dict[str, List[Element]] = {lid: [] for lid in spans}
    with open(rmsk_gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom = normalize_chrom(f[0])
            s, e = int(f[3]), int(f[4])
            best_lid, best_ov = None, 0
            for lid, (lc, ls, le) in spans.items():
                if chrom != lc:
                    continue
                ov = min(e, le) - max(s, ls) + 1
                if ov > best_ov:
                    best_lid, best_ov = lid, ov
            if best_lid is None:
                continue
            attrs = parse_attrs(f[8])
            elems[best_lid].append((chrom, s, e,
                                    attrs.get("gene_id", "?"),
                                    attrs.get("transcript_id", "?"),
                                    attrs.get("class_id", "?")))
    for lid in elems:
        elems[lid].sort(key=lambda x: x[1])
    return elems


def load_category_lookup(path: Optional[str]) -> Dict[str, str]:
    """Optional per-copy category TSV (copy_id, primary_category)."""
    lookup: Dict[str, str] = {}
    if not path:
        return lookup
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if "copy_id" not in header or "primary_category" not in header:
            return lookup
        ci, cc = header.index("copy_id"), header.index("primary_category")
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) > max(ci, cc):
                lookup[f[ci]] = f[cc]
    return lookup


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Load candidate provirus loci from a loci list TSV.")
    parser.add_argument("-l", "--loci-tsv", required=True,
                        help="Loci list TSV: locus_id, chrom, start, end, "
                             "family; optional copy_id, category.")
    parser.add_argument("-r", "--rmsk-gtf", required=True,
                        help="RepeatMasker TE GTF (annotation assembly).")
    parser.add_argument("-i", "--int-family", required=True,
                        help="Int (internal-region) family gene_id of this "
                             "run; every locus's family column must match.")
    parser.add_argument("-O", "--out-loci", required=True,
                        help="Output loci TSV (downstream schema).")
    parser.add_argument("-N", "--out-names", required=True,
                        help="Output locus-name TSV "
                             "(locus_id, copy_id, representative_bp).")
    parser.add_argument("-F", "--out-flanks", required=True,
                        help="Output flank BED.")
    parser.add_argument("-p", "--per-copy-tsv", default=None,
                        help="Optional per-copy annotation TSV "
                             "(copy_id, primary_category).")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger_ = setup_logging()
    args = build_parser().parse_args(argv)
    loci = load_loci(args.loci_tsv)
    bad = [r["locus_id"] for r in loci
           if r.get("family", args.int_family) != args.int_family]
    if bad:
        raise RuntimeError(
            f"loci with family != {args.int_family}: {bad} — run one "
            f"family per unit, or fix the loci TSV")
    elems = scan_elements(args.rmsk_gtf, loci)
    cat_lookup = load_category_lookup(args.per_copy_tsv)
    with open(args.out_loci, "w") as fh:
        fh.write("locus_id\tkind\tchrom_mmul10\tspan_start\tspan_end\tspan_bp"
                 "\tint_bp\tn_int\tn_ltr\tint_cats\tn_t2t_chrom\n")
        for r in loci:
            lid = r["locus_id"]
            chrom = normalize_chrom(r["chrom"])
            ls, le = int(r["start"]), int(r["end"])
            els = elems.get(lid, [])
            ints = [e for e in els if e[3] == args.int_family]
            if not ints:
                raise RuntimeError(
                    f"locus {lid} ({chrom}:{ls}-{le}) has no "
                    f"{args.int_family} segments in the rmsk GTF")
            int_bp = sum(e[2] - e[1] + 1 for e in ints)
            n_ltr = sum(1 for e in els
                        if e[5] == "LTR" and e[3] != args.int_family)
            cats = sorted(set(
                r.get("category") or cat_lookup.get(e[4], "?")
                for e in ints))
            fh.write("\t".join([
                lid, "candidate", chrom, str(ls), str(le),
                str(le - ls + 1), str(int_bp), str(len(ints)),
                str(n_ltr), ",".join(c for c in cats if c),
                CHROM_ALIAS.get(chrom, "NA")]) + "\n")
    with open(args.out_names, "w") as fh:
        fh.write("locus_id\tcopy_id\trepresentative_bp\n")
        for r in loci:
            lid = r["locus_id"]
            els = elems.get(lid, [])
            if r.get("copy_id"):
                rep = [e for e in els if e[4] == r["copy_id"]]
                if rep:
                    fh.write(f"{lid}\t{r['copy_id']}\t"
                             f"{rep[0][2] - rep[0][1] + 1}\n")
                    continue
                fh.write(f"{lid}\t{r['copy_id']}\tNA\n")
                continue
            ints = [e for e in els if e[3] == args.int_family]
            rep = max(ints, key=lambda e: e[2] - e[1]) if ints else None
            if rep:
                fh.write(f"{lid}\t{rep[4]}\t{rep[2] - rep[1] + 1}\n")
            else:
                fh.write(f"{lid}\tNA\t0\n")
    with open(args.out_flanks, "w") as fh:
        for r in loci:
            chrom = normalize_chrom(r["chrom"])
            ls, le = int(r["start"]), int(r["end"])
            fh.write(f"{chrom}\t{ls - 3000}\t{ls - 300}\t"
                     f"{r['locus_id']}_L\t0\t+\n")
            fh.write(f"{chrom}\t{le + 300}\t{le + 3000}\t"
                     f"{r['locus_id']}_R\t0\t+\n")
    logger_.info(f"{len(loci)} loci -> {args.out_loci}")
    for r in loci:
        lid = r["locus_id"]
        n_int = sum(1 for e in elems.get(lid, [])
                    if e[3] == args.int_family)
        logger_.info(f"  {lid} candidate "
                     f"{normalize_chrom(r['chrom'])}:"
                     f"{r['start']}-{r['end']} int_segs={n_int}")


if __name__ == "__main__":
    main()
