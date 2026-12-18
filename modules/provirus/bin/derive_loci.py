#!/usr/bin/env python3
"""Derive near-complete provirus loci from a RepeatMasker GTF.

Clusters LTR/int elements per chromosome, keeps clusters with an LTR pair
at both ends and enough internal bp, appends requested solo copies, and
writes the loci TSV, the locus-name TSV, and the flank BED.
"""
import argparse
import logging
from collections import defaultdict
from typing import Any, Dict, List, Optional, Tuple

CHROM_ALIAS = {str(i): f"NC_{133405 + i}.1" for i in range(1, 21)}
CHROM_ALIAS["X"] = "NC_133426.1"
CHROM_ALIAS["Y"] = "NC_133427.1"

Element = Tuple[str, int, int, str, str]
Locus = Dict[str, Any]


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("derive_loci")


def flatten_multi(values: List[str]) -> List[str]:
    """Normalize repeatable/comma-joined CLI values into a flat list."""
    out: List[str] = []
    for v in values:
        out.extend(x.strip() for x in v.split(",") if x.strip())
    return out


def parse_attrs(s: str) -> Dict[str, str]:
    """Parse a GTF attribute string into a key/value dict."""
    attrs: Dict[str, str] = {}
    for part in s.strip().split(";"):
        part = part.strip()
        if " " in part:
            k, v = part.split(" ", 1)
            attrs[k] = v.strip().strip('"')
    return attrs


def load_category_lookup(path: Optional[str],
                         int_family: str) -> Optional[Dict[str, str]]:
    """Load copy_id -> primary_category from a per-copy annotation TSV.

    When the table has a ``unit`` column only rows whose unit equals
    ``int_family`` are used; otherwise every row is used. Returns None
    when ``path`` is None.
    """
    if path is None:
        return None
    lookup: Dict[str, str] = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        has_unit = "unit" in header
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if has_unit and row.get("unit") != int_family:
                continue
            lookup[row["copy_id"]] = row["primary_category"]
    return lookup


def load_elements(rmsk_gtf: str, ltr_families: List[str],
                  int_family: str) -> List[Element]:
    """Read LTR/int elements from the rmsk GTF as (chrom, start, end, family, copy_id)."""
    ltr_set = set(ltr_families)
    elems: List[Element] = []
    with open(rmsk_gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if int_family not in line and not any(f in line for f in ltr_set):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = parse_attrs(f[8])
            if attrs.get("gene_id") not in ltr_set | {int_family}:
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            elems.append((chrom, int(f[3]), int(f[4]),
                          attrs.get("gene_id", ""),
                          attrs.get("transcript_id", "")))
    return elems


def cluster_elements(elems: List[Element],
                     cluster_gap: int) -> List[Tuple[str, List[Element]]]:
    """Chain per-chromosome elements into clusters with adjacent gap <= cluster_gap."""
    by_chrom: Dict[str, List[Element]] = defaultdict(list)
    for e in elems:
        by_chrom[e[0]].append(e)
    clusters: List[Tuple[str, List[Element]]] = []
    for chrom, lst in by_chrom.items():
        lst.sort()
        cur = [lst[0]]
        for e in lst[1:]:
            if e[1] - cur[-1][2] <= cluster_gap:
                cur.append(e)
            else:
                clusters.append((chrom, cur))
                cur = [e]
        clusters.append((chrom, cur))
    return clusters


def select_near_complete(clusters: List[Tuple[str, List[Element]]],
                         ltr_families: List[str], int_family: str,
                         min_int_bp: int,
                         cat_lookup: Optional[Dict[str, str]]
                         ) -> Tuple[List[Locus], int]:
    """Keep clusters with an LTR pair at both ends and int total >= min_int_bp.

    Both outer elements must belong to the configured LTR family set (one
    family = paired LTRs of that family; a set = any paired LTR subfamily).
    Returns the loci sorted by descending int_bp and the number of
    clusters that contained int elements but failed the criteria.
    """
    ltr_set = set(ltr_families)
    loci: List[Locus] = []
    excluded = 0
    for chrom, cur in clusters:
        ints = [e for e in cur if e[3] == int_family]
        if not ints:
            continue
        int_bp = sum(e[2] - e[1] + 1 for e in ints)
        flanking = cur[0][3] in ltr_set and cur[-1][3] in ltr_set
        if flanking and int_bp >= min_int_bp:
            cats = (["NA"] if cat_lookup is None
                    else sorted(set(cat_lookup.get(e[4], "?") for e in ints)))
            loci.append({
                "kind": "near_complete", "chrom": chrom,
                "start": cur[0][1], "end": cur[-1][2],
                "int_bp": int_bp, "elements": cur, "cats": cats,
            })
        else:
            excluded += 1
    loci.sort(key=lambda x: -x["int_bp"])
    return loci, excluded


def append_solo_copies(loci: List[Locus],
                       clusters: List[Tuple[str, List[Element]]],
                       solo_copies: List[str], ltr_families: List[str],
                       int_family: str,
                       cat_lookup: Optional[Dict[str, str]]) -> List[Locus]:
    """Append solo loci for requested int copy ids not inside a near-complete locus."""
    for copy_id in solo_copies:
        for chrom, cur in clusters:
            ids = [e[4] for e in cur if e[3] == int_family]
            if copy_id not in ids:
                continue
            if any(x["kind"] == "near_complete" and x["chrom"] == chrom
                   and x["start"] <= cur[0][1] and x["end"] >= cur[-1][2]
                   for x in loci):
                continue
            solo_elems = [e for e in cur
                          if copy_id in e[4] or e[3] in set(ltr_families)]
            int_bp = sum(e[2] - e[1] + 1 for e in cur if copy_id in e[4])
            cats = (["NA"] if cat_lookup is None
                    else sorted(set(cat_lookup.get(e[4], "?")
                                    for e in cur if copy_id in e[4])))
            loci.append({
                "kind": f"{copy_id}_solo", "chrom": chrom,
                "start": min(e[1] for e in cur if copy_id in e[4]),
                "end": max(e[2] for e in cur if copy_id in e[4]),
                "int_bp": int_bp, "elements": solo_elems, "cats": cats,
            })
    return loci


def write_loci_tsv(path: str, loci: List[Locus], ltr_families: List[str],
                   int_family: str) -> None:
    """Write the loci TSV with locus ids, spans, element counts and categories."""
    ltr_set = set(ltr_families)
    with open(path, "w") as fh:
        fh.write("locus_id\tkind\tchrom_mmul10\tspan_start\tspan_end\tspan_bp\t"
                 "int_bp\tn_int\tn_ltr\tint_cats\tn_t2t_chrom\n")
        for i, L in enumerate(loci, 1):
            n_int = sum(1 for e in L["elements"] if e[3] == int_family)
            n_ltr = sum(1 for e in L["elements"] if e[3] in ltr_set)
            fh.write("\t".join([
                f"locus{i:02d}", L["kind"], L["chrom"], str(L["start"]),
                str(L["end"]), str(L["end"] - L["start"] + 1),
                str(L["int_bp"]), str(n_int), str(n_ltr),
                ",".join(L["cats"]),
                CHROM_ALIAS.get(L["chrom"], "NA")]) + "\n")


def write_names_tsv(path: str, loci: List[Locus], int_family: str) -> None:
    """Write locus_id -> representative int copy id and its length."""
    with open(path, "w") as fh:
        fh.write("locus_id\tcopy_id\trepresentative_bp\n")
        for i, L in enumerate(loci, 1):
            ints = [e for e in L["elements"] if e[3] == int_family]
            rep = max(ints, key=lambda e: e[2] - e[1]) if ints else None
            copy_id = rep[4] if rep else "NA"
            rep_bp = (rep[2] - rep[1] + 1) if rep else 0
            fh.write(f"locus{i:02d}\t{copy_id}\t{rep_bp}\n")


def write_flanks_bed(path: str, loci: List[Locus]) -> None:
    """Write left/right flank windows (3 kb outer, 300 bp inner) per locus."""
    with open(path, "w") as fh:
        for i, L in enumerate(loci, 1):
            fh.write(f"{L['chrom']}\t{L['start'] - 3000}\t{L['start'] - 300}\t"
                     f"locus{i:02d}_L\t0\t+\n")
            fh.write(f"{L['chrom']}\t{L['end'] + 300}\t{L['end'] + 3000}\t"
                     f"locus{i:02d}_R\t0\t+\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Derive near-complete provirus loci from a RepeatMasker GTF.")
    parser.add_argument("--rmsk-gtf", required=True,
                        help="RepeatMasker TE GTF.")
    parser.add_argument("--ltr-family", required=True,
                        help="LTR family gene_id (e.g. LTR5B); comma-joined "
                             "for a paired-LTR family set (e.g. "
                             "LTR5B,LTR5_RM).")
    parser.add_argument("--int-family", required=True,
                        help="Internal family gene_id (e.g. HERVK-int).")
    parser.add_argument("--min-int-bp", type=int, required=True,
                        help="Minimum total internal bp for a near-complete locus.")
    parser.add_argument("--cluster-gap", type=int, required=True,
                        help="Max adjacent-element gap (bp) within one cluster.")
    parser.add_argument("--out-loci", required=True, help="Output loci TSV.")
    parser.add_argument("--out-names", required=True,
                        help="Output locus-name TSV (locus_id, copy_id, representative_bp).")
    parser.add_argument("--out-flanks", required=True, help="Output flank BED.")
    parser.add_argument("--per-copy-tsv", default=None,
                        help="Optional per-copy annotation TSV (copy_id, primary_category).")
    parser.add_argument("--solo-copies", action="append", default=[],
                        help="Int copy ids to append as solo loci "
                             "(comma-joined or repeatable).")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    ltr_families = flatten_multi([args.ltr_family])
    cat_lookup = load_category_lookup(args.per_copy_tsv, args.int_family)
    elems = load_elements(args.rmsk_gtf, ltr_families, args.int_family)
    clusters = cluster_elements(elems, args.cluster_gap)
    loci, excluded = select_near_complete(
        clusters, ltr_families, args.int_family, args.min_int_bp, cat_lookup)
    loci = append_solo_copies(
        loci, clusters, flatten_multi(args.solo_copies),
        ltr_families, args.int_family, cat_lookup)
    write_loci_tsv(args.out_loci, loci, ltr_families, args.int_family)
    write_names_tsv(args.out_names, loci, args.int_family)
    write_flanks_bed(args.out_flanks, loci)
    logger.info(f"{len(loci)} loci -> {args.out_loci}")
    logger.info(f"excluded {excluded} clusters with int elements (not near-complete)")
    for i, L in enumerate(loci, 1):
        logger.info(f"  locus{i:02d} {L['kind']:13s} chr{L['chrom']}:"
                    f"{L['start']}-{L['end']} int={L['int_bp']} {L['cats']}")


if __name__ == "__main__":
    main()
