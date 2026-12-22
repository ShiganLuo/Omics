#!/usr/bin/env python
"""Build the mouse KRAB-ZFP gene set (GMT) from UniProtKB domain annotations.

Genes are selected by protein domain content rather than by symbol prefix:
UniProtKB entries of the requested taxon that carry both the KRAB domain
(Pfam PF01352) and the C2H2 zinc-finger domain (Pfam PF00096). All gene-name
synonyms of each entry are intersected with the gene universe of a pseudobulk
counts CSV (its header minus metadata columns), and matched symbols are
written as a single-line GMT plus a provenance table.

Usage
-----
    python build_krab_zfp_geneset.py -c <counts.csv> --taxon 10090 \\
        -o KRAB_ZFP_mouse.gmt -t krab_zfp_gene_set.tsv
    python build_krab_zfp_geneset.py -c <counts.csv> --taxon 10090 \\
        -u uniprot_export.tsv -o ... -t ...
"""
from __future__ import annotations

import argparse
import csv
import io
import sys
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional

META_COLUMNS = {"sample", "cell_type", "n_cells", "n_counts"}
UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_FIELDS = "gene_primary,gene_names,protein_name"


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Select KRAB-ZFP genes by Pfam domain content and map them to GENCODE symbols."
    )
    parser.add_argument("-c", "--counts", required=True,
                        help="pseudobulk counts CSV defining the gene universe (its header)")
    parser.add_argument("--taxon", required=True, help="NCBI taxon id (mouse 10090)")
    parser.add_argument("-u", "--uniprot-tsv", default=None,
                        help="local UniProt TSV export (gene_primary, gene_names, protein_name); "
                             "when omitted the UniProt stream endpoint is queried")
    parser.add_argument("--krab-domain", default="PF01352",
                        help="Pfam accession of the KRAB domain (default PF01352)")
    parser.add_argument("--zinc-domain", default="PF00096",
                        help="Pfam accession of the C2H2 zinc-finger domain (default PF00096)")
    parser.add_argument("-n", "--name", default="KRAB_ZFP",
                        help="gene-set name written in the GMT first column (default KRAB_ZFP)")
    parser.add_argument("-o", "--out-gmt", required=True, help="output GMT path")
    parser.add_argument("-t", "--out-table", required=True,
                        help="output provenance TSV path")
    return parser.parse_args(argv)


def read_universe(counts_csv: Path) -> set:
    """Gene symbols of a pseudobulk counts CSV (header minus metadata columns)."""
    with open(counts_csv, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split(",")
    genes = {name for name in header if name not in META_COLUMNS}
    if not genes:
        raise ValueError(f"no gene columns found in {counts_csv}")
    return genes


def fetch_uniprot_tsv(taxon: str, krab_domain: str, zinc_domain: str) -> str:
    """Query the UniProtKB stream endpoint and return the TSV text."""
    query = (f"organism_id:{taxon}+AND+xref:pfam-{krab_domain}"
             f"+AND+xref:pfam-{zinc_domain}")
    url = f"{UNIPROT_STREAM}?query={query}&format=tsv&fields={UNIPROT_FIELDS}"
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read().decode("utf-8")


def read_uniprot_rows(text: str) -> List[Dict[str, str]]:
    """Parse UniProt TSV rows, keeping the primary gene name, all names and the protein name."""
    rows = []
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    for record in reader:
        primary = (record.get("Gene Names (primary)") or "").strip()
        names = (record.get("Gene Names") or primary).strip()
        protein = (record.get("Protein names") or "").strip()
        if not names:
            continue
        rows.append({"primary": primary, "names": names, "protein": protein})
    if not rows:
        raise ValueError("UniProt response contained no gene records")
    return rows


def match_symbols(rows: List[Dict[str, str]], universe: set) -> List[Dict[str, str]]:
    """Map UniProt entries onto gene symbols of the given universe via any name synonym."""
    per_symbol: Dict[str, Dict[str, str]] = {}
    for row in rows:
        tokens = set(row["names"].split())
        if row["primary"]:
            tokens.add(row["primary"])
        for symbol in sorted(tokens & universe):
            per_symbol.setdefault(symbol, {
                "symbol": symbol,
                "uniprot_primary": row["primary"],
                "gene_names": row["names"],
                "protein": row["protein"],
            })
    return [per_symbol[s] for s in sorted(per_symbol)]


def write_gmt(path: Path, name: str, symbols: List[str], taxon: str,
              krab_domain: str, zinc_domain: str) -> None:
    """Write a one-line GMT file."""
    description = (f"UniProtKB taxon {taxon} entries with Pfam {krab_domain} (KRAB) and "
                   f"{zinc_domain} (zf-C2H2); {len(symbols)} symbols")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\t".join([name, description] + symbols) + "\n")


def write_table(path: Path, records: List[Dict[str, str]]) -> None:
    """Write the symbol-to-UniProt provenance table."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["symbol", "uniprot_primary", "gene_names", "protein"],
                                delimiter="\t")
        writer.writeheader()
        writer.writerows(records)


def main(argv: Optional[List[str]] = None) -> None:
    """Parse arguments, select genes and write GMT plus provenance table."""
    args = parse_args(argv)
    universe = read_universe(Path(args.counts))
    if args.uniprot_tsv:
        text = Path(args.uniprot_tsv).read_text(encoding="utf-8")
    else:
        text = fetch_uniprot_tsv(args.taxon, args.krab_domain, args.zinc_domain)
    rows = read_uniprot_rows(text)
    records = match_symbols(rows, universe)
    if not records:
        raise SystemExit("no UniProt gene name matched the counts universe")
    write_gmt(Path(args.out_gmt), args.name, [r["symbol"] for r in records],
              args.taxon, args.krab_domain, args.zinc_domain)
    write_table(Path(args.out_table), records)
    print(f"UniProt entries: {len(rows)}; matched symbols: {len(records)}", file=sys.stdout)


if __name__ == "__main__":
    main()
