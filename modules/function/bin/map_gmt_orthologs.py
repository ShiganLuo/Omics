#!/usr/bin/env python3
"""Map GMT member symbols to ortholog symbols of a target species.

Standalone (not wired into any rule): a custom gene-set GMT written for one
species is translated to another species' symbols before it is handed to
go-kegg.r --gsets, whose members match DEG symbols by hard string equality.

Input: one GMT (set name, term ID, member SYMBOLs) plus --target-species.
Member symbols are assumed to belong to --source-species; when it is
omitted, the species pair is inferred from the ortholog table that covers
the most members.

Mapping source, first match wins:
  * --homolog-table: one TSV whose header carries two "<species>_gene"
    columns (rows with an orthology_type column are restricted to
    one-to-one pairs);
  * local discovery under --homolog-root (default
    /data/16T/Database/Reference): any *.tsv whose name or header mentions
    homolog/ortholog and carries a matching species-gene column pair; the
    table covering the most input members wins;
  * online Ensembl REST homology (symbol -> target ortholog symbol).

Output: the mapped GMT (--out) plus an unmapped-member report TSV (--report)
with columns set_name, member, reason.  A set whose members all fail is
dropped from the mapped GMT and fully reported.

Usage:
    python map_gmt_orthologs.py --gmt in.gmt --target-species human \\
        --source-species mouse --out mapped.gmt --report unmapped.tsv
"""
import argparse
import csv
import glob
import json
import os
import sys
import typing as _t
import urllib.parse
import urllib.request

SPECIES_ALIASES = {
    "human": {"human", "hsapiens", "homo_sapiens", "hs", "hsa"},
    "mouse": {"mouse", "mmusculus", "mus_musculus", "mmu"},
    "macaque": {"macaque", "mmulatta", "macaca_mulatta", "mmul", "mcc",
                "rhesus"},
}


def species_of(token: str) -> _t.Optional[str]:
    """Canonical species name of a column/file token, None if unknown."""
    key = token.strip().lower().replace("-", "_").replace(" ", "_")
    for species, aliases in SPECIES_ALIASES.items():
        if key in aliases:
            return species
    return None


def parse_args(argv: _t.List[str]) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gmt", required=True, help="input GMT file")
    ap.add_argument("--target-species", required=True,
                    choices=sorted(SPECIES_ALIASES),
                    help="species of the output symbols")
    ap.add_argument("--source-species", default="",
                    choices=[""] + sorted(SPECIES_ALIASES),
                    help="species of the input symbols (inferred from the "
                         "ortholog table when omitted)")
    ap.add_argument("--homolog-table", default="",
                    help="explicit ortholog TSV (two <species>_gene columns)")
    ap.add_argument("--homolog-root",
                    default="/data/16T/Database/Reference",
                    help="root to search for local homolog/ortholog tables")
    ap.add_argument("--out", required=True, help="mapped GMT to write")
    ap.add_argument("--report", required=True,
                    help="unmapped-member report TSV to write")
    return ap.parse_args(argv)


def read_gmt(path: str) -> _t.List[_t.Tuple[str, str, _t.List[str]]]:
    """(set name, term ID, members) per non-empty GMT line."""
    sets = []
    with open(path) as fh:
        for ln in fh:
            if not ln.strip():
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 3 or not parts[0]:
                print(f"[map-gmt] malformed line skipped in {path}",
                      file=sys.stderr)
                continue
            name = parts[0]
            term_id = parts[1] if parts[1].strip() else name
            members = [g for g in parts[2:] if g.strip()]
            sets.append((name, term_id, members))
    return sets


def gene_columns(header: _t.List[str]) -> _t.Dict[str, int]:
    """species -> column index of each "<species>_gene" header column."""
    cols = {}
    for i, col in enumerate(header):
        token = col.strip()
        if not token.lower().endswith("_gene"):
            continue
        species = species_of(token[:-5])
        if species:
            cols[species] = i
    return cols


def load_table(path: str) -> _t.List[_t.Dict[str, _t.Any]]:
    """All (source -> target) symbol maps found in one ortholog TSV."""
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            return []
        cols = gene_columns(header)
        if len(cols) < 2:
            return []
        type_col = next((i for i, c in enumerate(header)
                         if c.strip().lower() in ("orthology_type",
                                                  "homology_type")), None)
        max_col = max(cols.values())
        maps: _t.Dict[_t.Tuple[str, str], _t.Dict[str, str]] = {}
        for row in reader:
            if len(row) <= max_col:
                continue
            if type_col is not None and len(row) > type_col:
                htype = row[type_col].strip().lower()
                if htype and "one2one" not in htype and "1:1" not in htype:
                    continue
            for src, i in cols.items():
                for dst, j in cols.items():
                    if src == dst:
                        continue
                    a, b = row[i].strip(), row[j].strip()
                    if a and b:
                        maps.setdefault((src, dst), {}).setdefault(a, b)
    return [{"path": path, "src": src, "dst": dst, "map": m}
            for (src, dst), m in maps.items()]


def discover_tables(root: str) -> _t.List[str]:
    """Local *.tsv candidates named or headed like homolog/ortholog."""
    hits = []
    for path in glob.glob(os.path.join(root, "**", "*.tsv"),
                          recursive=True):
        base = os.path.basename(path).lower()
        if "homolog" in base or "ortholog" in base:
            hits.append(path)
            continue
        try:
            with open(path) as fh:
                head = fh.readline().lower()
        except OSError:
            continue
        if ("homolog" in head or "ortholog" in head) and "_gene" in head:
            hits.append(path)
    return sorted(hits)


def pick_local_table(root: str, explicit: str, source: str, target: str,
                     members: _t.Set[str]) -> _t.Optional[_t.Dict[str, _t.Any]]:
    """Best local (source -> target) map by member coverage, None if none."""
    candidates = [explicit] if explicit else discover_tables(root)
    best = None
    for path in candidates:
        for spec in load_table(path):
            if spec["dst"] != target:
                continue
            if source and spec["src"] != source:
                continue
            coverage = len(members & set(spec["map"]))
            spec["coverage"] = coverage
            if best is None or coverage > best["coverage"]:
                best = spec
    return best


ENSEMBL_URL = ("https://rest.ensembl.org/homology/symbol/"
               "{species}/{symbol}?target_species={target}"
               "&type=orthologues;content-type=application/json")
ENSEMBL_SPECIES = {"human": "homo_sapiens", "mouse": "mus_musculus",
                   "macaque": "macaca_mulatta"}


def ensembl_map(symbols: _t.Iterable[str], source: str, target: str
                ) -> _t.Dict[str, str]:
    """symbol -> target ortholog symbol via Ensembl REST homology lookups."""
    out: _t.Dict[str, str] = {}
    for sym in symbols:
        url = ENSEMBL_URL.format(species=ENSEMBL_SPECIES[source],
                                 symbol=urllib.parse.quote(sym),
                                 target=ENSEMBL_SPECIES[target])
        try:
            with urllib.request.urlopen(url, timeout=30) as resp:
                data = json.load(resp)
        except Exception as exc:
            print(f"[map-gmt] Ensembl lookup failed for {sym}: {exc}",
                  file=sys.stderr)
            continue
        for hom in data.get("data", []):
            for h in hom.get("homologies", []):
                tgt = h.get("target", {}).get("symbol")
                if tgt and h.get("type", "").startswith("ortholog"):
                    out.setdefault(sym, tgt)
                    break
            if sym in out:
                break
    return out


def main(argv: _t.Optional[_t.List[str]] = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    sets = read_gmt(args.gmt)
    if not sets:
        print(f"Error: no gene sets read from {args.gmt}", file=sys.stderr)
        return 1
    members = {g for _, _, genes in sets for g in genes}
    source = args.source_species

    table = pick_local_table(args.homolog_root, args.homolog_table,
                             source, args.target_species, members)
    if table is not None:
        source = table["src"]
        mapping = table["map"]
        print(f"[map-gmt] local table {table['path']} "
              f"({source} -> {args.target_species}), member coverage="
              f"{table['coverage']}/{len(members)}")
    elif args.homolog_table:
        print(f"Error: no usable ({source or '<any>'} -> "
              f"{args.target_species}) species pair in {args.homolog_table}",
              file=sys.stderr)
        return 1
    else:
        if not source:
            print("Error: --source-species required when no local ortholog "
                  "table applies", file=sys.stderr)
            return 1
        print(f"[map-gmt] no local table; Ensembl REST {source} -> "
              f"{args.target_species}")
        mapping = ensembl_map(sorted(members), source, args.target_species)
        if not mapping:
            print("Error: Ensembl REST returned no orthologs "
                  "(network or species problem)", file=sys.stderr)
            return 1

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.report)), exist_ok=True)
    unmapped_members: _t.Set[str] = set()
    with open(args.out, "w") as out_fh, open(args.report, "w",
                                             newline="") as rep_fh:
        writer = csv.writer(rep_fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["set_name", "member", "reason"])
        for name, term_id, genes in sets:
            mapped = []
            for g in genes:
                tgt = mapping.get(g)
                if tgt:
                    mapped.append(tgt)
                else:
                    unmapped_members.add(g)
                    writer.writerow([name, g, "no_ortholog"])
            if mapped:
                out_fh.write("\t".join([name, term_id] + mapped) + "\n")
    print(f"[map-gmt] sets={len(sets)} members={len(members)} "
          f"mapped={len(members) - len(unmapped_members)} "
          f"unmapped={len(unmapped_members)} -> {args.out}")
    print(f"[map-gmt] unmapped report -> {args.report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
