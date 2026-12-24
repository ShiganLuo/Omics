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
  * online Ensembl REST homology (symbol -> target ortholog symbol);
  * NCBI Gene orthologs (--homolog-source ncbi): local GeneID-pair table
    gene_orthologs.gz plus per-species GeneID->symbol tables in --ncbi-dir
    (<Genus_species>.gene_info.gz or .gene_symbols.tsv), collapsed to
    symbol -> symbol.

Symbol fallback (--symbol-fallback on|off, default on): when a member has no
ortholog row, keep the identical symbol if the target species uses the same
symbol spelling (e.g. CDK2).  Pass --target-symbols to verify the symbol
against the target species annotation (GTF/GTF.gz gene names or a one-symbol-
per-line file); without it the fallback is applied unverified and flagged as
such in --fallback-report.

Output: the mapped GMT (--out) plus an unmapped-member report TSV (--report)
with columns set_name, member, reason.  A set whose members all fail is
dropped from the mapped GMT and fully reported.  Optional --fallback-report
lists every symbol-fallback decision (set_name, member, reason, verified).
Target symbols are de-duplicated inside a set (first occurrence wins).

Usage:
    python map_gmt_orthologs.py --gmt in.gmt --target-species human \\
        --source-species mouse --out mapped.gmt --report unmapped.tsv
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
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
    ap.add_argument("--homolog-source", choices=["auto", "local", "ncbi", "rest"],
                    default="auto",
                    help="where orthologs come from: auto (local table, else "
                         "Ensembl REST), local (table only), ncbi (NCBI Gene "
                         "orthologs from --ncbi-dir), rest (Ensembl REST only)")
    ap.add_argument("--ncbi-dir",
                    default="/data/16T/Database/Reference/geneset/orthologs/ncbi",
                    help="directory holding gene_orthologs.gz and per-species "
                         "GeneID->symbol tables <Genus_species>.gene_info.gz "
                         "or <Genus_species>.gene_symbols.tsv")
    ap.add_argument("--homolog-root",
                    default="/data/16T/Database/Reference",
                    help="root to search for local homolog/ortholog tables")
    ap.add_argument("--out", required=True, help="mapped GMT to write")
    ap.add_argument("--report", required=True,
                    help="unmapped-member report TSV to write")
    ap.add_argument("--symbol-fallback", choices=["on", "off"], default="on",
                    help="keep the identical symbol when a member has no "
                         "ortholog row (default: on)")
    ap.add_argument("--target-symbols", default="",
                    help="target species annotation symbols (GTF/GTF.gz gene "
                         "names or one-symbol-per-line txt); restricts symbol "
                         "fallback to symbols present in it")
    ap.add_argument("--fallback-report", default="",
                    help="optional TSV of symbol-fallback decisions "
                         "(set_name, member, reason, verified)")
    return ap.parse_args(argv)


def load_target_symbols(path: str) -> _t.Set[str]:
    """Gene symbols of the target species annotation.

    Accepts a GTF/GTF.gz (column 9 `gene_name "NAME"` or `gene "NAME"` of
    feature == gene), a tabular annotation with a `gene_name`/`gene_symbol`/
    `symbol` header column, or a plain text file with one symbol per line.
    """
    opener = gzip.open if path.endswith(".gz") else open
    symbols = set()
    col_idx = 0
    header_seen = False
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            parts = ln.rstrip("\n").split("\t")
            # GTF: 9+ columns with GTF attributes in column 9
            if len(parts) >= 9 and 'gene_id "' in parts[8]:
                if parts[2] != "gene":
                    continue
                m = re.search(r'gene_name "([^"]+)"', parts[8]) or \
                    re.search(r'gene "([^"]+)"', parts[8])
                if m:
                    symbols.add(m.group(1))
                continue
            if not header_seen:
                header_seen = True
                low = [p.strip().strip('"').lower() for p in parts]
                idx = None
                for key in ("gene_name", "gene_symbol", "symbol"):
                    if key in low:
                        idx = low.index(key)
                        break
                if idx is not None:
                    col_idx = idx
                    continue  # skip header row
            if len(parts) > col_idx:
                sym = parts[col_idx].strip().strip('"')
                if sym:
                    symbols.add(sym)
    return symbols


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


NCBI_SPECIES = {"human": ("Homo_sapiens", "9606"),
                "mouse": ("Mus_musculus", "10090"),
                "macaque": ("Macaca_mulatta", "9544")}


def load_gene_symbols(path: str) -> _t.Dict[str, str]:
    """GeneID -> symbol from NCBI gene_info or a two-column table.

    Read formats: NCBI gene_info(.gz) (header `#tax_id GeneID Symbol ...`) or
    a TSV whose header/columns carry GeneID (or gene_id) and Symbol (or
    symbol/gene_name); headerless files are read as GeneID, symbol.
    """
    opener = gzip.open if path.endswith(".gz") else open
    out: _t.Dict[str, str] = {}
    idx_id = idx_sym = -1
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if not ln.strip():
                continue
            if idx_id < 0:
                hdr = ln.lstrip("#").rstrip("\n").split("\t")
                low = [h.strip().lower() for h in hdr]
                keys = ("geneid", "gene_id")
                sym_keys = ("symbol", "gene_symbol", "gene_name")
                if ln.startswith("#") or any(k in low for k in sym_keys):
                    idx_id = next((low.index(k) for k in keys if k in low), 0)
                    idx_sym = next((low.index(k) for k in sym_keys if k in low), 1)
                    continue
                idx_id, idx_sym = 0, 1
            parts = ln.rstrip("\n").split("\t")
            if len(parts) > max(idx_id, idx_sym):
                out[parts[idx_id].strip()] = parts[idx_sym].strip()
    return out


def ncbi_mapping(ncbi_dir: str, source: str, target: str) -> _t.Dict[str, _t.Any]:
    """symbol -> symbol map from NCBI GeneID ortholog pairs + symbol tables."""
    orth = next((os.path.join(ncbi_dir, n)
                 for n in ("gene_orthologs.gz", "gene_orthologs")
                 if os.path.isfile(os.path.join(ncbi_dir, n))), None)
    if orth is None:
        raise FileNotFoundError(
            f"NCBI ortholog table not found in {ncbi_dir} "
            f"(expected gene_orthologs.gz)")
    src_stem, src_tax = NCBI_SPECIES[source]
    tgt_stem, tgt_tax = NCBI_SPECIES[target]

    def find_symbols(stem: str) -> _t.Optional[str]:
        for name in (f"{stem}.gene_info.gz", f"{stem}.gene_info",
                     f"{stem}.gene_symbols.tsv", f"{stem}.gene_symbols"):
            p = os.path.join(ncbi_dir, name)
            if os.path.isfile(p):
                return p
        return None

    src_path, tgt_path = find_symbols(src_stem), find_symbols(tgt_stem)
    if src_path is None:
        raise FileNotFoundError(
            f"missing GeneID->symbol table in {ncbi_dir}: expected "
            f"{src_stem}.gene_info.gz or {src_stem}.gene_symbols.tsv")
    if tgt_path is None:
        raise FileNotFoundError(
            f"missing GeneID->symbol table in {ncbi_dir}: expected "
            f"{tgt_stem}.gene_info.gz or {tgt_stem}.gene_symbols.tsv")
    src_sym = load_gene_symbols(src_path)
    tgt_sym = load_gene_symbols(tgt_path)

    opener = gzip.open if orth.endswith(".gz") else open
    mapping: _t.Dict[str, str] = {}
    n_pairs = 0
    with opener(orth, "rt", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            if len(c) < 5:
                continue
            a_tax, a_gid, rel, b_tax, b_gid = c[:5]
            if rel and rel.lower() != "ortholog":
                continue
            if a_tax == src_tax and b_tax == tgt_tax:
                s_gid, t_gid = a_gid, b_gid
            elif a_tax == tgt_tax and b_tax == src_tax:
                s_gid, t_gid = b_gid, a_gid
            else:
                continue
            n_pairs += 1
            s_sym, t_sym = src_sym.get(s_gid), tgt_sym.get(t_gid)
            if s_sym and t_sym:
                mapping.setdefault(s_sym, t_sym)
    print(f"[map-gmt] NCBI gene_orthologs {orth} ({source} -> {target}): "
          f"ortholog pairs={n_pairs}, symbol pairs={len(mapping)}")
    return {"path": orth, "src": source, "dst": target, "map": mapping}


def main(argv: _t.Optional[_t.List[str]] = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    sets = read_gmt(args.gmt)
    if not sets:
        print(f"Error: no gene sets read from {args.gmt}", file=sys.stderr)
        return 1
    members = {g for _, _, genes in sets for g in genes}
    source = args.source_species

    table = None
    if args.homolog_source == "ncbi":
        if not source:
            print("Error: --source-species required with --homolog-source ncbi",
                  file=sys.stderr)
            return 1
        try:
            table = ncbi_mapping(args.ncbi_dir, source, args.target_species)
        except FileNotFoundError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
        table["coverage"] = len(members & set(table["map"]))
    elif args.homolog_source != "rest":
        table = pick_local_table(args.homolog_root, args.homolog_table,
                                 source, args.target_species, members)
        if table is None and (args.homolog_source == "local"
                              or args.homolog_table):
            print(f"Error: no usable ({source or '<any>'} -> "
                  f"{args.target_species}) species pair in "
                  f"{args.homolog_table or args.homolog_root}",
                  file=sys.stderr)
            return 1

    if table is not None:
        source = table["src"]
        mapping = table["map"]
        tag = "NCBI" if args.homolog_source == "ncbi" else "local table"
        print(f"[map-gmt] {tag} {table['path']} "
              f"({source} -> {args.target_species}), member coverage="
              f"{table['coverage']}/{len(members)}")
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
    target_symbols = (load_target_symbols(args.target_symbols)
                      if args.target_symbols else None)
    if target_symbols is not None:
        print(f"[map-gmt] target annotation symbols={len(target_symbols)} "
              f"from {args.target_symbols}")
    fallback_on = args.symbol_fallback == "on"
    fb_fh = None
    fb_writer = None
    if args.fallback_report:
        os.makedirs(os.path.dirname(os.path.abspath(args.fallback_report)),
                    exist_ok=True)
        fb_fh = open(args.fallback_report, "w", newline="")
        fb_writer = csv.writer(fb_fh, delimiter="\t", lineterminator="\n")
        fb_writer.writerow(["set_name", "member", "reason", "verified"])
    unmapped_members: _t.Set[str] = set()
    fallback_members: _t.Set[str] = set()
    n_dup = 0
    with open(args.out, "w") as out_fh, open(args.report, "w",
                                             newline="") as rep_fh:
        writer = csv.writer(rep_fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["set_name", "member", "reason"])
        for name, term_id, genes in sets:
            mapped = []
            seen: _t.Set[str] = set()
            for g in genes:
                tgt = mapping.get(g)
                if not tgt and fallback_on:
                    if target_symbols is None:
                        tgt = g
                        fallback_members.add(g)
                        if fb_writer:
                            fb_writer.writerow([name, g,
                                                "symbol_identity_fallback_unverified",
                                                "no"])
                    elif g in target_symbols:
                        tgt = g
                        fallback_members.add(g)
                        if fb_writer:
                            fb_writer.writerow([name, g,
                                                "symbol_identity_fallback",
                                                "yes"])
                if tgt:
                    if tgt in seen:
                        n_dup += 1
                        continue
                    seen.add(tgt)
                    mapped.append(tgt)
                else:
                    unmapped_members.add(g)
                    writer.writerow([name, g, "no_ortholog"])
            if mapped:
                out_fh.write("\t".join([name, term_id] + mapped) + "\n")
    if fb_fh:
        fb_fh.close()
    print(f"[map-gmt] sets={len(sets)} members={len(members)} "
          f"mapped={len(members) - len(unmapped_members)} "
          f"unmapped={len(unmapped_members)} "
          f"symbol_fallback={len(fallback_members)} "
          f"dup_dropped={n_dup} -> {args.out}")
    print(f"[map-gmt] unmapped report -> {args.report}")
    if args.fallback_report:
        print(f"[map-gmt] fallback report -> {args.fallback_report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
