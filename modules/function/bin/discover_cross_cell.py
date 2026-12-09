#!/usr/bin/env python3
"""Cross-cell index: figure vs .skipped decision for every contrast x set.

Read-only.  For one (contrast x set) combination the engine reads

  * each unit's ``<unit>/GSEA/gsea.csv`` -- the row whose ``pathway`` equals
    the set (NES / padj).  A set with no row in ANY unit of that contrast was
    never tested by GSEA there, and
  * each unit's six go-kegg.r ORA tables (``<unit>/go_up.csv``,
    ``go_down.csv``, ``kegg_up.csv``, ``kegg_down.csv``, ``gset_up.csv``,
    ``gset_down.csv``) -- verbatim k, K and padj per direction (ora_source),
    padded padj=1 where the tables lack the set, which feed the row gate.

Per-set ``set_focus/<set>/ora.tsv`` files are figure artifacts of
ORA-significant units only (不显著不出表) and are never read here.

Product decision (first match wins):

  set absent from every unit's gsea.csv -> skipped, reason=gsea_not_tested
  no unit passes the row gate           -> skipped, reason=no_significant_cell
  exactly one unit passes the row gate  -> skipped, reason=single_significant_cell
  otherwise (>= 2 drawn units)          -> figure

A cross-cell panel needs >= 2 cells with a significant ORA side: one
significant cell carries no cross-cell story (user rule 2026-12-08).

The index never recomputes enrichment; it only decides which product the
combination gets (figure / no output at all).

Usage:
    python discover_cross_cell.py \\
        --gsea-tables <...>/GSEA/gsea.csv [...] \\
        --ora-tables <...>/set_focus/<set>/ora.tsv [...] \\
        --sig-sets sig_sets.tsv \\
        --sig 0.05 --row-gate ora_sig --out cross_cell_index.tsv

Whole-tree rosters are large (every unit x testable set); pass them one
per line via --gsea-tables-file / --ora-tables-file to stay under the
exec ARG_MAX limit. Both forms are merged.
"""
import argparse
import csv
import json
import os
import sys
import typing as _t

import ora_source

INDEX_COLUMNS = [
    "counter", "mode", "tissue", "contrast", "set",
    "n_units", "n_drawn", "product", "reason",
]

REASON_NOT_TESTED = "gsea_not_tested"
REASON_NO_SIGNAL = "no_significant_cell"
REASON_SINGLE = "single_significant_cell"

UnitKey = _t.Tuple[str, str, str, str, str]          # counter mode tissue contrast cell


def parse_args(argv: _t.List[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gsea-tables", nargs="+", default=[], metavar="GSEA_CSV",
                        help="declared GSEA tables, one per unit: "
                             "<unit>/<cell_type>/GSEA/gsea.csv")
    parser.add_argument("--ora-tables", nargs="+", default=[], metavar="ORA_TSV",
                        help="declared ORA tables, six per unit: "
                             "<unit>/<cell_type>/go_up.csv, go_down.csv, "
                             "kegg_up.csv, kegg_down.csv, gset_up.csv, "
                             "gset_down.csv")
    parser.add_argument("--ora-tables-file", default="", metavar="ORA_LIST",
                        help="file with one ORA table path per line; merged "
                             "into --ora-tables (keeps huge rosters under "
                             "the exec ARG_MAX limit)")
    parser.add_argument("--gsea-tables-file", default="", metavar="GSEA_LIST",
                        help="file with one GSEA table path per line; merged "
                             "into --gsea-tables")
    parser.add_argument("--sig-sets", default="", metavar="SIG_TSV",
                        help="sig_sets.tsv roster of the significant "
                             "GO/KEGG sets (data-driven universe: one index "
                             "row per roster set of the contrast)")
    parser.add_argument("--sig", type=float, default=0.05,
                        help="padj significance gate of the row gate")
    parser.add_argument("--row-gate", default="ora_sig",
                        choices=["ora_sig", "all"],
                        help="ora_sig = a unit is drawn when ORA up or down "
                             "padj < sig; all = every discovered unit")
    parser.add_argument("--designs", nargs="*", default=[], metavar="DESIGN_JSON",
                        help="compare_design.json files; contrasts of chain "
                             "comparisons (>= 2 consecutive contrasts) are "
                             "excluded -- the chain figures cover them")
    parser.add_argument("--out", required=True, help="index TSV to write")
    return parser.parse_args(argv)


_ID_SUFFIX = __import__("re").compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+|gset(?::[0-9]+)?)\)$")


def norm_set(name):
    """Comparison key that ignores the per-unit '(ID)' collision suffix."""
    return _ID_SUFFIX.sub("", str(name))


def path_set(name: str) -> str:
    """Filesystem token of a gene-set name (space -> _), same as the .smk."""
    return str(name).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")


def _segments(path: str) -> _t.List[str]:
    parts = os.path.normpath(path).split(os.sep)
    hits = [i for i, p in enumerate(parts) if p == "go_kegg"]
    if not hits:
        raise ValueError(f"path outside a go_kegg tree: {path}")
    return parts[hits[-1]:]


def gsea_key(path: str) -> UnitKey:
    """(counter, mode, tissue, contrast, cell_type) of one GSEA table."""
    parts = _segments(path)
    if len(parts) < 8 or parts[6] != "GSEA" or parts[-1] != "gsea.csv":
        raise ValueError(f"not a GSEA table path: {path}")
    return tuple(parts[1:6])  # type: ignore[return-value]


ORA_STEMS = {"go_up": "up", "kegg_up": "up", "gset_up": "up",
             "go_down": "down", "kegg_down": "down", "gset_down": "down"}


def ora_key(path: str) -> _t.Tuple[UnitKey, str]:
    """((counter, mode, tissue, contrast, cell_type), stem) of one ORA table.

    ``<cell_type>/go_up.csv`` ... ``gset_down.csv`` -- six tables per unit,
    the stem names the direction and namespace.
    """
    parts = _segments(path)
    stem = parts[-1].rsplit(".", 1)[0] if parts else ""
    if len(parts) < 7 or stem not in ORA_STEMS:
        raise ValueError(f"not an ORA table path: {path}")
    return tuple(parts[1:6]), stem  # type: ignore[return-value]


def _index_ora(paths: _t.List[str]) -> _t.Dict[UnitKey, _t.Dict[str, str]]:
    table: _t.Dict[UnitKey, _t.Dict[str, str]] = {}
    for path in paths:
        key, stem = ora_key(path)
        slots = table.setdefault(key, {})
        if stem in slots:
            raise ValueError(f"duplicate ORA table {stem} for unit {key}: "
                             f"{path} (already {slots[stem]})")
        slots[stem] = os.path.abspath(path)
    return table


def _index_gsea(paths: _t.List[str]) -> _t.Dict[UnitKey, str]:
    table: _t.Dict[UnitKey, str] = {}
    for path in paths:
        key = gsea_key(path)
        if key in table:
            raise ValueError(f"duplicate gsea table for unit {key}: {path} "
                             f"(already {table[key]})")
        table[key] = os.path.abspath(path)
    return table


def read_gsea_sets(path: str) -> _t.Dict[str, _t.Tuple[float, float]]:
    """set name -> (NES, padj) of one unit's gsea.csv."""
    rows: _t.Dict[str, _t.Tuple[float, float]] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            name = norm_set(row.get("pathway") or "")
            if not name or name in rows:
                continue
            try:
                rows[name] = (float(row["NES"]), float(row["padj"]))
            except (KeyError, TypeError, ValueError):
                rows[name] = (float("nan"), float("nan"))
    return rows


def unit_ora(ora_entry: _t.Optional[_t.Dict[str, str]],
             gsea_path: str) -> _t.Optional[ora_source.UnitOra]:
    """Cached per-unit ORA reader; None when no ORA table is declared.

    Directions the tables lack come back padded padj=1 (ora_source,
    extract_ora convention), so a testable-but-ns or untestable set simply
    fails the row gate.
    """
    if ora_entry is None:
        return None
    up_files = [ora_entry[s] for s in ("go_up", "kegg_up", "gset_up")
                if s in ora_entry]
    down_files = [ora_entry[s] for s in ("go_down", "kegg_down", "gset_down")
                  if s in ora_entry]
    unit_dir = os.path.dirname(next(iter(ora_entry.values())))
    return ora_source.UnitOra(unit_dir + "/go_kegg_sets.gmt", gsea_path,
                              up_files, down_files)


def unit_passes_gate(ora_padj: _t.Optional[_t.Tuple[float, float]],
                     row_gate: str, sig: float) -> bool:
    """Does one unit's row survive the gate (same semantics as the figure)?"""
    if row_gate == "all":
        return True
    if ora_padj is None:
        return False
    return any(p < sig for p in ora_padj)


def decide_product(n_tested: int, n_drawn: int) -> _t.Tuple[str, str]:
    """(product, reason) shared with cross_cell_overview's refusal guard.

    >= 2 drawn units are required: a panel showing one significant cell has
    no cross-cell story to tell (user rule 2026-12-08).
    """
    if n_tested <= 0:
        return "skipped", REASON_NOT_TESTED
    if n_drawn <= 0:
        return "skipped", REASON_NO_SIGNAL
    if n_drawn < 2:
        return "skipped", REASON_SINGLE
    return "figure", ""


def _write_index(path: str, rows: _t.List[_t.List[_t.Any]]) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(INDEX_COLUMNS)
        writer.writerows(rows)


def _chain_of(items: _t.List[_t.Dict[str, str]]) -> _t.Optional[list]:
    """Order a comparison's contrast items into one consecutive chain.

    Same semantics as discover_chains.chain_of: >= 2 items, a unique head
    (no other item's experimental is its control), and the walk covers all.
    """
    if len(items) < 2:
        return None
    heads = [i for i, it in enumerate(items)
             if not any(j != i and items[j]["experimental"] == it["control"]
                        for j in range(len(items)))]
    if len(heads) != 1:
        return None
    chain = [items[heads[0]]]
    used = {heads[0]}
    while True:
        nxt = [i for i, it in enumerate(items)
               if i not in used and it["control"] == chain[-1]["experimental"]]
        if not nxt:
            break
        chain.append(items[nxt[0]])
        used.add(nxt[0])
    return chain if len(chain) == len(items) else None


def chain_contrast_tokens(designs: _t.List[str]) -> _t.Set[str]:
    """Contrast tokens of chain comparisons (excluded from cross_cell).

    A design key is '<comparison>.<control>_vs_<experimental>'; the unit tree
    names the contrast dir '<tissue>_<key>'. Comparisons whose contrasts form
    one consecutive chain belong to the chain figures, not cross_cell.
    """
    excluded: _t.Set[str] = set()
    for path in designs:
        with open(path) as fh:
            design = json.load(fh)
        for tissue, comparisons in design.items():
            groups: _t.Dict[str, _t.List[str]] = {}
            for key in comparisons:
                groups.setdefault(key.split(".", 1)[0], []).append(key)
            for keys in groups.values():
                items = [{"control": comparisons[k]["control_group_name"],
                          "experimental": comparisons[k]["experimental_group_name"]}
                         for k in keys]
                if _chain_of(items) is None:
                    continue
                excluded.update(f"{tissue}_{k}" for k in keys)
    return excluded


def _read_list_file(path: str) -> _t.List[str]:
    """One path per line from a --*-tables-file argument ('' -> empty)."""
    if not path:
        return []
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def main(argv: _t.Optional[_t.List[str]] = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    args.gsea_tables = list(args.gsea_tables) + _read_list_file(
        args.gsea_tables_file)
    args.ora_tables = list(args.ora_tables) + _read_list_file(
        args.ora_tables_file)

    if not args.gsea_tables and not args.ora_tables:
        # Nothing declared (unconfigured module): header-only index.
        _write_index(args.out, [])
        print(f"[index] no declared table -> empty index {args.out}")
        return 0
    if not args.sig_sets:
        _write_index(args.out, [])
        print(f"[index] no --sig-sets -> empty index {args.out}")
        return 0
    sets_by_ct = {}
    with open(args.sig_sets) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            counter, mode, tissue, contrast, set_name, _token, n_sig = \
                ln.rstrip("\n").split("\t")[:7]
            if int(n_sig) > 0:
                sets_by_ct.setdefault(
                    (counter, mode, tissue, contrast), []).append(set_name)

    excluded = chain_contrast_tokens(args.designs)
    if excluded:
        print(f"[index] chain comparisons excluded: {sorted(excluded)}")
    gsea_map = {k: v for k, v in _index_gsea(args.gsea_tables).items()
                if k[3] not in excluded}
    ora_map = {k: v for k, v in _index_ora(args.ora_tables).items()
               if k[3] not in excluded}
    gsea_units = set(gsea_map)
    only_ora = sorted(set(ora_map) - gsea_units)
    if only_ora:
        raise ValueError(
            "--ora-tables declare units with no --gsea-tables entry: "
            + ", ".join("/".join(k) for k in only_ora))

    contrasts: _t.Dict[_t.Tuple[str, str, str, str], _t.List[UnitKey]] = {}
    for key in sorted(gsea_units | set(ora_map)):
        contrasts.setdefault(key[:4], []).append(key)

    rows: _t.List[_t.List[_t.Any]] = []
    counts = {"figure": 0, REASON_NOT_TESTED: 0, REASON_NO_SIGNAL: 0,
              REASON_SINGLE: 0}
    for (counter, mode, tissue, contrast) in sorted(contrasts):
        units = sorted(set(contrasts[(counter, mode, tissue, contrast)]))
        gsea_cache = {
            u: read_gsea_sets(gsea_map[u]) for u in units if u in gsea_map}
        ora_cache = {
            u: unit_ora(ora_map.get(u), gsea_map.get(u, "")) for u in units}
        for set_name in sets_by_ct.get((counter, mode, tissue, contrast), []):
            n_units = len(units)
            n_tested = sum(1 for u in units
                           if u in gsea_cache and set_name in gsea_cache[u])
            if args.row_gate == "all":
                n_drawn = n_units
            else:
                n_drawn = 0
                for u in units:
                    ou = ora_cache.get(u)
                    if ou is None:
                        continue
                    pair = ou.stats(set_name)
                    if unit_passes_gate(
                            (pair["up"]["padj"], pair["down"]["padj"]),
                            args.row_gate, args.sig):
                        n_drawn += 1
            product, reason = decide_product(n_tested, n_drawn)
            rows.append([counter, mode, tissue, contrast, set_name,
                         n_units, n_drawn, product, reason])
            counts[reason or product] += 1

    _write_index(args.out, rows)
    print(f"[index] contrasts={len(contrasts)} rows={len(rows)} "
          f"gate={args.row_gate} sig={args.sig}")
    print(f"[index] figure={counts['figure']} "
          f"skipped({REASON_NOT_TESTED})={counts[REASON_NOT_TESTED]} "
          f"skipped({REASON_NO_SIGNAL})={counts[REASON_NO_SIGNAL]} "
          f"skipped({REASON_SINGLE})={counts[REASON_SINGLE]}")
    print(f"[index] wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
