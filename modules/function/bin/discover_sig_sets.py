#!/usr/bin/env python3
"""Derive the significant GO/KEGG gene-set roster from the six ORA tables.

Read-only.  For every unit (one go-kegg.r output directory) the six
enrichment tables (go_up/go_down/kegg_up/kegg_down/gset_up/gset_down.csv)
carry each term's hypergeometric padj; a term with padj < --sig in any
table is ORA significant for that unit.  The roster is scoped per comparison (the
contrast token minus its tissue prefix, truncated at the first dot): every
contrast of a comparison carries the comparison's union of significant sets
so set_focus data exist chain-wide, while n_sig_units records how many of
that contrast's units were significant (the cross-cell index universe
filters on it).  Set names come from the units' go_kegg_sets.gmt files
(term ID -> cleaned name); terms the GMT skipped (no mapped membership)
cannot be drawn or tested and are dropped with a warning.

Output TSV columns:
    counter  mode  tissue  contrast  set  set_token  n_sig_units  sig_cells
(sig_cells = comma-joined cells of that contrast where the set is ORA
significant; the set_focus figures are drawn only for those units).

Usage:
    python discover_sig_sets.py --tables <unit>/go_up.csv [...] \
        --gmts <unit>/go_kegg_sets.gmt [...] --sig 0.05 --out sig_sets.tsv
"""
import argparse
import csv
import os
import sys
import typing as _t
from collections import Counter


import re


_ID_SUFFIX = re.compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+|gset(?::[0-9]+)?)\)$")


def norm_set(name):
    """Strip the per-unit '(ID)' collision suffix."""
    return _ID_SUFFIX.sub("", str(name))


def path_set(name: str) -> str:
    """Filesystem token of a gene-set name (space -> _), same as the .smk."""
    return str(name).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")


def unit_of(path: str) -> _t.Tuple[str, str, str, str, str]:
    """(counter, mode, tissue, contrast, cell_type) of one unit table."""
    parts = os.path.normpath(path).split(os.sep)
    hits = [i for i, p in enumerate(parts) if p == "go_kegg"]
    if not hits:
        raise ValueError(f"path outside a go_kegg tree: {path}")
    seg = parts[hits[-1] + 1:]
    if len(seg) < 6:
        raise ValueError(f"not a unit table path: {path}")
    return tuple(seg[:5])  # type: ignore[return-value]


def comparison_of(tissue: str, contrast: str) -> str:
    """Comparison group of one contrast token (tissue-prefixed design key)."""
    key = contrast[len(tissue) + 1:] if contrast.startswith(tissue + "_") \
        else contrast
    return key.split(".", 1)[0]


def read_gmt_names(path: str) -> _t.Dict[str, str]:
    """term ID -> set name (GMT description column holds the term ID).

    Terms with fewer than two annotated members are dropped: they cannot
    carry an ES curve or a GSEA test and their ORA hits are single-gene
    artifacts."""
    out: _t.Dict[str, str] = {}
    with open(path) as fh:
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) >= 4 and parts[0]:
                out[parts[1]] = parts[0]
    return out


def main(argv: _t.Optional[_t.List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", nargs="+", required=True, metavar="ORA_CSV",
                    help="go-kegg.r tables, six per unit "
                         "(go_up/go_down/kegg_up/kegg_down/gset_up/gset_down.csv)")
    ap.add_argument("--gmts", nargs="+", required=True, metavar="GMT",
                    help="go_kegg_sets.gmt, one per unit")
    ap.add_argument("--sig", type=float, default=0.05,
                    help="ORA padj significance gate (default: 0.05)")
    ap.add_argument("--out", required=True, help="roster TSV to write")
    args = ap.parse_args(argv)

    gmt_names: _t.Dict[str, str] = {}
    for g in args.gmts:
        for tid, name in read_gmt_names(g).items():
            prev = gmt_names.get(tid)
            if prev is not None and prev != name:
                keep = max(prev, name, key=lambda s: (len(s), s))
                print(f"[sig-sets] name conflict for {tid}: {prev!r} vs "
                      f"{name!r}; keeping {keep!r}", file=sys.stderr)
                gmt_names[tid] = keep
            else:
                gmt_names[tid] = name

    all_units = set()
    unit_sig: _t.Dict[_t.Tuple[str, ...], _t.Set[str]] = {}
    dropped: _t.Set[str] = set()
    for t in args.tables:
        unit = unit_of(t)
        all_units.add(unit)
        with open(t, newline="") as fh:
            for row in csv.DictReader(fh):
                tid = (row.get("ID") or "").strip()
                if not tid:
                    continue
                try:
                    padj = float(row.get("p.adjust") or 1.0)
                except ValueError:
                    continue
                if padj < args.sig:
                    if tid not in gmt_names:
                        dropped.add(tid)
                        continue
                    unit_sig.setdefault(unit, set()).add(tid)
    for tid in sorted(dropped):
        print(f"[sig-sets] {tid} significant but absent from the set GMT "
              f"(no mapped membership); dropped", file=sys.stderr)

    sig_by_ct: _t.Dict[_t.Tuple[str, ...], Counter] = {}
    cells_by_ct: _t.Dict[_t.Tuple[str, ...], _t.Dict[str, _t.List[str]]] = {}
    comp_union: _t.Dict[_t.Tuple[str, ...], _t.Set[str]] = {}
    for unit, tids in unit_sig.items():
        counter, mode, tissue, contrast, cell = unit
        ct = (counter, mode, tissue, contrast)
        comp = (counter, mode, tissue, comparison_of(tissue, contrast))
        counts = sig_by_ct.setdefault(ct, Counter())
        cells = cells_by_ct.setdefault(ct, {})
        for tid in tids:
            name = gmt_names[tid]
            counts[name] += 1
            cells.setdefault(name, []).append(cell)
            comp_union.setdefault(comp, set()).add(name)

    rows = []
    contrasts = {(u[0], u[1], u[2], u[3]) for u in all_units}
    for (counter, mode, tissue, contrast) in sorted(contrasts):
        comp = (counter, mode, tissue, comparison_of(tissue, contrast))
        union = comp_union.get(comp, set())
        counts = sig_by_ct.get((counter, mode, tissue, contrast), Counter())
        cells = cells_by_ct.get((counter, mode, tissue, contrast), {})
        for name in sorted(union):
            rows.append([counter, mode, tissue, contrast, name,
                         path_set(name), str(counts.get(name, 0)),
                         ",".join(sorted(cells.get(name, [])))])

    # Tokens index filesystem paths: two names must never share one.
    import hashlib
    token_of: _t.Dict[str, str] = {}
    used: _t.Dict[str, str] = {}
    for name in sorted({r_[4] for r_ in rows}):
        token = path_set(name)
        if token in used:
            token = f"{token}_{hashlib.sha1(name.encode()).hexdigest()[:6]}"
            print(f"[sig-sets] token collision on {path_set(name)!r}; "
                  f"{name!r} -> {token}", file=sys.stderr)
        used[token] = name
        token_of[name] = token
    for row in rows:
        row[5] = token_of[row[4]]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["counter", "mode", "tissue", "contrast", "set",
                         "set_token", "n_sig_units", "sig_cells"])
        writer.writerows(rows)
    n_units_sig = sum(1 for u in all_units if u in unit_sig)
    print(f"[sig-sets] units={len(all_units)} ({n_units_sig} with >=1 "
          f"significant term) contrasts={len(contrasts)} "
          f"rows={len(rows)} -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
