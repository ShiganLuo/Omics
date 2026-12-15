#!/usr/bin/env python3
"""Derive the significant GO/KEGG gene-set roster from the six ORA tables.

Read-only.  For every unit (one go-kegg.r output directory under
``<tree>/function/rnaseq_ora_gsea/<genome>/<contrast>/``) the six
enrichment tables (go_up/go_down/kegg_up/kegg_down/gset_up/gset_down.csv)
carry each term's hypergeometric padj; a term with padj < --sig in any
table is ORA significant for that unit.  Unlike the pseudobulk roster
there is no cell-type dimension: one row IS one significant
(genome, contrast, set) pair, and the set_focus rules schedule exactly
these pairs (不显著不出图/不出表).  Chain discovery unions the per-contrast
sets of each configured chain.

Set names come from the units' go_kegg_sets.gmt files (term ID -> cleaned
name); terms the GMT skipped (no mapped membership) cannot be drawn or
tested and are dropped with a warning.

Output TSV columns:
    genome  contrast  set  set_token  ora_min_padj
(set_token = path_set(name), collision-proofed; ora_min_padj = min over
the six tables' p.adjust for that term).

Usage:
    python discover_rnaseq_sig_sets.py --tables <unit>/go_up.csv [...] \
        --gmts <unit>/go_kegg_sets.gmt [...] --sig 0.05 --out sig_sets.tsv
"""
import argparse
import csv
import hashlib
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


def unit_of(path: str) -> _t.Tuple[str, str]:
    """(genome, contrast) of one unit table under rnaseq_ora_gsea/."""
    parts = os.path.normpath(path).split(os.sep)
    hits = [i for i, p in enumerate(parts) if p == "rnaseq_ora_gsea"]
    if not hits:
        raise ValueError(f"path outside a rnaseq_ora_gsea tree: {path}")
    seg = parts[hits[-1] + 1:]
    if len(seg) < 3:
        raise ValueError(f"not a unit table path: {path}")
    return (seg[0], seg[1])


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
    ap.add_argument("--tables", nargs="*", default=[], metavar="ORA_CSV",
                    help="go-kegg.r tables, six per unit "
                         "(go_up/go_down/kegg_up/kegg_down/gset_up/gset_down.csv); "
                         "empty unit tree writes an empty roster")
    ap.add_argument("--gmts", nargs="*", default=[], metavar="GMT",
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

    unit_sig: _t.Dict[_t.Tuple[str, str], _t.Dict[str, float]] = {}
    all_units: _t.Set[_t.Tuple[str, str]] = set()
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
                    per_term = unit_sig.setdefault(unit, {})
                    prev = per_term.get(tid)
                    per_term[tid] = padj if prev is None else min(prev, padj)
    for tid in sorted(dropped):
        print(f"[sig-sets] {tid} significant but absent from the set GMT "
              f"(no mapped membership); dropped", file=sys.stderr)

    rows = []
    for unit in sorted(all_units):
        genome, contrast = unit
        for tid in sorted(unit_sig.get(unit, {})):
            name = gmt_names[tid]
            rows.append([genome, contrast, name, path_set(name),
                         f"{unit_sig[unit][tid]:.6g}"])

    # Tokens index filesystem paths: two names must never share one.
    token_of: _t.Dict[str, str] = {}
    used: _t.Dict[str, str] = {}
    for name in sorted({r[2] for r in rows}):
        token = path_set(name)
        if token in used:
            token = f"{token}_{hashlib.sha1(name.encode()).hexdigest()[:6]}"
            print(f"[sig-sets] token collision on {path_set(name)!r}; "
                  f"{name!r} -> {token}", file=sys.stderr)
        used[token] = name
        token_of[name] = token
    for row in rows:
        row[3] = token_of[row[2]]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["genome", "contrast", "set", "set_token",
                         "ora_min_padj"])
        writer.writerows(rows)
    n_sig = sum(1 for u in all_units if u in unit_sig)
    print(f"[sig-sets] units={len(all_units)} ({n_sig} with >=1 "
          f"significant term) rows={len(rows)} -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
