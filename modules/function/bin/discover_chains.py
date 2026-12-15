#!/usr/bin/env python3
"""Discover design comparison chains for the set_locus chain rules.

Reads the pseudobulk GO/KEGG units file plus each tissue/counter
compare_design.json (written by the pseudobulk step), walks every
comparison's consecutive contrasts (experimental[i] == control[i+1]) and
writes one TSV row per (counter, mode, tissue, comparison, cell_type,
set) whose chain has >= 2 contrasts present in the unit tree. Comparisons
with a single contrast are skipped (the per-unit rank_aligned figure
already covers them).

Output policy (user-selected method per row):
- Only ORA-significant sets are output: every contrast of the chain must
  have the set's hypergeometric padj < 0.05 (min over up/down directions).
  Non-significant rows are kept with figure=skip for audit.
- figure=set_locus  when the chain has >= 3 contrasts, or when GSEA is
  significant (padj < 0.05) in EVERY contrast;
- figure=concordance otherwise (ORA significant but GSEA not, chain of 2).

The stats manifest (--stat-manifest) maps each unit to its six go-kegg.r
ORA tables and GSEA gsea.csv so the policy is evaluated on real statistics
(ora_source reads the tables verbatim, padj=1 padding).
"""
import argparse
import csv
import json
import os
import sys

import ora_source

ORA_CUT = 0.05
GSEA_CUT = 0.05


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--units", default="",
                        help="units.txt of the pseudobulk_ora_gsea index checkpoint "
                             "(discovery mode)")
    parser.add_argument("--designs", nargs="*", default=[],
                        help="compare_design.json files (root/<tissue>/<counter>)")
    parser.add_argument("--sig-sets", default="",
                        help="sig_sets.tsv roster of the significant "
                             "GO/KEGG sets (discovery mode; data-driven, no "
                             "configured set list)")
    parser.add_argument("--stat-manifest", default="",
                        help="TSV: unit<TAB>gsea.csv<TAB>go_kegg_sets.gmt"
                             "<TAB>go_up<TAB>go_down<TAB>kegg_up<TAB>kegg_down"
                             "<TAB>gset_up<TAB>gset_down (per unit)")
    parser.add_argument("--policy-in", default="",
                        help="raw chains TSV from the discovery stage: when "
                             "given, skip discovery and annotate these rows "
                             "with figure/reason from the stats manifest")
    parser.add_argument("--out", required=True)
    return parser.parse_args(argv)


def chain_of(comparison, items):
    """Order a comparison's contrast items into one consecutive chain."""
    if len(items) < 2:
        return None
    heads = [i for i, it in enumerate(items)
             if not any(j != i and items[j]["experimental"] == it["control"]
                        for j in range(len(items)))]
    if len(heads) != 1:
        sys.stderr.write(f"skip {comparison}: no unique chain head\n")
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
    if len(chain) != len(items):
        sys.stderr.write(f"skip {comparison}: contrasts outside the walk\n")
        return None
    return chain


def read_rows(path):
    for sep in ("\t", ","):
        try:
            with open(path, newline="") as fh:
                rows = list(csv.DictReader(fh, delimiter=sep))
            if rows and len(rows[0]) > 1:
                return rows
        except Exception:
            continue
    return []


_ID_SUFFIX = __import__("re").compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+|gset(?::[0-9]+)?)\)$")


def norm_set(name):
    """Comparison key that ignores the per-unit '(ID)' collision suffix."""
    return _ID_SUFFIX.sub("", str(name))

def path_set(name):
    return str(name).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")


def ora_min_padj(entry, set_name):
    """min(up, down) ORA padj of one set in one unit (UnitOra, padded 1).

    Same rows extract_ora writes into the per-set ora.tsv (which exists
    only for ORA-significant units); the policy reads the six tables for
    every unit.
    """
    pair = entry.stats(set_name)
    return min(pair["up"]["padj"], pair["down"]["padj"])


def gsea_padj(path, set_name):
    for row in read_rows(path):
        if norm_set(row.get("pathway", "")) == norm_set(set_name):
            try:
                return float(row["padj"])
            except (KeyError, TypeError, ValueError):
                return None
    return None


HEADER = ["counter", "mode", "tissue", "comparison", "cell_type", "set",
          "contrasts"]


def policy_columns(row, stats):
    """figure/reason/ora_max_padj/gsea_min_padj for one raw chain row."""
    counter, mode, tissue, comp, cell_type, set_name, contrasts = row
    names = contrasts.split(",")
    if mode == "te":
        return ["skip", "", "", "TE-level unit, gene sets not applicable"]
    ora_p, gsea_p = [], []
    for name in names:
        unit = f"{counter}/{mode}/{tissue}/{name}/{cell_type}"
        entry = stats.get(unit)
        if not entry:
            return ["skip", "", "", "missing stats manifest entry"]
        o = ora_min_padj(entry, set_name)
        ora_p.append(o)
        gsea_p.append(entry.gsea_padj(set_name))
    ora_max = max(ora_p)
    gsea_vals = [g for g in gsea_p if g is not None]
    gsea_min = min(gsea_vals) if gsea_vals else ""
    if ora_max >= ORA_CUT:
        return ["skip", str(ora_max), str(gsea_min),
                f"ORA ns (max padj {ora_max:.3g} >= {ORA_CUT})"]
    if len(names) >= 3:
        return ["set_locus", str(ora_max), str(gsea_min),
                "chain >= 3 contrasts"]
    if len(gsea_vals) != len(names):
        return ["skip", str(ora_max), str(gsea_min),
                "GSEA row absent from gsea.csv (not evaluable)"]
    if max(gsea_vals) < GSEA_CUT:
        return ["set_locus", str(ora_max), str(gsea_min),
                "GSEA significant in every contrast"]
    return ["concordance", str(ora_max), str(gsea_min),
            "ORA significant, GSEA ns"]


def read_stats(path):
    """unit -> UnitOra from the per-unit stats manifest (tables parsed once)."""
    stats = {}
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("unit\t"):
                continue
            (unit, gsea, gmt, go_up, go_down, kegg_up, kegg_down,
             gset_up, gset_down) = ln.rstrip("\n").split("\t")
            stats[unit] = ora_source.UnitOra(
                gmt, gsea, [go_up, kegg_up, gset_up],
                [go_down, kegg_down, gset_down])
    return stats


def write_rows(path, rows, header):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")


def main():
    args = parse_args(sys.argv[1:])
    if args.policy_in:
        with open(args.policy_in) as fh:
            fh.readline()
            raw = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
        stats = read_stats(args.stat_manifest) if args.stat_manifest else {}
        rows, n_skip = [], 0
        for row in raw:
            extra = policy_columns(row, stats)
            if extra[0] == "skip":
                n_skip += 1
            rows.append(row + extra)
        write_rows(args.out, rows, HEADER + ["figure", "ora_max_padj",
                                             "gsea_min_padj", "reason"])
        print(f"annotated {len(rows)} chain rows "
              f"({n_skip} skipped by policy) -> {args.out}")
        return

    if not (args.units and args.sig_sets):
        raise SystemExit("discovery mode requires --units and --sig-sets")
    roster = {}
    with open(args.sig_sets) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            counter, mode, tissue, contrast, set_name = ln.rstrip("\n").split("\t")[:5]
            key = contrast[len(tissue) + 1:] if contrast.startswith(tissue + "_") else contrast
            comp = key.split(".", 1)[0]
            roster.setdefault((counter, mode, tissue, comp), set()).add(set_name)
    with open(args.units) as fh:
        units = [ln.strip() for ln in fh if ln.strip()]
    tree = {}
    for unit in units:
        counter, mode, tissue, contrast, cell_type = unit.split("/")
        key = (counter, mode, tissue)
        tree.setdefault(key, {}).setdefault(contrast, set()).add(cell_type)

    # map (tissue, counter) -> design dict, keyed from the file path layout
    design_by_tc = {}
    for path in args.designs:
        tissue_of = os.path.basename(os.path.dirname(os.path.dirname(path)))
        counter_of = os.path.basename(os.path.dirname(path))
        with open(path) as fh:
            design_by_tc[(tissue_of, counter_of)] = json.load(fh)

    rows = []
    for (counter, mode, tissue), contrasts_ct in tree.items():
        design = design_by_tc.get((tissue, counter))
        if not design or tissue not in design:
            continue
        grouped = {}
        for name in design[tissue]:
            if "." not in name:
                continue
            comp, _pair = name.split(".", 1)
            info = design[tissue][name]
            unit_contrast = next(
                (uc for uc in contrasts_ct
                 if uc in (name, f"{tissue}_{name}")), None)
            if unit_contrast is None:
                continue
            grouped.setdefault(comp, []).append(
                {"contrast": unit_contrast,
                 "control": info["control_group_name"],
                 "experimental": info["experimental_group_name"]})
        for comp, items in sorted(grouped.items()):
            chain = chain_of(comp, items)
            if not chain:
                continue
            names = [it["contrast"] for it in chain]
            if not all(n in contrasts_ct for n in names):
                sys.stderr.write(
                    f"skip {tissue}/{counter}/{mode} {comp}: "
                    f"missing contrasts in unit tree\n")
                continue
            cell_types = set.intersection(*(contrasts_ct[n] for n in names))
            comp_sets = roster.get((counter, mode, tissue, comp), set())
            for cell_type in sorted(cell_types):
                for set_name in sorted(comp_sets):
                    rows.append([counter, mode, tissue, comp, cell_type,
                                 set_name, ",".join(names)])

    write_rows(args.out, rows, HEADER)
    print(f"discovered {len(rows)} set_locus chain units -> {args.out}")


if __name__ == "__main__":
    main()
