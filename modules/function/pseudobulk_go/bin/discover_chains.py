#!/usr/bin/env python3
"""Discover design comparison chains for the set_locus_chain rule.

Reads the pseudobulk GO/KEGG units file plus each tissue/counter
compare_design.json (written by the pseudobulk step), walks every
comparison's consecutive contrasts (experimental[i] == control[i+1]) and
writes one TSV row per (counter, mode, tissue, comparison, cell_type,
set) whose chain has >= 2 contrasts present in the unit tree. Comparisons
with a single contrast are skipped (the per-unit rank_aligned figure
already covers them).
"""
import argparse
import json
import os
import sys


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--units", required=True,
                        help="units.txt of the pseudobulk_go index checkpoint")
    parser.add_argument("--designs", nargs="*", default=[],
                        help="compare_design.json files (root/<tissue>/<counter>)")
    parser.add_argument("--sets", nargs="+", required=True,
                        help="configured set_focus gene sets")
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


def main():
    args = parse_args(sys.argv[1:])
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
            for cell_type in sorted(cell_types):
                for set_name in args.sets:
                    rows.append([counter, mode, tissue, comp, cell_type,
                                 set_name, ",".join(names)])

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\t".join(["counter", "mode", "tissue", "comparison",
                            "cell_type", "set", "contrasts"]) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    print(f"discovered {len(rows)} set_locus_chain units "
          f"({len(args.sets)} sets) -> {args.out}")


if __name__ == "__main__":
    main()
