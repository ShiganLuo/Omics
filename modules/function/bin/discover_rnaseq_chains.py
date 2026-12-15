#!/usr/bin/env python3
"""Discover and annotate RNAseq set_locus chains for the chain rules.

Two modes, mirroring modules/function/bin/discover_chains.py:

discovery (default): reads the rnaseq_ora_gsea units file plus the
significant-set roster and the module chain config (one entry per chain:
name + ordered contrasts), validates each chain against the workflow
``comparisons`` config (experimental[i] == control[i+1]; the declared
order IS the chain order and is never re-sorted) and writes one TSV row
per (genome, chain, set) whose set is ORA significant in at least one
chain contrast.  Chains with a single contrast are rejected at config
validation (the per-unit rank_aligned figure already covers them).

policy (--policy-in): annotates raw chain rows with figure/reason from
real statistics:
- Only ORA-significant sets are output: every contrast of the chain must
  have the set's hypergeometric padj < 0.05 (min over up/down directions).
  Non-significant rows are kept with figure=skip for audit.
- figure=set_locus  when the chain has >= 3 contrasts, or when GSEA is
  significant (padj < 0.05) in EVERY contrast;
- figure=concordance otherwise (ORA significant but GSEA not, chain of 2).

The stats manifest (--stat-manifest) maps each unit to its six go-kegg.r
ORA tables and GSEA gsea.csv so the policy is evaluated on real statistics
(ora_source reads the tables verbatim, padj=1 padding).

Output columns (both modes):
    genome  chain  set  contrasts  [figure  ora_max_padj  gsea_min_padj  reason]
"""
import argparse
import json
import os
import sys

from discover_chains import ora_min_padj, read_stats

ORA_CUT = 0.05
GSEA_CUT = 0.05


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--units", default="",
                        help="units.txt of the rnaseq_ora_gsea index "
                             "checkpoint (discovery mode)")
    parser.add_argument("--sig-sets", default="",
                        help="sig_sets.tsv roster of the significant "
                             "GO/KEGG sets (discovery mode)")
    parser.add_argument("--comparisons", default="",
                        help="JSON dict genome -> contrast -> "
                             "{control_group_name, experimental_group_name} "
                             "(workflow comparisons config; discovery mode)")
    parser.add_argument("--chains", default="",
                        help="JSON dict genome -> [{name, contrasts: [...]}, "
                             "...] (module chain config; discovery mode)")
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


HEADER = ["genome", "chain", "set", "contrasts"]


def validate_chain(genome, entry, comparisons, units):
    """One configured chain entry; returns [(contrast, control, exp)] or raises."""
    name = entry.get("name") or ""
    contrasts = entry.get("contrasts") or []
    where = f"Params.function.{genome}.rnaseq_ora_gsea.chains entry {name!r}"
    if not name:
        raise ValueError(f"{where}: 'name' is empty")
    if len(contrasts) < 2:
        raise ValueError(f"{where}: needs >= 2 contrasts, got {contrasts}")
    if len(set(contrasts)) != len(contrasts):
        raise ValueError(f"{where}: duplicate contrasts in {contrasts}")
    items = []
    for c in contrasts:
        if c not in units:
            raise ValueError(
                f"{where}: contrast {c!r} has no unit in the discovered tree "
                f"(expected the DESeq2 TEcount table for {genome}/{c})")
        info = (comparisons or {}).get(c)
        if not info:
            raise ValueError(
                f"{where}: contrast {c!r} missing from the workflow "
                f"comparisons config (genome {genome})")
        items.append({"contrast": c,
                      "control": info["control_group_name"],
                      "experimental": info["experimental_group_name"]})
    for i in range(len(items) - 1):
        if items[i]["experimental"] != items[i + 1]["control"]:
            raise ValueError(
                f"{where}: not a consecutive chain at {items[i]['contrast']} "
                f"-> {items[i + 1]['contrast']} "
                f"(experimental {items[i]['experimental']!r} != "
                f"control {items[i + 1]['control']!r}); the declared order "
                f"is the chain order and is never re-sorted")
    return items


def policy_columns(row, stats):
    """figure/reason/ora_max_padj/gsea_min_padj for one raw chain row."""
    genome, chain, set_name, contrasts = row
    names = contrasts.split(",")
    ora_p, gsea_p = [], []
    for name in names:
        unit = f"{genome}/{name}"
        entry = stats.get(unit)
        if not entry:
            return ["skip", "", "", "missing stats manifest entry"]
        ora_p.append(ora_min_padj(entry, set_name))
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

    if not (args.units and args.sig_sets and args.comparisons and args.chains):
        raise SystemExit(
            "discovery mode requires --units, --sig-sets, --comparisons "
            "and --chains")
    roster = {}
    with open(args.sig_sets) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            genome, contrast, set_name = ln.rstrip("\n").split("\t")[:3]
            roster.setdefault((genome, contrast), set()).add(set_name)
    units_by_genome = {}
    with open(args.units) as fh:
        for ln in fh:
            unit = ln.strip()
            if unit:
                genome, contrast = unit.split("/", 1)
                units_by_genome.setdefault(genome, set()).add(contrast)
    comparisons = json.loads(args.comparisons)
    chains_cfg = json.loads(args.chains)

    rows = []
    seen_names = set()
    for genome in sorted(chains_cfg):
        entries = chains_cfg[genome] or []
        unit_contrasts = units_by_genome.get(genome, set())
        for entry in entries:
            name = entry.get("name") or ""
            if (genome, name) in seen_names:
                raise ValueError(
                    f"duplicate chain name {name!r} for genome {genome}")
            seen_names.add((genome, name))
            items = validate_chain(genome, entry,
                                   comparisons.get(genome, {}),
                                   unit_contrasts)
            names = [it["contrast"] for it in items]
            comp_sets = set()
            for c in names:
                comp_sets |= roster.get((genome, c), set())
            for set_name in sorted(comp_sets):
                rows.append([genome, name, set_name, ",".join(names)])

    write_rows(args.out, rows, HEADER)
    print(f"discovered {len(rows)} set_locus chain units -> {args.out}")


if __name__ == "__main__":
    main()
