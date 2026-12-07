#!/usr/bin/env python
"""Discover cell-communication units from compare_design.json files.

Writes one samples.tsv row per (counter, tissue, sample_id) unit and one
contrasts.tsv row per (counter, tissue, comparison) unit, restricted to the
comparisons/counters/tissues configured in scope.  Sample groups and the
"control vs experimental" contrast labels come from compare_design.json
(pseudobulk output contract) — no directory scanning.
"""

import argparse
import json
import os
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tissues", required=True,
                   help="JSON list of tissue keys in scope")
    p.add_argument("--counters", required=True,
                   help="JSON list of counter keys in scope")
    p.add_argument("--comparisons", default="[]",
                   help="JSON list of comparison names in scope; empty = all")
    p.add_argument("--design-root", required=True,
                   help="Root holding {tissue}/{counter}/compare_design.json")
    p.add_argument("--samples-out", required=True)
    p.add_argument("--contrasts-out", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    tissues = json.loads(args.tissues)
    counters = json.loads(args.counters)
    comparisons = json.loads(args.comparisons)
    if not tissues:
        raise ValueError("--tissues is empty: pass the tissue keys in scope")
    if not counters:
        raise ValueError("--counters is empty: pass the counter keys in scope")

    sample_rows = {}   # (counter, tissue, sample_id) -> groups
    contrast_rows = []
    missing_designs = []

    for tissue in tissues:
        for counter in counters:
            design_path = os.path.join(
                args.design_root, tissue, counter, "compare_design.json")
            if not os.path.isfile(design_path):
                missing_designs.append(design_path)
                continue
            with open(design_path) as fh:
                design = json.load(fh)
            tissue_block = design.get(tissue) or {}
            for key, entry in sorted(tissue_block.items()):
                comparison = key.split(".", 1)[0]
                if comparisons and comparison not in comparisons:
                    continue
                derived = key.split(".", 1)[1] if "." in key else key
                control = entry.get("control_group_name") or ""
                experimental = entry.get("experimental_group_name") or ""
                control_samples = entry.get("control_samples") or []
                experimental_samples = entry.get("experimental_samples") or []
                if not control or not experimental:
                    raise ValueError(
                        f"{design_path}: entry {key} lacks "
                        f"control_group_name/experimental_group_name")
                if not control_samples or not experimental_samples:
                    raise ValueError(
                        f"{design_path}: entry {key} lacks control/experimental "
                        f"sample lists")
                contrast_rows.append({
                    "counter": counter,
                    "tissue": tissue,
                    "comparison": comparison,
                    "key": key,
                    "contrast_token": f"{tissue}_{key}",
                    "label": f"{control} vs {experimental}",
                    "control_group": control,
                    "experimental_group": experimental,
                    "control_samples": ",".join(control_samples),
                    "experimental_samples": ",".join(experimental_samples),
                })
                for group, samples in ((control, control_samples),
                                       (experimental, experimental_samples)):
                    for sample_id in samples:
                        rec = sample_rows.setdefault(
                            (counter, tissue, sample_id),
                            {"counter": counter, "tissue": tissue,
                             "sample_id": sample_id, "groups": set()})
                        rec["groups"].add(group)

    if missing_designs:
        raise ValueError(
            "compare_design.json not found (run the pseudobulk DE layer "
            f"first): {missing_designs}")
    if not contrast_rows:
        raise ValueError(
            "no contrasts in scope — check Params.cell_communication "
            f"tissues={tissues} counters={counters} comparisons={comparisons}")

    os.makedirs(os.path.dirname(os.path.abspath(args.samples_out)),
               exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.contrasts_out)),
               exist_ok=True)

    with open(args.samples_out, "w") as fh:
        fh.write("counter\ttissue\tsample_id\tgroups\n")
        for key in sorted(sample_rows):
            rec = sample_rows[key]
            fh.write("\t".join([
                rec["counter"], rec["tissue"], rec["sample_id"],
                ",".join(sorted(rec["groups"]))]) + "\n")

    with open(args.contrasts_out, "w") as fh:
        cols = ["counter", "tissue", "comparison", "key", "contrast_token",
                "label", "control_group", "experimental_group",
                "control_samples", "experimental_samples"]
        fh.write("\t".join(cols) + "\n")
        for rec in sorted(contrast_rows,
                          key=lambda r: (r["counter"], r["tissue"],
                                         r["comparison"], r["key"])):
            fh.write("\t".join(str(rec[c]) for c in cols) + "\n")

    print(f"discovered {len(sample_rows)} sample units and "
          f"{len(contrast_rows)} contrast units", file=sys.stderr)


if __name__ == "__main__":
    main()
