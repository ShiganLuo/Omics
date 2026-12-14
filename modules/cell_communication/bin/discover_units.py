#!/usr/bin/env python
"""Discover cell-communication units from compare_design.json files.

Writes one samples.tsv row per (counter, tissue, sample_id) unit and one
contrasts.tsv row per (counter, tissue, comparison) unit, restricted to the
comparisons/counters/tissues configured in scope.  Sample groups and the
"control vs experimental" contrast labels come from compare_design.json
(pseudobulk output contract) — no directory scanning.

Usage:
    discover_units.py --tissues '["T1","T2"]' --counters '["scTE"]' --comparisons '["cmpA"]' --design-root designs --samples-out out/samples.tsv --contrasts-out out/contrasts.tsv
    discover_units.py -t '["T1"]' -c '["scTE"]' -d designs -s out/samples.tsv -x out/contrasts.tsv -l out/discover_units.log
"""

import argparse
import json
import os
import sys

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
from _ccclib import setup_logger


def parse_args() -> argparse.Namespace:
    """Parse CLI options; scope options stay JSON-array strings."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tissues", "-t", required=True,
                   help="JSON list of tissue keys in scope")
    p.add_argument("--counters", "-c", required=True,
                   help="JSON list of counter keys in scope")
    p.add_argument("--comparisons", "-p", default="[]",
                   help="JSON list of comparison names in scope; empty = all")
    p.add_argument("--design-root", "-d", required=True,
                   help="Root holding {tissue}/{counter}/compare_design.json")
    p.add_argument("--samples-out", "-s", required=True)
    p.add_argument("--contrasts-out", "-x", required=True)
    p.add_argument("--log", "-l", default=None,
                   help="Optional log file path; parent directory is created")
    return p.parse_args()


def load_scope(args: argparse.Namespace) -> tuple[list[str], list[str], list[str]]:
    """Decode the JSON-array scope arguments and reject an empty scope."""
    tissues = json.loads(args.tissues)
    counters = json.loads(args.counters)
    comparisons = json.loads(args.comparisons)
    if not tissues:
        raise ValueError("--tissues is empty: pass the tissue keys in scope")
    if not counters:
        raise ValueError("--counters is empty: pass the counter keys in scope")
    return tissues, counters, comparisons


def load_designs(
    design_root: str, tissues: list[str], counters: list[str]
) -> tuple[list[tuple[str, str, str, dict]], list[str]]:
    """Read every in-scope compare_design.json and collect absent paths."""
    designs = []
    missing_designs = []
    for tissue in tissues:
        for counter in counters:
            design_path = os.path.join(
                design_root, tissue, counter, "compare_design.json")
            if not os.path.isfile(design_path):
                missing_designs.append(design_path)
                continue
            with open(design_path) as fh:
                designs.append((tissue, counter, design_path, json.load(fh)))
    return designs, missing_designs


def collect_units(
    designs: list[tuple[str, str, str, dict]], comparisons: list[str]
) -> tuple[dict, list[dict]]:
    """Expand design entries into sample rows and contrast rows."""
    sample_rows = {}   # (counter, tissue, sample_id) -> groups
    contrast_rows = []
    for tissue, counter, design_path, design in designs:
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
    return sample_rows, contrast_rows


def write_tables(samples_out: str, contrasts_out: str, sample_rows: dict,
                 contrast_rows: list[dict]) -> None:
    """Write samples.tsv and contrasts.tsv in deterministic sorted order."""
    os.makedirs(os.path.dirname(os.path.abspath(samples_out)),
                exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(contrasts_out)),
                exist_ok=True)

    with open(samples_out, "w") as fh:
        fh.write("counter\ttissue\tsample_id\tgroups\n")
        for key in sorted(sample_rows):
            rec = sample_rows[key]
            fh.write("\t".join([
                rec["counter"], rec["tissue"], rec["sample_id"],
                ",".join(sorted(rec["groups"]))]) + "\n")

    with open(contrasts_out, "w") as fh:
        cols = ["counter", "tissue", "comparison", "key", "contrast_token",
                "label", "control_group", "experimental_group",
                "control_samples", "experimental_samples"]
        fh.write("\t".join(cols) + "\n")
        for rec in sorted(contrast_rows,
                          key=lambda r: (r["counter"], r["tissue"],
                                         r["comparison"], r["key"])):
            fh.write("\t".join(str(rec[c]) for c in cols) + "\n")


def main() -> None:
    """Parse args, load designs, collect units, write tables, log totals."""
    args = parse_args()
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)),
                    exist_ok=True)
    logger = setup_logger("discover_units", stream=sys.stdout,
                          log_file=args.log)
    tissues, counters, comparisons = load_scope(args)
    designs, missing_designs = load_designs(
        args.design_root, tissues, counters)
    sample_rows, contrast_rows = collect_units(designs, comparisons)
    if missing_designs:
        raise ValueError(
            "compare_design.json not found (run the pseudobulk DE layer "
            f"first): {missing_designs}")
    if not contrast_rows:
        raise ValueError(
            "no contrasts in scope — check Params.cell_communication "
            f"tissues={tissues} counters={counters} comparisons={comparisons}")
    write_tables(args.samples_out, args.contrasts_out,
                 sample_rows, contrast_rows)
    logger.info(f"discovered {len(sample_rows)} sample units and "
                f"{len(contrast_rows)} contrast units")


if __name__ == "__main__":
    main()
