"""Discover pseudobulk DEG enrichment units under the pseudobulk output tree.

Scans ``<root>/<tissue>/<counter>/<mode_dir>/deg_<tissue>/<contrast>/<cell_type>/``
for ``<contrast>_<cell_type>_DEG.csv`` tables and writes one
``counter/mode/tissue/contrast/cell_type`` unit line per table to the output
file (empty file when nothing is found). Also writes the shared-anchor alias
map: wire contrasts with identical content (one contrast registered under
several comparison keys) map to the first key in wire order, so enrichment
rules can reuse the canonical unit's outputs instead of recomputing them.
"""
import argparse
import glob
import json
import logging
import os
import re
import sys
from typing import Any, Dict, List, Optional, Tuple

logger = logging.getLogger("discover_units")


def parse_args(argv: List[str]) -> argparse.Namespace:
    """Parse CLI arguments; modes/mode-dirs arrive as JSON (config-native form)."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True,
                        help="pseudobulk output tree root")
    parser.add_argument("--counters", default="[]",
                        help='JSON list of counters to restrict to, e.g. '
                             '["scTE"]; empty list = consume every counter')
    parser.add_argument("--modes", default="[]",
                        help='JSON list of DEG modes to restrict to, e.g. '
                             '["gene","te"]; empty list = consume every '
                             'mode found on disk')
    parser.add_argument("--mode-dirs", required=True,
                        help='JSON dict mode -> DEG dir name, e.g. {"gene":"deg_pseudobulk_gene"}')
    parser.add_argument("--include-subclusters", action="store_true",
                        help="keep subcluster cell types (names matching "
                             "_C[0-9]+(C[0-9]+)*$); excluded by default")
    parser.add_argument("--out", required=True,
                        help="units.txt output path (one unit per line)")
    parser.add_argument("--alias-out", default="",
                        help="unit_alias.tsv output path "
                             "(counter/tissue/alias/canonical per line)")
    return parser.parse_args(argv)


SUBCLUSTER_RE = re.compile(r"_C[0-9]+(C[0-9]+)*$")


def scan_units(root: str, modes: List[str], mode_dirs: Dict[str, str],
               include_subclusters: bool = False,
               counters: Optional[List[str]] = None) -> List[str]:
    """List 'counter/mode/tissue/contrast/cell_type' units under root.

    A unit is valid only when the DEG table lives at the exact pseudobulk
    contract path (``deg_<tissue>`` mirrors ``<tissue>``, file name is
    ``<contrast>_<cell_type>_DEG.csv``) and its mode dir maps back to a
    requested mode. Returns sorted unit lines for deterministic output.
    """
    mode_of = {v: k for k, v in mode_dirs.items()}
    unknown = sorted(set(modes) - set(mode_dirs))
    if unknown:
        logger.warning(f"modes without a known mode dir are ignored: {unknown}")
    pattern = os.path.join(root, "*", "*", "deg_pseudobulk*",
                           "deg_*", "*", "*", "*_DEG.csv")
    units = set()
    for path in glob.glob(pattern):
        rel = os.path.relpath(path, root).split(os.sep)
        if len(rel) != 7:
            continue
        tissue, counter, mode_dir, deg_tissue, contrast, cell_type, fname = rel
        if deg_tissue != f"deg_{tissue}":
            continue
        if fname != f"{contrast}_{cell_type}_DEG.csv":
            continue
        mode = mode_of.get(mode_dir)
        if mode is None:
            if mode_dir.startswith("deg_pseudobulk_"):
                mode = mode_dir[len("deg_pseudobulk_"):]
            else:
                mode = mode_dir
        if modes and mode not in modes:
            continue
        if counters and counter not in counters:
            continue
        if not include_subclusters and SUBCLUSTER_RE.search(cell_type):
            continue
        units.add(f"{counter}/{mode}/{tissue}/{contrast}/{cell_type}")
    return sorted(units)


def write_units(units: List[str], out_path: str) -> None:
    """Write sorted unit lines to out_path (empty file when no unit found)."""
    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("\n".join(units) + ("\n" if units else ""))


def contrast_content_key(entry: Dict[str, Any]) -> Tuple[Any, ...]:
    """Identity of one wire contrast entry (group labels + sample lists)."""
    return (entry.get("control_group_name"), entry.get("experimental_group_name"),
            tuple(entry.get("control_samples") or ()),
            tuple(entry.get("experimental_samples") or ()))


def scan_aliases(root: str, units: List[str]) -> List[Tuple[str, str, str, str]]:
    """Shared-anchor alias rows (counter, tissue, alias, canonical) under root.

    Wire contrasts with identical content (one contrast registered under
    several comparison keys by design chains sharing an anchor pair) map to
    the first key in wire order. Only contrasts that actually have DEG units
    are considered; rows are sorted for deterministic output.
    """
    present: Dict[Tuple[str, str], set] = {}
    for unit in units:
        counter, _mode, tissue, contrast, _cell_type = unit.split("/")
        present.setdefault((counter, tissue), set()).add(contrast)
    rows: List[Tuple[str, str, str, str]] = []
    for (counter, tissue), contrasts in sorted(present.items()):
        path = os.path.join(root, tissue, counter, "compare_design.json")
        if not os.path.isfile(path):
            continue
        with open(path) as fh:
            design = json.load(fh)
        by_content: Dict[Tuple[Any, ...], List[str]] = {}
        for key in (design.get(tissue) or {}):
            token = f"{tissue}_{key}"
            if token not in contrasts:
                continue
            entry = design[tissue][key]
            by_content.setdefault(contrast_content_key(entry), []).append(token)
        for group in by_content.values():
            for alias in group[1:]:
                rows.append((counter, tissue, alias, group[0]))
    return sorted(rows)


def write_aliases(rows: List[Tuple[str, str, str, str]], out_path: str) -> None:
    """Write the alias map TSV (header + one row per aliased contrast)."""
    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("counter\ttissue\talias_contrast\tcanonical_contrast\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")


def setup_logging() -> None:
    """Configure logging to stderr with timestamped level format."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        stream=sys.stderr,
    )


def main() -> None:
    """Parse arguments, scan units, write the units + alias files, log counts."""
    setup_logging()
    args = parse_args(sys.argv[1:])
    modes = json.loads(args.modes)
    mode_dirs = json.loads(args.mode_dirs)
    units = scan_units(args.root, modes, mode_dirs,
                       include_subclusters=args.include_subclusters,
                       counters=json.loads(args.counters))
    write_units(units, args.out)
    logger.info(f"Discovered {len(units)} unit(s) under {args.root}")
    if args.alias_out:
        rows = scan_aliases(args.root, units)
        write_aliases(rows, args.alias_out)
        logger.info(f"Shared-anchor alias map: {len(rows)} row(s) -> {args.alias_out}")


if __name__ == "__main__":
    main()
