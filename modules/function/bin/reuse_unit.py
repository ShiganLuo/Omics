#!/usr/bin/env python3
"""Copy canonical unit outputs into an alias unit directory (one receipt line).

A shared-anchor alias unit reuses the canonical unit's products instead of
recomputing identical enrichment: every copy is declared with ``--copy`` and,
optionally, ``--then`` runs one follow-up command after all copies landed
(the GSEA alias copies gsea.csv and then re-renders the per-unit figures).

Usage:
    python reuse_unit.py --dest <dir> \\
        --copy <src> [<src> ...] --copy <src>:<dstname> [...] \\
        [--then '<full command>']

``--copy <src>`` keeps the basename, ``--copy <src>:<dstname>`` renames the
copy inside ``--dest`` (split on the LAST colon, so absolute source paths
always parse).  The follow-up command runs through the shell with the
receipt's own quoting, and its exit code is this script's exit code.
"""
import argparse
import os
import shutil
import subprocess
import sys
import typing as _t


def parse_args(argv: _t.List[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dest", required=True,
                        help="destination directory (created if missing)")
    parser.add_argument("--copy", nargs="+", action="append", default=[],
                        metavar="SPEC",
                        help="<src> or <src>:<dstname>; repeatable")
    parser.add_argument("--then", default="",
                        help="full shell command run after every copy "
                             "succeeded (optional)")
    return parser.parse_args(argv)


def resolve(spec: str) -> _t.Tuple[str, str]:
    """(source path, destination basename or relative path) of one --copy."""
    if ":" in spec:
        src, dst = spec.rsplit(":", 1)
        return src, dst
    return spec, os.path.basename(spec)


def main(argv: _t.Optional[_t.List[str]] = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    specs = [s for group in args.copy for s in group]
    if not specs:
        print("reuse_unit: nothing to copy (--copy is required)", file=sys.stderr)
        return 2

    dest = args.dest
    os.makedirs(dest, exist_ok=True)
    for spec in specs:
        src, dst = resolve(spec)
        if not os.path.isfile(src):
            print(f"reuse_unit: source not found: {src}", file=sys.stderr)
            return 1
        target = os.path.join(dest, dst)
        os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
        shutil.copy(src, target)
        print(f"reuse_unit: {src} -> {target}")

    if args.then:
        print(f"reuse_unit: then {args.then}")
        completed = subprocess.run(args.then, shell=True)
        return completed.returncode
    print(f"reuse_unit: {len(specs)} file(s) copied into {dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
