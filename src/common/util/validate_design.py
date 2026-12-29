#!/usr/bin/env python3
"""validate_design.py - design JSON (design v2) validation and expansion listings.

Usage:
    python src/common/util/validate_design.py <design.json>

What it does:
    1. Shape validation: design v2 is the only accepted shape (groups flat at
       top level, comparisons nested per tissue, top-level overlap/tests); the
       legacy per-tissue flat shape is rejected.
    2. Prints the derived comparison list (comparison name ->
       <control>_vs_<test>, with tissue/coding/control/test).
    3. Prints the overlap expansion (analysis -> members -> source entry) and
       fails when a member is not a derived comparison of this design, listing
       all valid derived names.

Exit code: 0 = passed; 1 = validation failed (error message on stderr).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from src.common.util.MetaUtil import (design_derived_entries,  # noqa: E402
                                      load_json_no_dup_keys,
                                      normalize_design)


def main(argv=None) -> int:
    """Validate a design JSON file and print derived comparisons and overlap expansion.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments; ``None`` uses ``sys.argv[1:]``.

    Returns
    -------
    int
        0 when validation and overlap resolution succeed, 1 on failure
        (details written to stderr).
    """
    ap = argparse.ArgumentParser(
        description="Validate a design JSON and list derived comparisons and overlap expansion")
    ap.add_argument("design", help="design JSON file")
    args = ap.parse_args(argv)

    try:
        design = load_json_no_dup_keys(args.design)
        design = (design.get("design", design)
                  if isinstance(design, dict) else design)
        shape = normalize_design(design)
        derived = design_derived_entries(design)
    except ValueError as e:
        print(f"[FAIL] {e}", file=sys.stderr)
        return 1

    print(f"[OK] design shape valid: {args.design}")
    print(f"\n== derived comparisons ({len(derived)}) ==")
    for name in sorted(derived):
        e = derived[name]
        print(f"  {name}"
              f"\n      tissue={e['tissue']} comparison={e['comparison']}"
              f" coding={e['coding']}"
              f" control={e.get('control')} test={e.get('test')}"
              f" groups={e.get('groups')}")

    print(f"\n== overlap expansion ({len(shape.overlap)} analyses) ==")
    for analysis, members in shape.overlap.items():
        print(f"  {analysis}: {len(members)} members")
        for m in members:
            src = derived.get(m)
            if src is None:
                print(f"[FAIL] {analysis}: member {m} is not a derived comparison of this design",
                      file=sys.stderr)
                return 1
            print(f"    {m}  <- {src['tissue']}/{src['comparison']}"
                  f" ({src['coding']})")
    print("\n[PASS] all overlap members resolve to derived comparisons")
    return 0


if __name__ == "__main__":
    sys.exit(main())
