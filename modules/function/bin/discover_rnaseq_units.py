#!/usr/bin/env python3
"""Discover RNAseq ORA/GSEA units under the diff_expression tree.

Scans ``<indir>/<genome>/<contrast>/TEcount/<contrast>.TEcount_Gene.name.tsv``
(the RNAseq DESeq2 TEcount gene-level contract of
modules/function/polygenomes/function.smk) and writes one
``genome/contrast`` unit line per table to the output file.

``--genomes`` scopes the scan to the enabled genomes (module config
``Params.function.<genome>.rnaseq_ora_gsea.enabled``); an empty list scans
every genome directory present.  Units are sorted (genome, contrast) for
deterministic downstream joins.
"""
import argparse
import os
import sys


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indir", required=True,
                        help="diff_expression root (one dir per genome)")
    parser.add_argument("--genomes", nargs="*", default=None,
                        help="enabled genome scope; omitted = every genome "
                             "dir, bare flag = no genome")
    parser.add_argument("--out", required=True, help="units.txt to write")
    return parser.parse_args(argv)


def discover(indir, genomes):
    """List 'genome/contrast' units under indir (sorted).

    genomes=None scans every genome directory (standalone use); an
    explicit list is the enabled-genome scope and an empty list scans
    nothing."""
    if genomes is None:
        scope = sorted(
            d for d in os.listdir(indir)
            if os.path.isdir(os.path.join(indir, d)))
    else:
        scope = sorted(genomes)
    units = []
    for genome in scope:
        gdir = os.path.join(indir, genome)
        if not os.path.isdir(gdir):
            print(f"[units] genome dir absent, skipped: {gdir}",
                  file=sys.stderr)
            continue
        for contrast in sorted(os.listdir(gdir)):
            table = os.path.join(
                gdir, contrast, "TEcount",
                f"{contrast}.TEcount_Gene.name.tsv")
            if os.path.isfile(table):
                units.append(f"{genome}/{contrast}")
            else:
                print(f"[units] no DEG table for {genome}/{contrast} "
                      f"({table}); skipped", file=sys.stderr)
    return units


def main():
    args = parse_args(sys.argv[1:])
    if not os.path.isdir(args.indir):
        raise SystemExit(f"--indir is not a directory: {args.indir}")
    units = discover(args.indir, args.genomes)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as fh:
        for u in units:
            fh.write(u + "\n")
    print(f"[units] {len(units)} RNAseq units -> {args.out}")


if __name__ == "__main__":
    main()
