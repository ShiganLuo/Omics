#!/usr/bin/env python3
"""TAD boundary remodeling with age: insulation, boundary probability, age-DB.

Contact-map side of Zeng et al., Cell 2026 (10.1016/j.cell.2026.02.015):

- insulation score per 25-kb bin: mean contact frequency inside the
  window x window diamond around each bin (window = 10 bins, paper),
  normalized by the group's mean diamond value;
- boundaries: TopDom-style local minima of the smoothed insulation
  (bins whose smoothed insulation is a local minimum and at/below the
  chromosome median);
- boundary probability per cell type x age x bin: the fraction of that
  group's matrices (replicates / single cells) calling a boundary;
- age-differential boundaries (age-DB): per bin a 3 (age groups) x 2
  (boundary / not) contingency summed over replicates, chi-square test,
  BH FDR < 1e-3 AND max-min boundary probability > 0.05 (paper's rule).

Contacts input: --contacts GROUP=PATH (repeatable) where GROUP =
CELLTYPE@AGE or CELLTYPE@AGE@REP; each file is a 4-column TSV
(chrom, pos_i, pos_j, count) at --bin-size resolution.

Usage:
    python tad_boundary.py --contacts Glut@2mo=a.tsv --contacts Glut@9mo=b.tsv \
        --contacts Glut@18mo=c.tsv --ages 2mo,9mo,18mo --outdir out/
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from aging_lib import bh_fdr, setup_logger, write_tsv  # noqa: E402

Group = Tuple[str, str]  # cell_type, age


def parse_contacts_label(label: str) -> Tuple[Group, str]:
    parts = label.split("@")
    if len(parts) < 2:
        raise ValueError(f"--contacts label {label!r} must be "
                         "CELLTYPE@AGE[@REP]")
    return (parts[0], parts[1]), label


def load_matrix(path: str, bin_size: int
                ) -> Dict[str, Tuple[np.ndarray, int]]:
    """4-col TSV -> per-chrom dense contact matrices + bin offsets.

    Bin index = position // bin_size; the per-chrom matrix dimension is
    (max_bin + 1). Returns {chrom: (matrix, min_bin)}.
    """
    per_chrom: Dict[str, Dict[Tuple[int, int], float]] = defaultdict(dict)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            try:
                pi, pj, c = int(f[1]), int(f[2]), float(f[3])
            except ValueError:
                continue
            per_chrom[f[0]][(pi // bin_size, pj // bin_size)] = c
    out: Dict[str, Tuple[np.ndarray, int]] = {}
    for chrom, cells in per_chrom.items():
        mx = max(max(i, j) for i, j in cells)
        mn = min(min(i, j) for i, j in cells)
        n = mx - mn + 1
        M = np.zeros((n, n), dtype=float)
        for (i, j), c in cells.items():
            M[i - mn, j - mn] = c
            M[j - mn, i - mn] = c
        out[chrom] = (M, mn)
    return out


def insulation_scores(M: np.ndarray, window: int) -> np.ndarray:
    """Mean diamond contact around each bin, normalized by matrix mean."""
    n = M.shape[0]
    ins = np.full(n, np.nan)
    for i in range(window, n - window):
        block = M[i - window:i, i:i + window]
        ins[i] = block.mean()
    positive = ins[np.isfinite(ins) & (ins > 0)]
    norm = positive.mean() if positive.size else 1.0
    return ins / norm


def call_boundaries(ins: np.ndarray, smooth: int
                    ) -> np.ndarray:
    """TopDom-style local minima of the smoothed insulation."""
    s = np.convolve(ins, np.ones(smooth) / smooth, mode="same")
    med = np.nanmedian(s)
    is_b = np.zeros(len(s), dtype=bool)
    for i in range(1, len(s) - 1):
        if not np.isfinite(s[i]):
            continue
        if s[i] <= s[i - 1] and s[i] <= s[i + 1] and s[i] <= med:
            is_b[i] = True
    return is_b


def run(args: argparse.Namespace, logger) -> int:
    ages = [a.strip() for a in str(args.ages).split(",") if a.strip()]
    if len(ages) != 3:
        logger.error("--ages expects exactly 3 labels (young,mid,old)")
        return 1
    entries = []
    for kv in args.contacts:
        if "=" not in kv:
            logger.error(f"--contacts expects GROUP=PATH, got {kv!r}")
            return 1
        label, path = kv.split("=", 1)
        group, full = parse_contacts_label(label)
        if group[1] not in ages:
            logger.error(f"age {group[1]!r} not in --ages {ages}")
            return 1
        if not Path(path).exists():
            logger.error(f"contacts file not found: {path}")
            return 1
        entries.append((group, full, path))
    cell_types = sorted({g[0] for g, _f, _p in entries})
    if not cell_types:
        logger.error("no --contacts inputs")
        return 1
    logger.info(f"cell types: {cell_types}; ages: {ages}")

    ins_rows: List[Sequence] = []
    boundary_rows: List[Sequence] = []
    prob_acc: Dict[Tuple[str, str, str, int], List[int]] = defaultdict(list)
    domain_counts: List[Sequence] = []
    for group, full, path in entries:
        mats = load_matrix(path, args.bin_size)
        ct, age = group
        for chrom, (M, mn) in sorted(mats.items()):
            ins = insulation_scores(M, args.window)
            valid = np.isfinite(ins)
            mu = np.nanmean(ins[valid]) if valid.any() else 0.0
            sd = np.nanstd(ins[valid]) if valid.any() else 1.0
            z = (ins - mu) / (sd if sd > 0 else 1.0)
            is_b = call_boundaries(ins, args.smooth)
            for i in range(len(ins)):
                if not np.isfinite(ins[i]):
                    continue
                pos = (mn + i) * args.bin_size
                ins_rows.append([full, ct, age, chrom, i + mn, pos,
                                 round(float(ins[i]), 5),
                                 round(float(z[i]), 4)])
                if is_b[i]:
                    boundary_rows.append([full, ct, age, chrom, i + mn, pos,
                                          round(float(ins[i]), 5)])
                prob_acc[(ct, age, chrom, i + mn)].append(int(is_b[i]))
            edges = np.where(is_b)[0]
            starts = np.concatenate(([0], edges + 1))
            ends = np.concatenate((edges, [len(ins) - 1]))
            sizes = ends - starts + 1
            sizes = sizes[(sizes > 1) & np.isfinite(ins[starts]).all()]
            domain_counts.append([full, ct, age, chrom, int(len(edges)),
                                  round(float(sizes.mean() * args.bin_size
                                              / 1e6), 4) if sizes.size else 0.0])

    from scipy.stats import chi2_contingency
    db_rows: List[Sequence] = []
    pvals: List[float] = []
    probs: Dict[Tuple[str, str, int], Dict[str, float]] = defaultdict(dict)
    for (ct, age, chrom, bin_i), flags in prob_acc.items():
        probs[(ct, chrom, bin_i)][age] = float(np.mean(flags))
    for (ct, chrom, bin_i), by_age in probs.items():
        if not all(a in by_age for a in ages):
            continue
        counts = [int(round(prob_acc[(ct, a, chrom, bin_i)].count(1)))
                  for a in ages]
        totals = [len(prob_acc[(ct, a, chrom, bin_i)]) for a in ages]
        table = [[counts[k], totals[k] - counts[k]] for k in range(3)]
        if any(t == 0 for t in totals) or sum(counts) == 0:
            continue
        try:
            chi2, p, _dof, _exp = chi2_contingency(table)
        except ValueError:
            continue
        pv = [by_age[a] for a in ages]
        db_rows.append([ct, chrom, bin_i, bin_i * args.bin_size,
                        round(pv[0], 4), round(pv[1], 4), round(pv[2], 4),
                        round(max(pv) - min(pv), 4),
                        round(float(chi2), 4), float(p)])
        pvals.append(float(p))
    qs = bh_fdr(pvals) if pvals else []
    kept = []
    for row, q in zip(db_rows, qs):
        row.append(round(q, 10))
        if q < args.db_fdr and row[7] > args.db_prob_diff:
            row.append("age-DB")
            kept.append(row)
        else:
            row.append("")
    prob_rows = [[ct, age, chrom, bin_i, bin_i * args.bin_size,
                  round(pv, 4)]
                 for (ct, age, chrom, bin_i), flags in prob_acc.items()
                 if all(a in probs[(ct, chrom, bin_i)] for a in ages)
                 for pv in [probs[(ct, chrom, bin_i)].get(age, float("nan"))]]

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / "insulation.tsv"),
              ["group", "cell_type", "age", "chrom", "bin", "pos",
               "insulation", "z"], ins_rows)
    write_tsv(str(args.outdir / "boundaries.tsv"),
              ["group", "cell_type", "age", "chrom", "bin", "pos",
               "insulation"], boundary_rows)
    write_tsv(str(args.outdir / "boundary_probability.tsv"),
              ["cell_type", "age", "chrom", "bin", "pos",
               "boundary_probability"], prob_rows)
    write_tsv(str(args.outdir / "age_db.tsv"),
              ["cell_type", "chrom", "bin", "pos", "prob_1", "prob_2",
               "prob_3", "prob_range", "chi2", "p_value", "q_bh", "class"],
              db_rows)
    write_tsv(str(args.outdir / "domain_counts.tsv"),
              ["group", "cell_type", "age", "chrom", "n_boundaries",
               "mean_domain_mb"], domain_counts)
    logger.info(f"wrote TAD boundary tables; age-DB candidates: {len(kept)}")
    return 0


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="tad_boundary.py",
        description="Insulation / boundary probability / age-DB "
                    "(Zeng et al. Cell 2026).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-c", "--contacts", action="append", required=True,
                   help="GROUP=PATH contacts TSV (GROUP=CELLTYPE@AGE[@REP], "
                        "file = chrom, pos_i, pos_j, count)")
    p.add_argument("-a", "--ages", type=str, required=True,
                   help="exactly 3 ordered age labels")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("-b", "--bin-size", type=int, default=25000)
    p.add_argument("-w", "--window", type=int, default=10,
                   help="insulation diamond half-window (bins; paper: 10)")
    p.add_argument("--smooth", type=int, default=3,
                   help="insulation smoothing window (bins)")
    p.add_argument("--db-fdr", type=float, default=1e-3,
                   help="age-DB FDR cutoff (paper: 1e-3)")
    p.add_argument("--db-prob-diff", type=float, default=0.05,
                   help="age-DB boundary probability range cutoff")
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("TadBoundary",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
