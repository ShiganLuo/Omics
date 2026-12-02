#!/usr/bin/env python3
"""Compartment score (PC1) per cell type x age, with age-difference table.

Compartment analysis of Zeng et al., Cell 2026 (10.1016/
j.cell.2026.02.015), adapted: per group (cell type x age), the 100-kb
contact matrix is distance-normalized (observed / diagonal-mean), bins
with too few contacts are dropped, the Pearson correlation matrix
between bin profiles is computed, and the chromosome's PC1 is the
compartment score. The PC1 sign is fixed so the positive direction
correlates with the (optional) GC/CpG track (paper: CpG-dense bins
positive); without a track the sign is reported unfixed. The paper's
dcHiC differential-compartments test is NOT implemented; a per-bin
young-vs-old score difference (last age - first age) is emitted instead
and flagged as a descriptive adaptation.

Contacts input: --contacts GROUP=PATH (repeatable), GROUP =
CELLTYPE@AGE; file = 4-column TSV (chrom, pos_i, pos_j, count).

Usage:
    python compartment.py --contacts Glut@2mo=a.tsv --contacts Glut@18mo=b.tsv \
        --ages 2mo,9mo,18mo --gc gc.tsv --outdir out/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from aging_lib import setup_logger, write_tsv  # noqa: E402
from tad_boundary import load_matrix  # noqa: E402


def distance_normalize(M: np.ndarray) -> np.ndarray:
    """Observed / expected per diagonal (expected = diagonal mean)."""
    n = M.shape[0]
    E = np.zeros_like(M, dtype=float)
    for d in range(n):
        diag = np.diagonal(M, offset=d).astype(float)
        m = diag.mean() if diag.size else 0.0
        iu = np.arange(n - d)
        E[iu, iu + d] = m
        E[iu + d, iu] = m
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(M > 0, M / np.where(E > 0, E, 1.0), 0.0)
    return R


def compartment_pc1(R: np.ndarray, min_contacts: int
                    ) -> Optional[np.ndarray]:
    """PC1 of the Pearson correlation matrix of covered bins."""
    cov = R.sum(axis=1)
    keep = cov >= min_contacts
    if keep.sum() < 3:
        return None
    K = np.corrcoef(R[np.ix_(keep, keep)])
    if not np.all(np.isfinite(K)):
        K = np.nan_to_num(K, nan=0.0)
    w, V = np.linalg.eigh(K)
    pc1 = V[:, int(np.argmax(w))]
    out = np.full(R.shape[0], np.nan)
    out[keep] = pc1
    return out


def load_gc(path: Optional[str]) -> Dict[Tuple[str, int], float]:
    out: Dict[Tuple[str, int], float] = {}
    if not path:
        return out
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                out[(f[0], int(f[1]))] = float(f[2])
            except ValueError:
                continue
    return out


def run(args: argparse.Namespace, logger) -> int:
    ages = [a.strip() for a in str(args.ages).split(",") if a.strip()]
    if len(ages) < 2:
        logger.error("--ages expects >= 2 ordered labels")
        return 1
    groups: List[Tuple[str, str, str]] = []
    for kv in args.contacts:
        if "=" not in kv:
            logger.error(f"--contacts expects GROUP=PATH, got {kv!r}")
            return 1
        label, path = kv.split("=", 1)
        parts = label.split("@")
        if len(parts) != 2:
            logger.error(f"label {label!r} must be CELLTYPE@AGE")
            return 1
        if parts[1] not in ages:
            logger.error(f"age {parts[1]!r} not in --ages {ages}")
            return 1
        if not Path(path).exists():
            logger.error(f"contacts file not found: {path}")
            return 1
        groups.append((parts[0], parts[1], path))
    gc = load_gc(str(args.gc) if args.gc else None)

    score_rows: List[Sequence] = []
    scores: Dict[Tuple[str, str, str, int], float] = {}
    for ct, age, path in groups:
        mats = load_matrix(path, args.bin_size)
        for chrom, (M, mn) in sorted(mats.items()):
            R = distance_normalize(M)
            pc1 = compartment_pc1(R, args.min_contacts)
            if pc1 is None:
                continue
            if gc:
                gvals = np.array([gc.get((chrom, (mn + i) * args.bin_size),
                                         np.nan) for i in range(len(pc1))])
                ok = np.isfinite(pc1) & np.isfinite(gvals)
                if ok.sum() > 2 and np.std(gvals[ok]) > 0:
                    if np.corrcoef(pc1[ok], gvals[ok])[0, 1] < 0:
                        pc1 = -pc1
            for i in range(len(pc1)):
                if not np.isfinite(pc1[i]):
                    continue
                bin_i = i + mn
                scores[(ct, age, chrom, bin_i)] = float(pc1[i])
                score_rows.append([ct, age, chrom, bin_i,
                                   bin_i * args.bin_size,
                                   round(float(pc1[i]), 5)])

    delta_rows: List[Sequence] = []
    by_bin: Dict[Tuple[str, str, int], Dict[str, float]] = {}
    for (ct, age, chrom, bin_i), v in scores.items():
        by_bin.setdefault((ct, chrom, bin_i), {})[age] = v
    for (ct, chrom, bin_i), by_age in sorted(by_bin.items()):
        if ages[0] not in by_age or ages[-1] not in by_age:
            continue
        delta = by_age[ages[-1]] - by_age[ages[0]]
        delta_rows.append([ct, chrom, bin_i, bin_i * args.bin_size,
                           round(by_age[ages[0]], 5),
                           round(by_age[ages[-1]], 5),
                           round(delta, 5),
                           "A_to_B" if delta < 0 else "B_to_A"])

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / "compartment_scores.tsv"),
              ["cell_type", "age", "chrom", "bin", "pos", "pc1"],
              score_rows)
    write_tsv(str(args.outdir / "compartment_delta.tsv"),
              ["cell_type", "chrom", "bin", "pos", f"pc1_{ages[0]}",
               f"pc1_{ages[-1]}", "delta", "direction"], delta_rows)
    _plot(args, scores, ages, logger)
    logger.info(f"wrote compartment tables ({len(score_rows)} bin scores, "
                f"{len(delta_rows)} deltas; dcHiC NOT implemented - the "
                "delta table is descriptive)")
    return 0


def _plot(args, scores: Dict[Tuple[str, str, str, int], float],
          ages: Sequence[str], logger) -> None:
    if not args.format:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cts = sorted({k[0] for k in scores})
    chroms = sorted({k[2] for k in scores})
    if not cts or not chroms:
        return
    chrom = chroms[0]
    fig, ax = plt.subplots(figsize=(9, 1.2 * len(cts)))
    for r, ct in enumerate(cts):
        for k, age in enumerate(ages):
            pts = sorted((bin_i * args.bin_size, v)
                         for (c, a, ch, bin_i), v in scores.items()
                         if c == ct and a == age and ch == chrom)
            if not pts:
                continue
            xs, ys = zip(*pts)
            ax.plot(xs, np.array(ys) + (len(cts) - 1 - r), lw=0.6,
                    alpha=0.7 + 0.1 * k, label=f"{ct} {age}" if r == 0 else None)
    ax.set_xlabel(f"position on {chrom} (bp)")
    ax.set_ylabel("PC1 (per cell type row)")
    ax.legend(fontsize=6, frameon=False)
    fig.tight_layout()
    for fmt in args.format:
        out = Path(args.outdir) / f"compartment_pc1.{fmt}"
        fig.savefig(out, dpi=args.dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="compartment.py",
        description="Compartment score per group + age delta "
                    "(Zeng et al. Cell 2026, adapted).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-c", "--contacts", action="append", required=True,
                   help="GROUP=PATH contacts TSV (GROUP=CELLTYPE@AGE)")
    p.add_argument("-a", "--ages", type=str, required=True,
                   help="ordered age labels (>=2)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("-b", "--bin-size", type=int, default=100000)
    p.add_argument("--min-contacts", type=int, default=5,
                   help="minimum bin contact sum to keep a bin")
    p.add_argument("--gc", type=Path, default=None,
                   help="optional GC/CpG track TSV (chrom, pos, value) "
                        "for PC1 sign fixing")
    p.add_argument("-f", "--format", action="append", default=None,
                   help="figure format, repeatable")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("Compartment",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
