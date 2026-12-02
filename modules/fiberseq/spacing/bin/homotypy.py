#!/usr/bin/env python3
"""Fiber homotypy analysis over ligation-derived molecule pairs (LASSI).

Statistical layer of Zhang et al. 2026 (bioRxiv 10.64898/2026.06.02.729033,
"Single-molecule nucleosome spacing coordinates chromatin fiber
interactions"): given a pairs table of interacting chromatin-fiber molecules
(each side carrying a fiber type from fiber_typing.py), computes

- type-pair odds-ratio heatmap (observed vs type-shuffled pairs, Fisher);
- fiber homotypy score: odds ratio of the identical / similar / dissimilar
  categories of the type-pair matrix, where "similar" means adjacent on
  the NRL-ordered diagonal (paper Fig. 2C);
- distance-binned homotypy decay with per-bin shuffled controls;
- stratified comparisons (e.g. within vs across TAD / compartment /
  histone modification) via Wald tests on log2 OR collections;
- condition (perturbation) columns: per-condition homotypy + Wald tests.

The pairs TSV must carry: m1, m2, type1, type2, chrom, distance.
Optional columns enable stratified tests: within_tad, same_compartment,
same_histone, condition (values are free-form labels).

Usage:
    python homotypy.py --pairs lassi_pairs.tsv --outdir out/ \
        --n-shuffle 100 --seed 8
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

_FAMILY_BIN = Path(__file__).resolve().parent.parent.parent / "bin"
if str(_FAMILY_BIN) not in sys.path:
    sys.path.insert(0, str(_FAMILY_BIN))
from _fiberlib import (  # noqa: E402
    bh_fdr,
    setup_logger,
    write_tsv,
)

REQUIRED_COLS = ["m1", "m2", "type1", "type2", "chrom", "distance"]
STRATIFY_COLS = ["within_tad", "same_compartment", "same_histone"]


def fisher_or(a: int, b: int, c: int, d: int) -> Tuple[float, float]:
    """Fisher exact OR and p on [[a, b], [c, d]]; degenerate -> (1.0, 1.0)."""
    from scipy.stats import fisher_exact
    if a + b == 0 or c + d == 0 or a + c == 0 or b + d == 0:
        return 1.0, 1.0
    try:
        orv, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    except ValueError:
        return 1.0, 1.0
    if not np.isfinite(orv):
        orv = 1.0
    return float(orv), float(p)


def check_molecule_types(df: pd.DataFrame) -> Dict[str, str]:
    """Molecule -> type map; a molecule with two types is an input error."""
    mol_type: Dict[str, str] = {}
    for m, t in pd.concat([df[["m1", "type1"]].rename(
            columns={"m1": "m", "type1": "t"}),
            df[["m2", "type2"]].rename(columns={"m2": "m", "type2": "t"})]
    ).itertuples(index=False):
        prev = mol_type.setdefault(str(m), str(t))
        if prev != str(t):
            raise ValueError(
                f"molecule {m} carries two fiber types ({prev}, {t}); "
                "the pairs table is inconsistent")
    return mol_type


def shuffled_type_map(mol_type: Dict[str, str], rng: np.random.RandomState
                       ) -> Dict[str, str]:
    """Permute type labels over molecules (keeps type marginals)."""
    mols = list(mol_type)
    types = [mol_type[m] for m in mols]
    rng.shuffle(types)
    return dict(zip(mols, types))


def pair_counts(df: pd.DataFrame, types: Sequence[str],
                tmap: Optional[Dict[str, str]] = None
                ) -> np.ndarray:
    """Symmetric type-pair count matrix (optionally under a shuffled map)."""
    idx = {t: i for i, t in enumerate(types)}
    M = np.zeros((len(types), len(types)), dtype=np.int64)
    for r in df.itertuples(index=False):
        t1 = str(r.type1) if tmap is None else tmap[str(r.m1)]
        t2 = str(r.type2) if tmap is None else tmap[str(r.m2)]
        i, j = idx.get(t1), idx.get(t2)
        if i is None or j is None:
            continue
        M[i, j] += 1
        if i != j:
            M[j, i] += 1
    return M


def order_types_by_nrl(type_nrl: Optional[Dict[str, int]],
                       types: Sequence[str]) -> List[str]:
    """Types ordered by NRL when a type->NRL map is provided (paper's
    diagonal ordering); fallback: lexicographic."""
    if type_nrl:
        return sorted(types, key=lambda t: (type_nrl.get(t, 10 ** 9), t))
    return sorted(types)


def category_matrix(types_ordered: Sequence[str]) -> np.ndarray:
    """0 identical, 1 similar (one step off-diagonal), 2 dissimilar."""
    n = len(types_ordered)
    C = np.full((n, n), 2, dtype=np.int8)
    np.fill_diagonal(C, 0)
    for k in range(n - 1):
        C[k, k + 1] = 1
        C[k + 1, k] = 1
    return C


def homotypy_or(M_obs: np.ndarray, M_shuf: np.ndarray, C: np.ndarray,
                category: int) -> Tuple[float, float]:
    """Fisher OR of a category (0/1/2) observed vs shuffled counts."""
    m = C == category
    a = int(M_obs[m].sum())
    b = int(M_obs[~m].sum())
    c = int(M_shuf[m].sum())
    d = int(M_shuf[~m].sum())
    return fisher_or(a, b, c, d)


def run(args: argparse.Namespace, logger) -> int:
    df = pd.read_csv(args.pairs, sep="\t")
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        logger.error(f"pairs table missing required column(s): {missing}; "
                     f"required = {REQUIRED_COLS}")
        return 1
    df["distance"] = pd.to_numeric(df["distance"], errors="coerce")
    df = df.dropna(subset=["distance"])
    if len(df) < args.min_pairs:
        logger.error(f"only {len(df)} usable pairs (< {args.min_pairs})")
        return 1
    mol_type = check_molecule_types(df)
    types = sorted(set(mol_type.values()))
    logger.info(f"pairs={len(df)} molecules={len(mol_type)} types={types}")

    type_nrl = _load_nrl(args.type_nrl, types, logger)
    types_ordered = order_types_by_nrl(type_nrl, types)
    C = category_matrix(types_ordered)

    rng = np.random.RandomState(args.seed)
    M_obs = pair_counts(df, types_ordered)
    shufs = [pair_counts(df, types_ordered, shuffled_type_map(mol_type, rng))
             for _ in range(args.n_shuffle)]
    M_shuf = np.mean(shufs, axis=0)

    pair_rows, pair_p = [], []
    n = len(types_ordered)
    for i in range(n):
        for j in range(i, n):
            obs = int(M_obs[i, j])
            exp = float(M_shuf[i, j])
            orv, p = fisher_or(obs, int(M_obs.sum() - obs),
                               int(round(exp)), int(M_shuf.sum() - round(exp)))
            pair_rows.append([types_ordered[i], types_ordered[j], obs,
                              round(exp, 3), round(orv, 4), p])
            pair_p.append(p)
    qs = bh_fdr(pair_p)
    for row, q in zip(pair_rows, qs):
        row.append(round(q, 8))
    score_rows = []
    for cat, name in ((0, "identical"), (1, "similar"), (2, "dissimilar")):
        orv, p = homotypy_or(M_obs, M_shuf, C, cat)
        score_rows.append([name, round(orv, 4), p])

    decay_rows = _distance_decay(df, mol_type, types_ordered, C,
                                 args, logger)
    strat_rows = _stratified(df, mol_type, types_ordered, C, args, logger)

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / "pair_or.tsv"),
              ["type_i", "type_j", "observed", "shuffled_expected",
               "odds_ratio", "p_value", "q_bh"], pair_rows)
    write_tsv(str(args.outdir / "homotypy_score.tsv"),
              ["category", "odds_ratio", "p_value"], score_rows)
    write_tsv(str(args.outdir / "distance_decay.tsv"),
              ["bin_lo", "bin_hi", "n_pairs", "or_identical",
               "or_similar", "or_dissimilar", "p_identical"], decay_rows)
    write_tsv(str(args.outdir / "stratified_tests.tsv"),
              ["factor", "level", "n_pairs", "log2_or_identical",
               "mean_type_log2or", "n_types", "wald_z", "wald_p",
               "q_bh"], strat_rows)
    _plot(args, types_ordered, M_obs, M_shuf, decay_rows, logger)
    logger.info(f"wrote homotypy tables for {len(df)} pairs")
    return 0


def _load_nrl(path: Optional[Path], types: Sequence[str], logger
              ) -> Dict[str, int]:
    """Optional TSV mapping fiber_type -> nrl (from fiber_typing summary)."""
    if not path:
        return {}
    nrl: Dict[str, int] = {}
    tbl = pd.read_csv(path, sep="\t")
    col = "nrl_est" if "nrl_est" in tbl.columns else "nrl"
    for r in tbl.itertuples(index=False):
        nrl[str(getattr(r, "fiber_type"))] = int(getattr(r, col))
    logger.info(f"loaded NRL map for {len(nrl)} types from {path}")
    return nrl


def _distance_decay(df: pd.DataFrame, mol_type: Dict[str, str],
                    types_ordered: Sequence[str], C: np.ndarray,
                    args: argparse.Namespace, logger) -> List[Sequence]:
    """Per distance bin: identical/similar/dissimilar OR vs in-bin shuffle."""
    edges = np.unique(np.exp(np.linspace(
        np.log(max(df["distance"].min(), 1.0)),
        np.log(df["distance"].max()), args.n_bins + 1)))
    rows: List[Sequence] = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sub = df[(df["distance"] >= lo) & (df["distance"] < hi)]
        if len(sub) < args.min_pairs_bin:
            continue
        rng = np.random.RandomState(args.seed)
        M_o = pair_counts(sub, types_ordered)
        shufs = [pair_counts(sub, types_ordered,
                             shuffled_type_map(mol_type, rng))
                 for _ in range(max(args.n_shuffle // 4, 10))]
        M_s = np.mean(shufs, axis=0)
        or_id, p_id = homotypy_or(M_o, M_s, C, 0)
        or_sim, _ = homotypy_or(M_o, M_s, C, 1)
        or_dis, _ = homotypy_or(M_o, M_s, C, 2)
        rows.append([int(lo), int(hi), len(sub), round(or_id, 4),
                     round(or_sim, 4), round(or_dis, 4), p_id])
    return rows


def _stratified(df: pd.DataFrame, mol_type: Dict[str, str],
                types_ordered: Sequence[str], C: np.ndarray,
                args: argparse.Namespace, logger) -> List[Sequence]:
    """Per stratification column and level: pooled identical log2 OR +
    per-type log2 OR collection; Wald test between the two levels."""
    from scipy.stats import norm
    rng = np.random.RandomState(args.seed)
    rows: List[Sequence] = []
    wald_p: List[float] = []
    factors_done: List[str] = []
    factors = [c for c in STRATIFY_COLS + ["condition"] if c in df.columns]
    for factor in factors:
        levels = sorted(set(str(x) for x in df[factor].tolist()))
        if len(levels) != 2:
            logger.info(f"factor {factor}: {len(levels)} levels "
                        f"({levels[:4]}); need exactly 2, skipped")
            continue
        coll: Dict[str, List[float]] = {}
        meta: Dict[str, Tuple[int, float]] = {}
        for lv in levels:
            sub = df[df[factor].astype(str) == lv]
            if len(sub) < args.min_pairs_bin:
                continue
            M_o = pair_counts(sub, types_ordered)
            shufs = [pair_counts(sub, types_ordered,
                                 shuffled_type_map(mol_type, rng))
                     for _ in range(max(args.n_shuffle // 4, 10))]
            M_s = np.mean(shufs, axis=0)
            or_id, _ = homotypy_or(M_o, M_s, C, 0)
            per_type = []
            for i in range(len(types_ordered)):
                a = int(M_o[i, i])
                b = int(M_o.sum() - a)
                c = int(round(M_s[i, i]))
                d = int(M_s.sum() - c)
                if a + c > 0 and b + d > 0:
                    per_type.append(np.log2(max(or_id_val(a, b, c, d), 1e-6)))
            coll[lv] = per_type
            meta[lv] = (len(sub), np.log2(max(or_id, 1e-6)))
        if len(coll) != 2:
            continue
        (lv_a, lv_b) = levels[0], levels[1]
        la, lb = np.array(coll[lv_a]), np.array(coll[lv_b])
        if len(la) >= 2 and len(lb) >= 2:
            se = np.sqrt(la.var(ddof=1) / len(la) + lb.var(ddof=1) / len(lb))
            z = float((la.mean() - lb.mean()) / se) if se > 0 else 0.0
        else:
            z, se = 0.0, 0.0
        p = float(2 * norm.sf(abs(z))) if se > 0 else 1.0
        wald_p.append(p)
        factors_done.append(factor)
        for lv in (lv_a, lv_b):
            rows.append([factor, lv, meta[lv][0],
                         round(meta[lv][1], 4),
                         round(float(np.mean(coll[lv])), 4), len(coll[lv]),
                         round(z, 4), p, None])
    if not rows:
        return rows
    qs = bh_fdr(wald_p) if wald_p else []
    q_by_factor = dict(zip(factors_done, qs))
    for row in rows:
        row[8] = round(q_by_factor.get(row[0], 1.0), 8)
    return rows


def or_id_val(a: int, b: int, c: int, d: int) -> float:
    orv, _ = fisher_or(a, b, c, d)
    return orv


def _plot(args: argparse.Namespace, types_ordered: Sequence[str],
          M_obs: np.ndarray, M_shuf: np.ndarray,
          decay_rows: Sequence[Sequence], logger) -> None:
    """OR heatmap (log2 obs/shuffled) + distance-decay curve."""
    if not args.format:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5),
                             gridspec_kw={"width_ratios": [1, 1.4]})
    ratio = np.log2(np.divide(M_obs, np.maximum(M_shuf, 0.5)))
    cap = float(np.nanpercentile(np.abs(ratio), 95)) or 1.0
    im = axes[0].pcolormesh(ratio, cmap="RdBu_r", vmin=-cap, vmax=cap)
    n = len(types_ordered)
    axes[0].set_xticks(np.arange(n) + 0.5)
    axes[0].set_xticklabels(types_ordered, rotation=45, ha="right",
                            fontsize=7)
    axes[0].set_yticks(np.arange(n) + 0.5)
    axes[0].set_yticklabels(types_ordered, fontsize=7)
    axes[0].set_title("log2 obs/shuffled pair counts", fontsize=9)
    fig.colorbar(im, ax=axes[0], shrink=0.8)
    if decay_rows:
        mids = [(r[0] + r[1]) / 2 for r in decay_rows]
        axes[1].plot(mids, [r[3] for r in decay_rows], "o-", ms=3,
                     label="identical")
        axes[1].plot(mids, [r[4] for r in decay_rows], "s--", ms=3,
                     label="similar")
        axes[1].plot(mids, [r[5] for r in decay_rows], "^:", ms=3,
                     label="dissimilar")
        axes[1].axhline(1.0, color="grey", lw=0.6)
        axes[1].set_xscale("log")
        axes[1].set_xlabel("pair distance (bp)")
        axes[1].set_ylabel("homotypy odds ratio")
        axes[1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    for fmt in args.format:
        out = args.outdir / f"homotypy.{fmt}"
        fig.savefig(out, dpi=args.dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="homotypy.py",
        description="Fiber homotypy statistics over ligation molecule pairs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-p", "--pairs", type=Path, required=True,
                   help="pairs TSV (m1, m2, type1, type2, chrom, distance; "
                        "optional within_tad/same_compartment/"
                        "same_histone/condition)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--type-nrl", type=Path, default=None,
                   help="TSV mapping fiber_type -> nrl (fiber_typing "
                        "summary) to order the type diagonal")
    p.add_argument("-n", "--n-shuffle", type=int, default=100,
                   help="type-shuffle permutations")
    p.add_argument("--n-bins", type=int, default=12,
                   help="log-spaced distance bins for the decay curve")
    p.add_argument("--min-pairs", type=int, default=200,
                   help="minimum pairs overall")
    p.add_argument("--min-pairs-bin", type=int, default=50,
                   help="minimum pairs per distance bin / stratum")
    p.add_argument("--seed", type=int, default=8)
    p.add_argument("-f", "--format", action="append", default=None,
                   help="figure format, repeatable (png/pdf/svg/...)")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("Homotypy",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if not Path(args.pairs).exists():
        logger.error(f"input not found: {args.pairs}")
        return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
