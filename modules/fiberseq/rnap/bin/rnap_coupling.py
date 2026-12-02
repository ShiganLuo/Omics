#!/usr/bin/env python3
"""Transcription coupling between neighbouring genes on single fibres.

Coupling analysis of Tullius et al., Mol Cell 2024 (10.1016/
j.molcel.2024.08.013): for every pair of genes with TSS distance <
--max-distance (10 kb), reads spanning BOTH promoters (and accessible at
both, per rnap_footprint.py's promoter_accessible) contribute a 2x2
contingency of feature co-occupancy (both / only-i / only-j / neither);
the odds ratio of Fisher's exact test is the coupling measure.

Distances are binned so each bin holds a roughly equal number of
simultaneous-feature reads (paper's binning rule); each bin reports a
pooled OR with a bootstrap CI and, when a TAD BED is supplied, separate
within-TAD / across-TAD ORs with the resampling-based empirical p
(mean of per-resample Fisher p, paper's 10,000x distance matching).

Per-locus: a pair is "significantly coordinated" when OR > 1 and
p < 0.05 (paper's rule; no multiple-testing correction was applied in
the paper - reported here with a BH q column for reference).

Usage:
    python rnap_coupling.py --gene-reads s1.rnap_gene_reads.tsv \
        --genes genes.bed --feature ppp --outdir out/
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
    read_bed,
    setup_logger,
    write_tsv,
)


def load_gene_reads(paths: Sequence[Path]) -> pd.DataFrame:
    frames = [pd.read_csv(p, sep="\t") for p in paths]
    df = pd.concat(frames, ignore_index=True)
    df["fiber"] = df["sample"].astype(str) + ":" + df["fiber"].astype(str)
    return df


def feature_flag(df: pd.DataFrame, feature: str) -> pd.Series:
    """Boolean feature per read x gene from the gene_reads table."""
    if feature == "accessible":
        return df["promoter_accessible"].astype(str) == "yes"
    if feature not in df.columns:
        raise ValueError(f"feature {feature!r} not in gene_reads columns; "
                         "choices: accessible, ppp, pic, pol3, shifted_plus1")
    return pd.to_numeric(df[feature], errors="coerce").fillna(0) > 0


def accessible_fibers_by_gene(df: pd.DataFrame) -> Dict[str, set]:
    """Fibers whose promoter is accessible at each gene."""
    acc = df[df["promoter_accessible"].astype(str) == "yes"]
    return acc.groupby("gene")["fiber"].agg(set).to_dict()


def gene_pairs(genes: Sequence[Tuple[str, int, Optional[int], str, str]],
               max_distance: int) -> List[Tuple[int, int, int]]:
    """Same-chrom gene pairs with TSS distance < max_distance."""
    by_chrom: Dict[str, List[int]] = {}
    for i, g in enumerate(genes):
        by_chrom.setdefault(g[0], []).append(i)
    pairs = []
    for chrom, idxs in by_chrom.items():
        idxs.sort(key=lambda i: genes[i][1])
        for a in range(len(idxs)):
            for b in range(a + 1, len(idxs)):
                i, j = idxs[a], idxs[b]
                d = genes[j][1] - genes[i][1]
                if d >= max_distance:
                    break
                pairs.append((i, j, d))
    return pairs


def pair_contingency(fib_i: Dict[str, bool], fib_j: Dict[str, bool]
                     ) -> Tuple[int, int, int, int]:
    """(both, only_i, only_j, neither) over fibers covering both genes."""
    common = set(fib_i) & set(fib_j)
    b = sum(1 for f in common if fib_i[f] and fib_j[f])
    oi = sum(1 for f in common if fib_i[f] and not fib_j[f])
    oj = sum(1 for f in common if not fib_i[f] and fib_j[f])
    n = sum(1 for f in common if not fib_i[f] and not fib_j[f])
    return b, oi, oj, n


def fisher_or(b: int, oi: int, oj: int, n: int) -> Tuple[float, float]:
    from scipy.stats import fisher_exact
    if b + oi + oj + n == 0:
        return 1.0, 1.0
    try:
        orv, p = fisher_exact([[b, oi], [oj, n]], alternative="two-sided")
    except ValueError:
        return 1.0, 1.0
    if not np.isfinite(orv):
        orv = 10 ** 6
    return float(orv), float(p)


def run(args: argparse.Namespace, logger) -> int:
    df = load_gene_reads(args.gene_reads)
    flags = feature_flag(df, args.feature)
    df = df.assign(flag=flags)
    genes = parse_gene_bed(str(args.genes))
    gene_pos = {g[3]: (g[0], g[1]) for g in genes}
    acc_fibers = accessible_fibers_by_gene(df)
    per_gene_flags: Dict[str, Dict[str, bool]] = {}
    for r in df.itertuples(index=False):
        per_gene_flags.setdefault(str(r.gene), {})[str(r.fiber)] = bool(r.flag)

    pairs = gene_pairs(genes, args.max_distance)
    pairs = [(i, j, d) for i, j, d in pairs
             if genes[i][3] in per_gene_flags and genes[j][3] in per_gene_flags]
    logger.info(f"gene pairs < {args.max_distance} bp with data: {len(pairs)}")
    if not pairs:
        logger.error("no analysable gene pairs; check gene BED vs "
                     "gene_reads gene IDs")
        return 1

    tad_of = load_tads(str(args.tads), genes) if args.tads else {}

    rows: List[Sequence] = []
    pvals: List[float] = []
    for i, j, d in pairs:
        gi, gj = genes[i][3], genes[j][3]
        fi = {f: v for f, v in per_gene_flags[gi].items()
              if f in acc_fibers.get(gi, set())}
        fj = {f: v for f, v in per_gene_flags[gj].items()
              if f in acc_fibers.get(gj, set())}
        b, oi, oj, n = pair_contingency(fi, fj)
        orv, p = fisher_or(b, oi, oj, n)
        within = _same_tad(tad_of, gi, gj)
        rows.append([gi, gj, genes[i][0], d, within,
                     len(set(fi) & set(fj)), b, oi, oj, n,
                     round(orv, 4), p])
        pvals.append(p)
    qs = bh_fdr(pvals)
    for row, q in zip(rows, qs):
        row.append(round(q, 8))
        row.append("yes" if row[10] > 1 and row[11] < 0.05 else "no")

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / f"rnap_pair_coupling.{args.feature}.tsv"),
              ["gene_i", "gene_j", "chrom", "tss_distance", "within_tad",
               "n_reads_both_promoters", "n_both", "n_only_i", "n_only_j",
               "n_neither", "odds_ratio", "p_value", "q_bh",
               "significantly_coordinated"], rows)

    binned = bin_and_bootstrap(rows, args, logger)
    write_tsv(str(args.outdir / f"rnap_binned_or.{args.feature}.tsv"),
              ["bin", "lo", "hi", "n_pairs", "n_both", "or", "or_ci_lo",
               "or_ci_hi", "p", "or_within_tad", "or_across_tad",
               "p_within_vs_across"], binned)
    _plot(args, binned, logger)
    n_sig = sum(1 for r in rows if r[13] == "yes")
    logger.info(f"wrote coupling table: {len(rows)} pairs, "
                f"{n_sig} significantly coordinated (OR>1, p<0.05)")
    return 0


def parse_gene_bed(path: str) -> List[Tuple[str, int, Optional[int], str, str]]:
    from _fiberlib import open_maybe_gzip
    genes: List[Tuple[str, int, Optional[int], str, str]] = []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            try:
                tss = (int(f[1]) + int(f[2])) // 2
            except ValueError:
                continue
            genes.append((f[0], tss, None, f[3],
                          f[5] if len(f) > 5 and f[5] else "+"))
    return genes


def load_tads(path: str, genes) -> Dict[str, int]:
    """Gene -> TAD index (first overlapping TAD)."""
    tads = read_bed(path)
    by_chrom: Dict[str, List[Tuple[int, int, int]]] = {}
    for i, r in enumerate(tads):
        by_chrom.setdefault(r.chrom, []).append((r.start, r.end, i))
    out: Dict[str, int] = {}
    for g in genes:
        chrom, tss = g[0], g[1]
        for s, e, i in by_chrom.get(chrom, []):
            if s <= tss < e:
                out[g[3]] = i
                break
    return out


def _same_tad(tad_of: Dict[str, int], gi: str, gj: str) -> int:
    if not tad_of:
        return -1
    ti, tj = tad_of.get(gi), tad_of.get(gj)
    if ti is None or tj is None:
        return 0
    return int(ti == tj)


def bin_and_bootstrap(rows: Sequence[Sequence], args: argparse.Namespace,
                      logger) -> List[Sequence]:
    """Equal-simultaneous-count distance bins + bootstrap CI + TAD split."""
    from scipy.stats import fisher_exact
    usable = [r for r in rows if r[6] > 0]
    if not usable:
        return []
    usable.sort(key=lambda r: r[3])
    target = max(sum(r[6] for r in usable) / args.n_bins, 1)
    bins: List[List[Sequence]] = [[]]
    acc = 0
    for r in usable:
        bins[-1].append(r)
        acc += r[6]
        if acc >= target and len(bins) < args.n_bins:
            bins.append([])
            acc = 0
    rng = np.random.RandomState(args.seed)
    out: List[Sequence] = []
    for bi, chunk in enumerate(bins):
        if not chunk:
            continue
        dists = [r[3] for r in chunk]
        both = sum(r[6] for r in chunk)
        oi = sum(r[7] for r in chunk)
        oj = sum(r[8] for r in chunk)
        n = sum(r[9] for r in chunk)
        orv, p = fisher_or(both, oi, oj, n)
        boot = []
        boot_p = []
        for _ in range(args.n_boot):
            sample = [chunk[i] for i in
                      rng.randint(0, len(chunk), len(chunk))]
            bb = sum(r[6] for r in sample)
            bi_ = sum(r[7] for r in sample)
            bj = sum(r[8] for r in sample)
            bn = sum(r[9] for r in sample)
            bor, bp = fisher_or(bb, bi_, bj, bn)
            boot.append(np.log2(max(bor, 1e-6)))
            boot_p.append(bp)
        ci_lo = float(np.exp2(np.percentile(boot, 2.5)))
        ci_hi = float(np.exp2(np.percentile(boot, 97.5)))
        or_w = or_a = p_split = None
        if any(r[4] >= 0 for r in chunk):
            w = [r for r in chunk if r[4] == 1]
            a = [r for r in chunk if r[4] == 0]
            if w and a:
                or_w, _ = fisher_or(sum(r[6] for r in w), sum(r[7] for r in w),
                                    sum(r[8] for r in w), sum(r[9] for r in w))
                or_a, _ = fisher_or(sum(r[6] for r in a), sum(r[7] for r in a),
                                    sum(r[8] for r in a), sum(r[9] for r in a))
                p_split = float(np.mean(boot_p)) if boot_p else None
        out.append([bi + 1, min(dists), max(dists), len(chunk), both,
                    round(orv, 4), round(ci_lo, 4), round(ci_hi, 4), p,
                    round(or_w, 4) if or_w else None,
                    round(or_a, 4) if or_a else None, p_split])
    return out


def _plot(args: argparse.Namespace, binned: Sequence[Sequence], logger
          ) -> None:
    if not args.format:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    if binned:
        mids = [(r[1] + r[2]) / 2 / 1000 for r in binned]
        ors = [r[5] for r in binned]
        los = [r[6] if r[6] is not None else r[5] for r in binned]
        his = [r[7] if r[7] is not None else r[5] for r in binned]
        ax.errorbar(mids, ors, yerr=[np.array(ors) - np.array(los),
                                     np.array(his) - np.array(ors)],
                    fmt="o-", ms=4, capsize=3)
    ax.axhline(1.0, color="grey", lw=0.7)
    ax.set_xlabel("TSS distance (kb)")
    ax.set_ylabel(f"coupling odds ratio ({args.feature})")
    fig.tight_layout()
    for fmt in args.format:
        out = args.outdir / f"rnap_coupling.{args.feature}.{fmt}"
        fig.savefig(out, dpi=args.dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="rnap_coupling.py",
        description="Same-fibre transcription coupling between gene pairs "
                    "(Tullius et al. Mol Cell 2024).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-r", "--gene-reads", type=Path, required=True,
                   action="append",
                   help="rnap_gene_reads.tsv (repeatable per sample)")
    p.add_argument("-g", "--genes", type=Path, required=True,
                   help="gene BED with TSS (same file as rnap_footprint)")
    p.add_argument("-F", "--feature", type=str, default="ppp",
                   choices=["ppp", "pic", "pol3", "shifted_plus1",
                            "accessible"],
                   help="feature whose co-occupancy is tested")
    p.add_argument("-d", "--max-distance", type=int, default=10000,
                   help="maximum TSS distance for gene pairs (bp)")
    p.add_argument("--tads", type=Path, default=None,
                   help="TAD BED for within/across stratification")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--n-bins", type=int, default=8,
                   help="distance bins (equal simultaneous-count rule)")
    p.add_argument("--n-boot", type=int, default=1000,
                   help="bootstrap resamples per bin (paper: 10,000x)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("-f", "--format", action="append", default=None,
                   help="figure format, repeatable (png/pdf/svg/...)")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("RnapCoupling",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for f in list(args.gene_reads) + [args.genes]:
        if not Path(f).exists():
            logger.error(f"input not found: {f}")
            return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
