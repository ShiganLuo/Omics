#!/usr/bin/env python3
"""TE-class-stratified confound check for tra_bp_motif enrichment signals.

The matched background controls GC and TE membership but NOT TE family: 25% of
breakpoint windows sit in ERV/LTR (MacERV) vs 12% of matched background, so a
motif could in principle be enriched only because it is part of the MacERV LTR
consensus. This script repeats the key enrichment tests INSIDE TE-class strata
(LTR / LINE / SINE / nonTE) using the delivered per-window table; a signal that
survives within strata is not a TE-family-composition artifact.

Input: windows_all.tsv (written by tra_bp_motif.py: per-window features,
te_cls column, TF_* hit columns, label column).

Usage:
  python verify_te_strata.py --indir OUT
"""
import argparse
import os

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

STRUCT = [('g4', 'G4 (G-rich)'), ('g4c', 'G4 (C-rich)'),
          ('l1en_strict', 'L1 EN core'), ('zdna', 'Z-DNA'),
          ('ir_hits', 'inverted repeat'), ('telo_any', 'telomere repeat')]


def hit_rate(sub, key):
    return (sub[key].astype(float) > 0).mean()


def fisher_2x2(a_sub, b_sub, key):
    a = int((a_sub[key].astype(float) > 0).sum())
    b = int((b_sub[key].astype(float) > 0).sum())
    table = [[a, len(a_sub) - a], [b, len(b_sub) - b]]
    orr, p = fisher_exact(table, alternative='two-sided')
    return a, b, orr, p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-i', '--indir', required=True,
                    help='tra_bp_motif output dir (windows_all.tsv)')
    ap.add_argument('-o', '--outdir', default='',
                    help='output TSV dir (default <indir>)')
    args = ap.parse_args()
    outdir = args.outdir or args.indir

    try:
        df = pd.read_csv(os.path.join(args.indir, 'windows_all.tsv'), sep='\t')
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()
    if len(df) == 0:
        pd.DataFrame(columns=['subset', 'motif', 'hits_bp', 'n_bp', 'rate_bp',
                              'hits_bg', 'n_bg', 'rate_bg', 'or_bp_vs_bg',
                              'p']).to_csv(
            os.path.join(outdir, 'verify_te_strata.tsv'), sep='\t',
            index=False)
        print('[empty] no windows; placeholder verify_te_strata.tsv written')
        return
    tf_cols = [c for c in df.columns if c.startswith('TF_')]
    motifs = STRUCT + [(c, c) for c in tf_cols]

    rows = []
    subsets = [('ALL', df),
               ('LTR', df[df.te_cls == 'LTR']),
               ('LINE', df[df.te_cls == 'LINE']),
               ('SINE', df[df.te_cls == 'SINE']),
               ('nonTE', df[df.te_cls == 'nonTE'])]
    for subset_name, sub in subsets:
        bp = sub[sub.label == 'breakpoint']
        bg = sub[sub.label == 'bg_matched']
        if len(bp) < 5 or len(bg) < 5:
            continue
        for key, disp in motifs:
            a, b, orr, p = fisher_2x2(bp, bg, key)
            rows.append(dict(subset=subset_name, motif=disp,
                             hits_bp=a, n_bp=len(bp), rate_bp=hit_rate(bp, key),
                             hits_bg=b, n_bg=len(bg), rate_bg=hit_rate(bg, key),
                             or_bp_vs_bg=orr, p=p))
        rows.append(dict(subset=subset_name, motif='cpg_oe (mean, MW-U)',
                         hits_bp='', n_bp=len(bp), rate_bp=bp.cpg_oe.mean(),
                         hits_bg='', n_bg=len(bg), rate_bg=bg.cpg_oe.mean(),
                         or_bp_vs_bg='',
                         p=mannwhitneyu(bp.cpg_oe.dropna(),
                                        bg.cpg_oe.dropna()).pvalue))

    out = pd.DataFrame(rows)
    if len(out) == 0:
        out = pd.DataFrame(columns=['subset', 'motif', 'hits_bp', 'n_bp',
                                    'rate_bp', 'hits_bg', 'n_bg', 'rate_bg',
                                    'or_bp_vs_bg', 'p'])
    path = os.path.join(outdir, 'verify_te_strata.tsv')
    out.to_csv(path, sep='\t', index=False)
    print(out.to_string(index=False))
    print(f'\n[done] {path}')


if __name__ == '__main__':
    main()
