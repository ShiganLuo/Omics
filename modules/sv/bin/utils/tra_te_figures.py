#!/usr/bin/env python3
"""Figures for tra_te_analysis outputs (stage4, standalone from the 5 TSVs).

tra_te_figures.py --indir OUT --outdir OUT/figs
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import re

plt.rcParams.update({
    'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
    'figure.dpi': 150, 'savefig.bbox': 'tight',
    'axes.spines.top': False, 'axes.spines.right': False,
})
C_YOUTH, C_AGED, C_SHARED = '#4C72B0', '#C44E52', '#55A868'
GRAY = '#999999'


def load(indir):
    d = {}
    d['ev'] = pd.read_csv(os.path.join(indir, 'tra_events_annotated.tsv'), sep='\t')
    d['s1'] = pd.read_csv(os.path.join(indir, 'stage1_enrichment.tsv'),
                          sep='\t', index_col=0, names=['k', 'v'], skiprows=1)
    d['s2'] = pd.read_csv(os.path.join(indir, 'stage2_family_pairs.tsv'), sep='\t')
    d['s3'] = pd.read_csv(os.path.join(indir, 'stage3_homology.tsv'), sep='\t')
    p1g = os.path.join(indir, 'stage1_enrichment_by_group.tsv')
    p2g = os.path.join(indir, 'stage2_family_pairs_by_group.tsv')
    d['s1g'] = pd.read_csv(p1g, sep='\t') if os.path.exists(p1g) else None
    d['s2g'] = pd.read_csv(p2g, sep='\t') if os.path.exists(p2g) else None
    return d


def parse_key(k):
    m = re.findall(r"\('([^']+)', (\d+)\)", str(k))
    return (m[0][0], int(m[0][1])), (m[1][0], int(m[1][1]))


def fig1_enrichment(s1, s1g, outdir, n_ev=None, n_rep=2000, seed=42, dpi=300):
    """TE enrichment by analysis group (control-specific / experiment-specific / shared).

    Panel A: single-breakpoint TE fraction per group vs genome background.
    Panel B: both-breakpoints-in-TE fraction per group vs permutation null.
    """
    bg = float(s1.loc['bg', 'v'])
    perm_single = float(s1.loc['perm_single', 'v'])
    if s1g is None or not len(s1g):
        s1g = pd.DataFrame([{'group': 'all', 'obs_bp1': float(s1.loc['obs_bp1', 'v']),
                             'obs_bp2': float(s1.loc['obs_bp2', 'v']),
                             'obs_both': float(s1.loc['obs_both', 'v']),
                             'perm_both': float(s1.loc['perm_both', 'v']),
                             'n': int(s1.loc['n', 'v']),
                             'k': int(s1.loc['k', 'v']),
                             'p_binom_both': float(s1.loc['p_binom_both', 'v'])}])
    gorder = ['all', 'youth_specific', 'aged_specific', 'shared']
    d = s1g.copy()
    d['group'] = d['group'].astype(str)
    present = [g for g in gorder if g in set(d['group'])]
    extra = [g for g in d['group'] if g not in present]
    d = d.set_index('group').reindex(present + extra).reset_index()
    x = np.arange(len(d))
    glabel = [('pooled' if g == 'all' else g.replace('_', '-')) for g in d['group']]

    fig, axes = plt.subplots(1, 2, figsize=(max(7.2, 2.1 * max(len(d), 3)), 3.2))

    ax = axes[0]
    w = 0.36
    ax.bar(x - w / 2, d['obs_bp1'], w, color=C_YOUTH, label='breakpoint side 1')
    ax.bar(x + w / 2, d['obs_bp2'], w, color=C_AGED, label='breakpoint side 2')
    ax.axhline(bg, color='#777777', ls='--', lw=1,
               label=f'genome TE background ({bg:.2f})')
    ax.axhline(perm_single, color=GRAY, ls=':', lw=1,
               label=f'shuffled position ({perm_single:.2f})')
    for xi, r in zip(x, d.itertuples()):
        ax.text(xi, max(r.obs_bp1, r.obs_bp2) + .015, f'n={int(r.n)}',
                ha='center', fontsize=7.5)
    ax.set_xticks(x, glabel, rotation=18, ha='right')
    ax.set_ylabel('fraction of breakpoints in TE')
    ax.set_title('Single breakpoint in TE (by group)')
    ax.legend(frameon=False, fontsize=6.5, loc='upper center',
              bbox_to_anchor=(0.5, -0.28), ncol=2)
    ax.set_ylim(0, min(1.0, max(float(d[['obs_bp1', 'obs_bp2']].max().max()),
                                bg, perm_single) * 1.28))

    ax = axes[1]
    ax.bar(x - w / 2, d['obs_both'], w, color=C_AGED, label='observed')
    ax.bar(x + w / 2, d['perm_both'], w, color=GRAY, label='shuffled pair null')
    for xi, r in zip(x, d.itertuples()):
        ax.text(xi, max(r.obs_both, r.perm_both) + .01,
                f'{int(r.k)}/{int(r.n)}\np={float(r.p_binom_both):.3g}',
                ha='center', fontsize=7)
    ax.set_xticks(x, glabel, rotation=18, ha='right')
    ax.set_ylabel('fraction with both breakpoints in TE')
    ax.set_title('Both breakpoints in TE (by group)')
    ax.set_ylim(0, min(1.0, float(d[['obs_both', 'perm_both']].max().max()) * 1.42))
    ax.legend(frameon=False, fontsize=7, loc='upper center',
              bbox_to_anchor=(0.5, -0.28), ncol=2)

    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'stage1_enrichment.png'), dpi=dpi)
    plt.close(fig)


def _pair_panel(ax, d, group, title=None):
    d = d[(d['exp_under_shuffle'] >= 1) & (d['obs'] > 0)].sort_values(
        'obs', ascending=False).head(8).copy()
    if not len(d):
        ax.text(0.5, 0.5, 'no pair with exp >= 1', ha='center', va='center',
                transform=ax.transAxes, color=GRAY)
        ax.set_axis_off()
        if title:
            ax.set_title(title, fontsize=9)
        return
    y = np.arange(len(d))[::-1]
    ax.barh(y + .18, d['obs'], height=.34, color=C_YOUTH, label='observed')
    ax.barh(y - .18, d['exp_under_shuffle'], height=.34, color=GRAY,
            label='shuffle expectation')
    ax.set_yticks(y, d['pair'], fontsize=7.5)
    ax.set_ylim(y.min() - .6, y.max() + .6)
    ax.set_xlabel('both-TE events', fontsize=8)
    ax.set_title(title or group, fontsize=9)


def fig2_pairs(s2, s2g, outdir, dpi=300):
    """TE family pairs by group (obs vs shuffle expectation, exp>=1 only)."""
    panels = [('pooled', s2)]
    if s2g is not None and len(s2g):
        for g, gg in s2g.groupby('group', sort=False):
            panels.append((g, gg))
    n = len(panels)
    fig, axes = plt.subplots(1, n, figsize=(max(5.6, 3.4 * n), 3.6),
                             squeeze=False)
    axes = axes[0]
    for ax, (g, d) in zip(axes, panels):
        _pair_panel(ax, d, g, title=('pooled' if g == 'pooled' else g.replace('_', '-')))
    axes[0].legend(frameon=False, fontsize=7, loc='lower right')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'stage2_family_pairs.png'), dpi=dpi)
    plt.close(fig)


def fig3_homology(s3, outdir, dpi=300):
    """Tiers by group + ident vs hsp_len scatter."""
    h = s3.copy()
    h['nahr'] = (h.ident >= 90) & (h.hsp_len >= 100)
    order = ['youth', 'aged', 'shared']
    disp = {'youth': 'youth_specific', 'aged': 'aged_specific', 'shared': 'shared'}
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2),
                             gridspec_kw={'width_ratios': [1, 1.4]})

    ax = axes[0]
    tiers = ['NAHR-grade', '80-90%', 'no HSP']
    cmap = {'youth': C_YOUTH, 'aged': C_AGED, 'shared': C_SHARED}
    bottom = np.zeros(3)
    for g in order:
        vals = np.array([
            ((h.grp == g) & h.nahr).sum(),
            ((h.grp == g) & ~h.nahr & (h.ident >= 80)).sum(),
            ((h.grp == g) & (h.ident == 0)).sum()])
        ax.bar(np.arange(3), vals, bottom=bottom, color=cmap[g], label=disp[g])
        bottom += vals
    for i, t in enumerate(bottom):
        if t:
            ax.text(i, t + .4, int(t), ha='center', fontsize=8)
    ax.set_xticks(np.arange(3), tiers, fontsize=8)
    ax.set_ylim(0, bottom.max() * 1.3)
    ax.set_ylabel('both-TE events')
    ax.set_title('Homology tiers (n=46)\nNAHR-grade: >=90% & >=100bp')
    ax.legend(frameon=False, fontsize=8, loc='upper left',
              bbox_to_anchor=(0.0, 1.0))

    ax = axes[1]
    for g in order:
        sub = h[(h.grp == g) & (h.ident > 0)]
        ax.scatter(sub.ident, sub.hsp_len, s=26, alpha=.85,
                   color=cmap.get(g, GRAY), label=disp[g], edgecolor='white', lw=.4)
    ax.axvline(90, color='k', ls=':', lw=.9)
    ax.axhline(100, color='k', ls=':', lw=.9)
    ax.text(90.3, ax.get_ylim()[1] * .5, 'NAHR\nthreshold', fontsize=7,
            color='k', ha='left')
    ax.set_xlabel('best HSP identity (%)')
    ax.set_ylabel('best HSP length (bp)')
    ax.set_yscale('log')
    ax.set_title('TE-copy homology per event')
    ax.legend(frameon=False, fontsize=8)

    fig.savefig(os.path.join(outdir, 'stage3_homology.png'), dpi=dpi)
    plt.close(fig)


def fig4_panorama(ev, s3, outdir, fai=None, dpi=300):
    """Circos-style panorama with cubic Bezier links (circlize-like).

    Chromosomes sized by real length (from .fai when given), arc length
    proportional to length; links are cubic Bezier curves whose control
    points pull toward the center -- near arcs stay shallow, far arcs
    bend deep, exactly like circos.genomicLink in circlize.
    """
    import matplotlib.path as mpath
    import matplotlib.patches as mpatches

    def lab(c):
        try:
            n = int(c.split('_')[1].split('.')[0][3:])
        except (ValueError, IndexError):
            return c
        if 406 <= n <= 425:
            return f'chr{n - 405}'
        return 'chrX' if n == 426 else 'chrY'

    length = {}
    if fai and os.path.exists(fai):
        for line in open(fai):
            f_ = line.split('\t')
            length[f_[0]] = int(f_[1])
    chrs = sorted(set(ev.chrom1) | set(ev.chrom2),
                  key=lambda c: -sum(ev.chrom1 == c) - sum(ev.chrom2 == c))
    if not length:
        for c in chrs:
            length[c] = (ev[ev.chrom1 == c].pos1.max()
                         if (ev.chrom1 == c).any() else 1) * 1.1
    total = sum(length[c] for c in chrs)
    n_chr = len(chrs)
    cmap = plt.cm.tab20(np.linspace(0, 1, n_chr))

    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot()
    ax.set_aspect('equal')
    ax.axis('off')

    gap = 0.012
    scale = (2 * np.pi - gap * n_chr) / total
    theta_start, edges = 0, {}
    for c in chrs:
        w = length[c] * scale
        edges[c] = (theta_start, theta_start + w)
        theta_start += w + gap

    def to_xy(c, pos, r):
        t = edges[c][0] + (edges[c][1] - edges[c][0]) * pos / length[c]
        return r * np.cos(t), r * np.sin(t)

    R = 1.0
    s3n = s3.copy()
    s3n['key'] = s3n['key'].astype(str)
    ev_key = ev['key'].astype(str)
    for _, r in ev.iterrows():
        t1 = (edges[r.chrom1][0] + (edges[r.chrom1][1] - edges[r.chrom1][0])
              * r.pos1 / length[r.chrom1])
        t2 = (edges[r.chrom2][0] + (edges[r.chrom2][1] - edges[r.chrom2][0])
              * r.pos2 / length[r.chrom2])
        dt = abs((t1 - t2 + np.pi) % (2 * np.pi) - np.pi)
        depth = R * (1 - 0.55 * min(dt / np.pi, 1.0))
        x1, y1 = to_xy(r.chrom1, r.pos1, R)
        x2, y2 = to_xy(r.chrom2, r.pos2, R)
        cm_ = (t1 + t2) / 2 if dt < np.pi else (t1 + t2) / 2 + np.pi
        cx, cy = depth * np.cos(cm_), depth * np.sin(cm_)
        is_nahr = False
        hit = s3n[s3n['key'] == ev_key.loc[r.name] if hasattr(r, 'name')
                  else s3n['key'] == str(r.key)]
        if len(hit):
            row = hit.iloc[0]
            is_nahr = row.ident >= 90 and row.hsp_len >= 100
        if is_nahr:
            col, lw, al, z = '#D62728', 1.4, .95, 3
        else:
            col, lw, al, z = '#7F7F7F', .6, .35, 2
        c1 = (x1 * .55 + cx * .45, y1 * .55 + cy * .45)
        c2 = (x2 * .55 + cx * .45, y2 * .55 + cy * .45)
        path = mpath.Path([(x1, y1), c1, c2, (x2, y2)],
                          [mpath.Path.MOVETO, mpath.Path.CURVE4,
                           mpath.Path.CURVE4, mpath.Path.CURVE4])
        ax.add_patch(mpatches.PathPatch(
            path, fill=False, edgecolor=col, lw=lw, alpha=al, zorder=z))

    lab_angles = np.linspace(0, 2 * np.pi, n_chr, endpoint=False) + np.pi / n_chr
    arc_mid = {c: sum(edges[c]) / 2 for c in chrs}
    order_by_angle = sorted(chrs, key=lambda c: arc_mid[c])
    slot_of = {c: lab_angles[i] for i, c in enumerate(order_by_angle)}

    for i, c in enumerate(chrs):
        t0, t1_ = edges[c]
        tt = np.linspace(t0, t1_, 64)
        ax.fill(R * np.cos(tt), R * np.sin(tt), color=cmap[i], alpha=.4,
                lw=0, zorder=4)
        ax.plot(R * np.cos(tt), R * np.sin(tt), color=cmap[i], lw=2.2,
                alpha=.9, zorder=5, solid_capstyle='butt')
        n_bp = int(((ev.chrom1 == c).sum() + (ev.chrom2 == c).sum()))
        tm = arc_mid[c]
        la = slot_of[c]
        ax.plot([1.02 * np.cos(tm), 1.2 * np.cos(la)],
                [1.02 * np.sin(tm), 1.2 * np.sin(la)],
                color=cmap[i], lw=.7, alpha=.8, zorder=1)
        ang = np.degrees(la)
        rot = ang - 90 if ang <= 180 else ang + 90
        ax.text(1.23 * np.cos(la), 1.23 * np.sin(la),
                f'{lab(c)} ({n_bp})', rotation=rot, rotation_mode='anchor',
                ha='center', va='center', fontsize=8, color=cmap[i])

    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    ax.set_title('TRA panorama: inter-chromosomal events\n'
                 f'(n={len(ev)} links; red = NAHR-grade homology)',
                 fontsize=11, pad=18)
    fig.savefig(os.path.join(outdir, 'tra_panorama.png'), dpi=dpi)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--indir', required=True)
    ap.add_argument('--outdir', default=None)
    ap.add_argument('--fai', default=None,
                    help='reference .fai for real chromosome lengths in fig4')
    ap.add_argument('--dpi', type=int, default=300,
                    help='figure resolution in dots per inch (default: 300)')
    args = ap.parse_args()
    outdir = args.outdir or os.path.join(args.indir, 'figs')
    os.makedirs(outdir, exist_ok=True)

    d = load(args.indir)
    fig1_enrichment(d['s1'], d.get('s1g'), outdir, dpi=args.dpi)
    fig2_pairs(d['s2'], d.get('s2g'), outdir, dpi=args.dpi)
    fig3_homology(d['s3'], outdir, dpi=args.dpi)
    fig4_panorama(d['ev'], d['s3'], outdir, fai=args.fai, dpi=args.dpi)
    print('[done] figures in', outdir)


if __name__ == '__main__':
    main()
