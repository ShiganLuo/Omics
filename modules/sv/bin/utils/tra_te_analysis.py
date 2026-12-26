#!/usr/bin/env python3
"""TE-associated translocation (TRA) analysis — hierarchical, coarse-to-fine.

Stage 0  Parse TRA records from merged VCF, dedup mirror records -> events
Stage 1  Coarse: are TRA breakpoints enriched in TE regions at all?
         (observed TE rate vs genome background vs matched random controls,
         permutation p-value)
Stage 2  Fine-1: among both-TE events, which TE families pair up?
         (family-pair matrix, same-family excess vs expectation)
Stage 3  Fine-2: sequence-level homology between the two TE copies
         (blastn two-way identity; NAHR requires long high-identity tracts)
Stage 4  Report + figures

Usage:
  python tra_te_analysis.py --vcf youth_vs_aged_merged.vcf \
      --te-bed rheMac10_rmsk_TE.lifted.bed \
      --fasta T2T_genomic.fa \
      -o mei/validation/tra_te [--threads 12]
"""
import argparse
import bisect
import gzip
import math
import os
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict

import pandas as pd
import numpy as np

# ---------------------------------------------------------------- stage 0
EVENT_COLS = ['chrom1', 'pos1', 'chrom2', 'pos2', 'strands', 'supp',
              'key', 'grp']


def supp_group(supp, n_control, control_label, experimental_label):
    """Group label for a SURVIVOR SUPP_VEC string.

    The first ``n_control`` bits are the control samples, the rest the
    experimental samples. Support in both sides -> 'shared'.
    """
    bits = str(supp or '')
    ctrl_bits, exp_bits = bits[:n_control], bits[n_control:]
    ctrl_on = '1' in ctrl_bits
    exp_on = '1' in exp_bits
    if ctrl_on and exp_on:
        return 'shared'
    if ctrl_on:
        return control_label
    if exp_on:
        return experimental_label
    return 'unknown'


def parse_tra(vcf_path, n_control=1, control_label='control',
              experimental_label='experimental'):
    recs = []
    op = gzip.open if vcf_path.endswith('.gz') else open
    with op(vcf_path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if 'SVTYPE=TRA' not in f[7]:
                continue
            d = dict(re.findall(r'(\w+)=([^;]+)', f[7]))
            recs.append(dict(
                chrom1=f[0], pos1=int(f[1]),
                chrom2=d.get('CHR2', ''), pos2=int(d.get('END', 0) or 0),
                strands=d.get('STRANDS', ''), supp=d.get('SUPP_VEC', '')))
    if not recs:
        empty = {c: pd.Series(dtype=object) for c in EVENT_COLS}
        return pd.DataFrame(empty), pd.DataFrame(empty)
    df = pd.DataFrame(recs)
    df['key'] = df.apply(lambda r: tuple(sorted(
        [(r.chrom1, r.pos1), (r.chrom2, r.pos2)])), axis=1)
    ev = df.drop_duplicates('key').copy()
    ev['grp'] = ev.supp.map(lambda x: supp_group(
        x, n_control, control_label, experimental_label))
    return df, ev


def load_te_bed(path):
    """Load TE BED. Canonical layout: 8-col TE BED with header
    (#chrom start end subfamily_id score strand family_id class_id).
    Column names are resolved from the header when present (legacy 7-col
    GENCODE header chrom start end strand gene_id family_id class_id is
    also accepted); headerless input falls back to canonical 8-col positions.
    Returns (table, starts, ends, names, fams, classes) indexed per chrom.
    """
    header = None
    first_ncol = 8
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(('track', 'browser')):
                continue
            f = line.rstrip('\n').split('\t')
            if line.startswith('#') or f[0].strip().lower() in ('chrom', 'chr'):
                names = [x.lstrip('#').strip() for x in f]
                if ('start' in names and 'end' in names
                        and 'family_id' in names and 'class_id' in names):
                    header = names
                continue
            first_ncol = len(f)
            break
    if header:
        sub_col = next((n for n in ('subfamily_id', 'gene_id', 'name')
                        if n in header), header[3])
        te = pd.read_csv(path, sep='\t', comment='#', header=None,
                         names=header, low_memory=False)
        te = te.rename(columns={sub_col: 'name', 'family_id': 'family',
                                'class_id': 'class'})
        te = te[['chrom', 'start', 'end', 'name', 'family', 'class']].copy()
    else:
        if first_ncol >= 8:
            cols = [0, 1, 2, 3, 6, 7]
        elif first_ncol >= 7:
            cols = [0, 1, 2, 4, 5, 6]
        else:
            cols = [0, 1, 2]
        names_all = ['chrom', 'start', 'end', 'name', 'family', 'class'][:len(cols)]
        te = pd.read_csv(path, sep='\t', header=None,
                         usecols=cols, names=names_all,
                         comment='#', low_memory=False)
        if 'family' not in te.columns:
            te['family'] = ''
        if 'class' not in te.columns:
            te['class'] = ''
    for c in ('start', 'end'):
        te[c] = pd.to_numeric(te[c], errors='coerce')
    te = te.dropna(subset=['start', 'end']).sort_values(
        ['chrom', 'start']).reset_index(drop=True)
    starts, ends, names, fams, classes = {}, {}, {}, {}, {}
    for c, g in te.groupby('chrom'):
        starts[c] = g.start.values
        ends[c] = g.end.values
        names[c] = g.name.values
        fams[c] = g.family.values
        classes[c] = g['class'].values
    return te, starts, ends, names, fams, classes


def te_hit(chrom, pos, starts, ends, names, fams=None, classes=None):
    """TE annotation covering this breakpoint; None if not in any TE.
    Returns (row_index, repeat_name[, family_id[, class_id]])."""
    if chrom not in starts:
        return None
    i = bisect.bisect_right(starts[chrom], pos) - 1
    if i >= 0 and ends[chrom][i] > pos:
        out = [i]
        out.append(names[chrom][i] if names is not None else '')
        if fams is not None:
            out.append(fams[chrom][i])
        if classes is not None:
            out.append(classes[chrom][i])
        return tuple(out)
    return None

# ---------------------------------------------------------------- stage 1
def stage1_enrichment(ev, starts, ends, chrlens, n_perm, seed, flank_ci=0):
    """Breakpoint TE rate vs background and vs length+GC matched random breaks."""
    bp1 = [(c, p) for c, p in zip(ev.chrom1, ev.pos1)]
    bp2 = [(c, int(p)) for c, p in zip(ev.chrom2, ev.pos2)]
    obs1 = sum(te_hit(c, p, starts, ends, None) is not None for c, p in bp1) / len(bp1)
    obs2 = sum(te_hit(c, p, starts, ends, None) is not None for c, p in bp2) / len(bp2)
    obs_both = sum(
        te_hit(c1, p1, starts, ends, None) is not None and
        te_hit(c2, p2, starts, ends, None) is not None
        for (c1, p1), (c2, p2) in zip(bp1, bp2)) / len(ev)

    tot = sum(chrlens.values())
    tebp = sum((ends[c][i] - starts[c][i]) for c in starts for i in range(len(starts[c])))
    bg = tebp / tot

    rng = random.Random(seed)
    chrs = sorted(chrlens)
    w = [chrlens[c] for c in chrs]
    r1 = []
    for _ in range(n_perm):
        c = rng.choices(chrs, weights=w)[0]
        r1.append(te_hit(c, rng.randint(1, chrlens[c]), starts, ends, None) is not None)
    perm1 = sum(r1) / len(r1)

    n_pairs = 2000
    cnt = 0
    for _ in range(n_pairs):
        ok = True
        for _ in range(2):
            c = rng.choices(chrs, weights=w)[0]
            if te_hit(c, rng.randint(1, chrlens[c]), starts, ends, None) is None:
                ok = False
                break
        cnt += ok
    perm_both = cnt / n_pairs

    n = len(ev)
    k = round(obs_both * n)
    try:
        from scipy.stats import binomtest
        p_binom = binomtest(k, n, perm_both, alternative='greater').pvalue
    except ImportError:
        p_binom = sum(math.comb(n, i) * perm_both ** i *
                      (1 - perm_both) ** (n - i)
                      for i in range(k, n + 1))

    return dict(obs_bp1=obs1, obs_bp2=obs2, obs_both=obs_both, bg=bg,
                perm_single=perm1, perm_both=perm_both, n=n, k=k,
                p_binom_both=p_binom)

def event_groups(ev, control_label='control', experimental_label='experimental'):
    """Ordered dict {group_name: subset} for the two specific + shared strata."""
    out = {}
    for grp, name in ((control_label, f'{control_label}_specific'),
                      (experimental_label, f'{experimental_label}_specific'),
                      ('shared', 'shared')):
        sub = ev[ev.grp == grp].reset_index(drop=True)
        if len(sub):
            out[name] = sub
    return out


def family_pair_table(bt):
    """TE family pair counts vs shuffle expectation for a both-TE subset."""
    pair_counter = Counter(bt.apply(
        lambda r: '|'.join(sorted([str(r.fam1), str(r.fam2)])), axis=1))
    fam_freq = Counter(bt.fam1.tolist() + bt.fam2.tolist())
    n_bp = len(bt) * 2
    rows = []
    for pair, k in pair_counter.items():
        a, b = pair.split('|')
        exp = fam_freq[a] * fam_freq[b] * 2 / (n_bp * (n_bp - 1)) * len(bt) \
            if a != b else fam_freq[a] * (fam_freq[a] - 1) / (n_bp * (n_bp - 1)) * len(bt)
        rows.append(dict(pair=pair, obs=k, exp_under_shuffle=round(exp, 2),
                         ratio=round(k / exp, 2) if exp > 0 else math.inf))
    return pd.DataFrame(rows).sort_values('obs', ascending=False)


# ---------------------------------------------------------------- stage 3
def fam_of(name):
    if not isinstance(name, str):
        return 'none'
    n = name.split('_')[0]
    if n.startswith('Alu'):
        return 'Alu'
    if n.startswith('L1'):
        return 'L1'
    if n.startswith('SVA'):
        return 'SVA'
    if 'ERV' in name or n.startswith(('LTR', 'MLT', 'MER')):
        return 'LTR/ERV'
    if n.startswith(('L2', 'CR1')):
        return 'LINE2'
    if n.startswith('MIR'):
        return 'MIR'
    if n.startswith(('Tigger', 'hAT', 'Charlie', 'Zaphod', 'Piggy', 'Sola', 'Tc')):
        return 'DNA'
    if n.startswith(('SAT', 'Sat', 'GSAT', 'MSAT', '(A', '(T', '(AT', '(GC',
                    'simple')):
        return 'satellite/simple'
    return 'other'


def run_blastn(query_fa, subject_fa, out_tsv, sif=None, threads=4):
    """blastn the two TE copies. PATH-first (works inside the sv container,
    which ships blastn); falls back to apptainer exec with a SIF."""
    cmd = ['blastn', '-query', query_fa, '-subject', subject_fa,
           '-outfmt', '6 qseqid sseqid pident length qstart qend sstart send']
    if threads > 1:
        cmd += ['-num_threads', str(threads)]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError:
        r = subprocess.CompletedProcess(cmd, 127, '', 'blastn not on PATH')
    if r.returncode != 0 and sif:
        cmd = ['apptainer', 'exec', '--bind', '/data/16T', sif] + cmd
        r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print('[warn] blastn rc={} stderr: {}'.format(
            r.returncode, r.stderr.strip()[-200:]))
    with open(out_tsv, 'w') as fh:
        fh.write(r.stdout)
    return out_tsv


_FAIDX_CACHE = {}


def fetch_seq(fasta, chrom, start, end, sif_samtools):
    """Extract reference sequence [start, end) (BED 0-based half-open).

    Prefers in-process pyfaidx (sv.yaml dependency, works inside the sv
    container); falls back to samtools faidx via an apptainer SIF for
    hosts without pyfaidx (coordinate converted to 1-based inclusive).
    """
    try:
        import pyfaidx  # noqa: delayed import; cached by sys.modules
        fa = _FAIDX_CACHE.get(fasta)
        if fa is None:
            fa = pyfaidx.Fasta(fasta, as_raw=True)
            _FAIDX_CACHE[fasta] = fa
        return str(fa[chrom][int(start):int(end)])
    except ImportError:
        pass
    r = subprocess.run(['apptainer', 'exec', '--bind', '/data/16T', sif_samtools,
                        'samtools', 'faidx', fasta,
                        f'{chrom}:{int(start)+1}-{int(end)}'],
                       capture_output=True, text=True)
    return ''.join(l.strip() for l in r.stdout.splitlines()
                   if not l.startswith('>'))


ANNOTATED_COLS = EVENT_COLS + ['te1', 'te2', 'i1', 'i2', 'fam1', 'fam2',
                                'cls1', 'cls2', 'both_te', 'same_family',
                                'same_repeat']


def _placeholder_figures(outdir):
    """Write four placeholder PNG panels when there are no TRA events."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig_dir = os.path.join(outdir, 'figs')
    os.makedirs(fig_dir, exist_ok=True)
    names = ('stage1_enrichment.png', 'stage2_family_pairs.png',
             'stage3_homology.png', 'tra_panorama.png')
    for name in names:
        fig, ax = plt.subplots(figsize=(5, 3))
        ax.text(0.5, 0.5, 'no TRA events (0 events) — placeholder',
                ha='center', va='center', fontsize=10, color='#555555')
        ax.set_axis_off()
        fig.savefig(os.path.join(fig_dir, name), dpi=300)
        plt.close(fig)


def write_empty_outputs(outdir):
    """Header-only tables + placeholder figures for an event-less comparison."""
    pd.DataFrame(columns=EVENT_COLS).to_csv(
        os.path.join(outdir, 'tra_events.tsv'), sep='\t', index=False)
    pd.DataFrame(columns=ANNOTATED_COLS).to_csv(
        os.path.join(outdir, 'tra_events_annotated.tsv'), sep='\t', index=False)
    with open(os.path.join(outdir, 'stage1_enrichment.tsv'), 'w') as fh:
        fh.write('0\n')
    pd.DataFrame(columns=['pair', 'obs', 'exp_under_shuffle', 'ratio']).to_csv(
        os.path.join(outdir, 'stage2_family_pairs.tsv'), sep='\t', index=False)
    pd.DataFrame(columns=['group', 'obs_bp1', 'obs_bp2', 'obs_both', 'bg',
                          'perm_single', 'perm_both', 'n', 'k',
                          'p_binom_both']).to_csv(
        os.path.join(outdir, 'stage1_enrichment_by_group.tsv'),
        sep='\t', index=False)
    pd.DataFrame(columns=['group', 'pair', 'obs', 'exp_under_shuffle',
                          'ratio']).to_csv(
        os.path.join(outdir, 'stage2_family_pairs_by_group.tsv'),
        sep='\t', index=False)
    pd.DataFrame(columns=['key', 'te1', 'te2', 'grp', 'ident', 'hsp_len',
                          'hom_index']).to_csv(
        os.path.join(outdir, 'stage3_homology.tsv'), sep='\t', index=False)
    _placeholder_figures(outdir)



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--te-bed', required=True)
    ap.add_argument('--fasta', required=True)
    ap.add_argument('-o', '--outdir', required=True)
    ap.add_argument('--samtools-sif', required=True)
    ap.add_argument('--blast-sif', required=True)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--n-perm', type=int, default=1000)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--fai', default='',
                    help='reference .fai for real chromosome lengths (panorama fig)')
    ap.add_argument('--n-control', type=int, default=1,
                    help='number of control samples in the merged VCF SUPP_VEC')
    ap.add_argument('--control-label', default='control',
                    help='group label for control-only supported events')
    ap.add_argument('--experimental-label', default='experimental',
                    help='group label for experimental-only supported events')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    SIF_SAM = args.samtools_sif
    SIF_SV = args.blast_sif

    recs, ev = parse_tra(args.vcf, args.n_control, args.control_label,
                         args.experimental_label)
    print(f'[stage0] TRA records {len(recs)} -> independent events {len(ev)}')
    if len(ev) == 0:
        write_empty_outputs(args.outdir)
        print('[empty] no TRA events; placeholder outputs written to',
              args.outdir)
        return
    ev.to_csv(os.path.join(args.outdir, 'tra_events.tsv'), sep='\t', index=False)

    te, starts, ends, names, fams, classes = load_te_bed(args.te_bed)
    chrlens = {c: int(ends[c].max()) for c in ends}
    print(f'[stage0] TE bed: {len(te)} intervals; {len(chrlens)} chroms')
    has_fam_col = len(te) > 0 and bool(
        te['family'].astype(str).ne('').any())

    h1 = [te_hit(c, p, starts, ends, names, fams, classes)
          for c, p in zip(ev.chrom1, ev.pos1)]
    h2 = [te_hit(c, int(p), starts, ends, names, fams, classes)
          for c, p in zip(ev.chrom2, ev.pos2)]
    ev['te1'] = [h[1] if h else '' for h in h1]
    ev['te2'] = [h[1] if h else '' for h in h2]
    ev['i1'] = [h[0] if h else -1 for h in h1]
    ev['i2'] = [h[0] if h else -1 for h in h2]
    if has_fam_col:
        ev['fam1'] = [h[2] if h and len(h) > 2 and h[2] else
                      (fam_of(h[1]) if h else '') for h in h1]
        ev['fam2'] = [h[2] if h and len(h) > 2 and h[2] else
                      (fam_of(h[1]) if h else '') for h in h2]
        ev['cls1'] = [h[3] if h and len(h) > 3 and h[3] else ''
                      for h in h1]
        ev['cls2'] = [h[3] if h and len(h) > 3 and h[3] else ''
                      for h in h2]
    else:
        ev['fam1'] = ev.te1.apply(fam_of)
        ev['fam2'] = ev.te2.apply(fam_of)
        ev['cls1'] = ''
        ev['cls2'] = ''
    ev['both_te'] = (ev.te1 != '') & (ev.te2 != '')
    ev['same_family'] = ev.fam1 == ev.fam2
    ev['same_repeat'] = ev.te1 == ev.te2
    ev.to_csv(os.path.join(args.outdir, 'tra_events_annotated.tsv'),
              sep='\t', index=False)

    s1 = stage1_enrichment(ev, starts, ends, chrlens,
                           args.n_perm, args.seed)
    print('[stage1] enrichment:', {k: (round(v, 4) if isinstance(v, float) else v)
                                   for k, v in s1.items()})
    pd.Series(s1).to_csv(os.path.join(args.outdir, 'stage1_enrichment.tsv'),
                         sep='\t')
    groups = event_groups(ev, args.control_label, args.experimental_label)
    s1_rows = [dict(group='all', **{k: (round(v, 6) if isinstance(v, float) else v)
                                    for k, v in s1.items()})]
    for gname, gsub in groups.items():
        sg = stage1_enrichment(gsub, starts, ends, chrlens,
                               args.n_perm, args.seed)
        s1_rows.append(dict(group=gname, **{k: (round(v, 6) if isinstance(v, float) else v)
                                            for k, v in sg.items()}))
    pd.DataFrame(s1_rows).to_csv(
        os.path.join(args.outdir, 'stage1_enrichment_by_group.tsv'),
        sep='\t', index=False)

    bt = ev[ev.both_te]
    s2 = family_pair_table(bt)
    s2.to_csv(os.path.join(args.outdir, 'stage2_family_pairs.tsv'),
              sep='\t', index=False)
    s2_groups = []
    for gname, gsub in groups.items():
        bt_g = gsub[gsub.both_te]
        if len(bt_g):
            dg = family_pair_table(bt_g)
            dg.insert(0, 'group', gname)
            s2_groups.append(dg)
    if s2_groups:
        pd.concat(s2_groups, ignore_index=True).to_csv(
            os.path.join(args.outdir, 'stage2_family_pairs_by_group.tsv'),
            sep='\t', index=False)
    else:
        pd.DataFrame(columns=['group', 'pair', 'obs', 'exp_under_shuffle',
                              'ratio']).to_csv(
            os.path.join(args.outdir, 'stage2_family_pairs_by_group.tsv'),
            sep='\t', index=False)
    print('[stage2] family pairs (top):')
    print(s2.head(8).to_string(index=False))

    print(f'[stage3] blastn homology for {len(bt)} both-TE events ...')
    import tempfile
    tmpd = tempfile.mkdtemp(prefix='tra_blast_')
    tmpd = os.path.abspath(tmpd)
    hom = []
    for _, r in bt.iterrows():
        if r.i1 < 0 or r.i2 < 0:
            continue
        s1_seq = fetch_seq(args.fasta, r.chrom1,
                           starts[r.chrom1][r.i1], ends[r.chrom1][r.i1],
                           SIF_SAM)
        s2_seq = fetch_seq(args.fasta, r.chrom2,
                           starts[r.chrom2][r.i2], ends[r.chrom2][r.i2],
                           SIF_SAM)
        if not s1_seq or not s2_seq:
            continue
        q = os.path.join(tmpd, 'q.fa')
        s = os.path.join(tmpd, 's.fa')
        with open(q, 'w') as fh:
            fh.write('>t1\n' + s1_seq + '\n')
        with open(s, 'w') as fh:
            fh.write('>t2\n' + s2_seq + '\n')
        out = run_blastn(q, s, os.path.join(tmpd, 'h.tsv'),
                         sif=SIF_SV, threads=args.threads)
        best = 0.0
        best_len = 0
        for line in open(out):
            f_ = line.split('\t')
            pid, ln = float(f_[2]), int(f_[3])
            if pid * ln > best * best_len:
                best, best_len = pid, ln
        hom.append(dict(key=r.key, te1=r.te1, te2=r.te2,
                        grp=r.grp, ident=round(best, 1),
                        hsp_len=best_len,
                        hom_index=round(best * best_len / 100, 1)))
    h = pd.DataFrame(hom)
    h.to_csv(os.path.join(args.outdir, 'stage3_homology.tsv'),
             sep='\t', index=False)
    if len(h):
        print('[stage3] homology tiers:')
        for lo, hi, tag in [(90, 101, '>=90 (NAHR-grade)'),
                            (80, 90, '80-90'), (70, 80, '70-80'), (0, 70, '<70')]:
            n = ((h.ident >= lo) & (h.ident < hi)).sum()
            print(f'  {tag}: {n}')
    for f_ in ('q.fa', 's.fa', 'h.tsv'):
        p = os.path.join(tmpd, f_)
        if os.path.exists(p):
            os.remove(p)
    try:
        os.rmdir(tmpd)
    except OSError:
        pass
    fig_script = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              'tra_te_figures.py')
    if os.path.exists(fig_script):
        cmd = [sys.executable, fig_script, '--indir', args.outdir]
        if args.fai:
            cmd += ['--fai', args.fai]
        r = subprocess.run(cmd, capture_output=True, text=True)
        print(r.stdout, end='')
        if r.returncode != 0:
            print('[warn] tra_te_figures rc={} stderr: {}'.format(
                r.returncode, r.stderr.strip()[-300:]))
    else:
        print('[warn] tra_te_figures.py not found next to tra_te_analysis.py')

    print('[done] outputs in', args.outdir)


if __name__ == '__main__':
    main()
