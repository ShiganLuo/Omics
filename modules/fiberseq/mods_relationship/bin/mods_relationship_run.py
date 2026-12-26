#!/usr/bin/env python
"""Extract per-CpG-dyad 5mC/5hmC calls from Fiber-seq aligned BAMs and
aggregate them into relationship summary tables.

Stage 1 (extract): parse MM/ML base-modification calls (jasmine: C+m=5mC,
C+h=5hmC own-strand, G-h=5hmC partner-strand) per chromosome, assign every
call to its reference CpG dyad (position p = C of the CG dinucleotide;
plus-strand C at p, minus-strand C at p+1) and aggregate per-dyad counters
plus per-window (--win, default 10 kb) single-molecule tallies into
``<out>/data/<sample>/<sample>.<chrom>.{dyad,window}.npz``.

Stage 2 (aggregate): join the per-chromosome tables across samples and write
``<out>/summary/global_stats.tsv``, ``<out>/summary/window_rates.tsv`` and
``<out>/summary/context_stats_long.tsv`` (context = promoter / gene_body /
intergenic and TE class, skipped to header-only rows when the optional
annotation BEDs are not configured).

Parameters
----------
groups : dict
    Two-group design ``{label: [sample, ...]}``, control group FIRST
    (defines the comparison direction reported downstream as
    group2 - group1). Sample names only.
bams : dict
    ``{sample: aligned_sorted_bam}``; the BAM must carry jasmine MM/ML
    calls. Reads with MAPQ < min-mapq and secondary alignments are skipped.

Usage:
  python mods_relationship_run.py \
      -g '{"youth":["s2"],"aged":["s1"]}' \
      -b '{"s1":"/data/.../s1.fiberseq.fire.sorted.bam","s2":"..."}' \
      -f /data/.../genome.fa -o /data/.../fiberseq_analysis/mods_relationship \
      -t /data/.../genes_tss.bed -e /data/.../rmsk_TE.lifted.bed -j 8 -l run.log
"""
import argparse
import collections
import concurrent.futures
import json
import os
import sys
import time

import numpy as np
import pysam

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
from _modrel_util import setup_logger

WIN_COLS = ["n_obs", "n_m", "n_h", "sum_pm", "sum_ph",
            "n_fibers", "n_mfib", "n_hfib", "n_bothfib", "sum_m", "sum_h"]
TE_CLASSES = ["SINE", "LINE", "LTR", "DNA", "Satellite", "RC", "otherTE"]


# ---------------- extraction ----------------
def cigar_q2r_blocks(cigartuples):
    """Return (q_starts, r_starts, lens) arrays for M/=/X blocks.

    Parameters
    ----------
    cigartuples : list
        pysam cigartuples of one alignment.

    Returns
    -------
    tuple of np.ndarray
        Query start, reference start and length of every M/=/X block;
        query->reference mapping is r_start + (q - q_start) inside a block.
    """
    qs, rs, lens = [], [], []
    q = r = 0
    for op, ln in cigartuples:
        if op in (0, 7, 8):
            qs.append(q); rs.append(r); lens.append(ln)
            q += ln; r += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            r += ln
        elif op == 5:
            pass
        else:
            raise ValueError(f"unexpected cigar op {op}")
    return (np.array(qs, dtype=np.int64), np.array(rs, dtype=np.int64),
            np.array(lens, dtype=np.int64))


def extract_chrom(task):
    """Run the dyad/window extraction for one (sample, chrom) pair.

    Parameters
    ----------
    task : tuple
        (sample, chrom, bam, fasta, out_prefix, tau, min_mapq, win_bp, force).

    Returns
    -------
    dict
        Per-chromosome counters for logging (reads, calls, skips).
    """
    sample, chrom, bam, fasta, out_prefix, tau, min_mapq, win_bp, force = task
    dyad_path = f"{out_prefix}.{chrom}.dyad.npz"
    win_path = f"{out_prefix}.{chrom}.window.npz"
    if not force and os.path.exists(dyad_path):
        return {"sample": sample, "chrom": chrom, "reads": 0, "skipped_existing": True}
    t0 = time.time()
    fa = pysam.FastaFile(fasta)
    ref = np.frombuffer(fa.fetch(chrom).upper().encode(), dtype=np.uint8)
    L = len(ref)
    is_c = ref == ord("C")
    is_g = ref == ord("G")
    dyad_plus = np.flatnonzero(is_c[:-1] & is_g[1:])
    n_dyad = len(dyad_plus)
    cnt = np.zeros((7, 2, n_dyad), dtype=np.int64)
    fcnt = np.zeros((7, 2, n_dyad), dtype=np.float64)
    win = {}
    stats = collections.Counter()
    bam_fh = pysam.AlignmentFile(bam, "rb")
    for r in bam_fh.fetch(chrom):
        stats["reads"] += 1
        if r.is_unmapped or r.is_secondary:
            continue
        if r.mapping_quality < min_mapq:
            stats["skip_low_mapq"] += 1
            continue
        mb = r.modified_bases
        if not mb or r.cigartuples is None:
            continue
        qs, rs, lens = cigar_q2r_blocks(r.cigartuples)
        if len(qs) == 0:
            continue
        call_q, letter, mod, prob = [], [], [], []
        for key, lst in mb.items():
            base, _strand, m = key
            if m not in ("m", "h"):
                continue
            for q, qual in lst:
                call_q.append(q)
                letter.append(base)
                mod.append(m)
                prob.append(qual / 255.0)
        if not call_q:
            continue
        call_q_arr = np.array(call_q, dtype=np.int64)
        prob_arr = np.array(prob, dtype=np.float64)
        letter_arr = np.array([0 if x == "C" else 1 for x in letter], dtype=np.int8)
        mod_arr = np.array([0 if x == "m" else 1 for x in mod], dtype=np.int8)
        idx = np.searchsorted(qs, call_q_arr, side="right") - 1
        valid = (idx >= 0) & (call_q_arr < qs[np.clip(idx, 0, len(qs) - 1)]
                             + lens[np.clip(idx, 0, len(qs) - 1)])
        call_q_arr = call_q_arr[valid]; prob_arr = prob_arr[valid]
        letter_arr = letter_arr[valid]; mod_arr = mod_arr[valid]
        idx = idx[valid]
        rpos = rs[idx] + (call_q_arr - qs[idx]) + r.reference_start
        inb = (rpos >= 1) & (rpos < L)
        plus_hit = np.zeros(len(rpos), dtype=bool)
        minus_hit = np.zeros(len(rpos), dtype=bool)
        rp_in = rpos[inb]
        plus_hit[inb] = is_c[rp_in] & is_g[np.minimum(rp_in + 1, L - 1)]
        minus_hit[inb] = is_g[rp_in] & is_c[np.maximum(rp_in - 1, 0)]
        ok = plus_hit | minus_hit
        stats["calls_cpg"] += int(ok.sum())
        stats["calls_non_cpg"] += int((~ok).sum())
        if not ok.any():
            continue
        dyad = np.where(plus_hit, rpos, rpos - 1)[ok]
        strand = np.where(plus_hit, 0, 1)[ok]
        letter_arr = letter_arr[ok]; mod_arr = mod_arr[ok]; prob_arr = prob_arr[ok]
        own = letter_arr == 0
        hm = mod_arr == 1
        obs_key = dyad * 2 + strand
        if own.any():
            uq, inv = np.unique(obs_key[own], return_inverse=True)
            cnt_i = np.bincount(inv, minlength=len(uq))
            du, su = uq // 2, uq % 2
            di = np.searchsorted(dyad_plus, du)
            np.add.at(cnt[0], (su, di), cnt_i)
            du_all = dyad[own]; su_all = strand[own]
            di_all = np.searchsorted(dyad_plus, du_all)
            m_pass = (~hm[own]) & (prob_arr[own] >= tau)
            h_pass = (hm[own]) & (prob_arr[own] >= tau)
            np.add.at(cnt[1], (su_all[m_pass], di_all[m_pass]), 1)
            np.add.at(cnt[2], (su_all[h_pass], di_all[h_pass]), 1)
            m_ent = own & (~hm); h_ent = own & hm
            np.add.at(fcnt[3], (strand[m_ent], np.searchsorted(dyad_plus, dyad[m_ent])), prob_arr[m_ent])
            np.add.at(fcnt[4], (strand[h_ent], np.searchsorted(dyad_plus, dyad[h_ent])), prob_arr[h_ent])
        part_h = (~own) & hm
        if part_h.any():
            uq, inv = np.unique(obs_key[part_h], return_inverse=True)
            du, su = uq // 2, uq % 2
            di = np.searchsorted(dyad_plus, du)
            pq = prob_arr[part_h]
            thr = (pq >= tau).astype(np.int64)
            np.add.at(cnt[5], (su, di), np.bincount(inv, weights=thr, minlength=len(uq)).astype(np.int64))
            np.add.at(fcnt[6], (su, di), np.bincount(inv, weights=pq, minlength=len(uq)))
        widx = dyad // win_bp
        uq_w, inv_w = np.unique(widx, return_inverse=True)
        m_mask = (letter_arr == 0) & (mod_arr == 0)
        h_mask = (letter_arr == 0) & (mod_arr == 1)
        n_m = np.bincount(inv_w[m_mask], minlength=len(uq_w))
        n_h = np.bincount(inv_w[h_mask], minlength=len(uq_w))
        for i, w in enumerate(uq_w):
            rec = win.get(int(w))
            if rec is None:
                rec = np.zeros(8, dtype=np.float64)
                win[int(w)] = rec
            rec[0] += 1
            rec[1] += (n_m[i] > 0)
            rec[2] += (n_h[i] > 0)
            rec[3] += (n_m[i] > 0 and n_h[i] > 0)
            rec[4] += n_m[i]
            rec[5] += n_h[i]
            rec[6] += n_m[i] ** 2
            rec[7] += n_h[i] ** 2
    np.savez_compressed(
        dyad_path,
        dyad=dyad_plus.astype(np.int32),
        n_obs=cnt[0].sum(axis=0).astype(np.int32),
        n_m=cnt[1].sum(axis=0).astype(np.int32),
        n_h=cnt[2].sum(axis=0).astype(np.int32),
        sum_pm=fcnt[3].sum(axis=0).astype(np.float32),
        sum_ph=fcnt[4].sum(axis=0).astype(np.float32),
        n_h_part=cnt[5].sum(axis=0).astype(np.int32),
        sum_ph_part=fcnt[6].sum(axis=0).astype(np.float32),
    )
    if win:
        w_arr = np.array(sorted(win), dtype=np.int32)
        m_arr = np.stack([win[w] for w in w_arr])
        np.savez_compressed(
            win_path, window=w_arr,
            n_fibers=m_arr[:, 0], n_mfib=m_arr[:, 1], n_hfib=m_arr[:, 2],
            n_bothfib=m_arr[:, 3], sum_m=m_arr[:, 4], sum_h=m_arr[:, 5],
            sum_m2=m_arr[:, 6], sum_h2=m_arr[:, 7],
        )
    res = dict(stats)
    res.update({"sample": sample, "chrom": chrom, "dyads": n_dyad,
                "elapsed_s": round(time.time() - t0, 1)})
    return res


def extract_stage(samples, chroms, bams, fasta, outdir, tau, min_mapq, win_bp,
                  threads, force, logger):
    """Fan the per-chromosome extraction out over `threads` workers."""
    tasks = []
    for chrom in chroms:
        for s in samples:
            tasks.append((s, chrom, bams[s], fasta,
                          os.path.join(outdir, "data", s, s), tau, min_mapq, win_bp, force))
    for s in samples:
        os.makedirs(os.path.join(outdir, "data", s), exist_ok=True)
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=threads) as pool:
        for res in pool.map(extract_chrom, tasks):
            done += 1
            logger.info(f"[{done}/{len(tasks)}] {res}")
    logger.info(f"extract stage finished: {done} (sample, chromosome) tasks")


# ---------------- annotation ----------------
def merge_intervals(starts, ends):
    """Merge overlapping intervals; returns sorted (starts, ends)."""
    if len(starts) == 0:
        return starts, ends
    order = np.argsort(starts)
    s, e = starts[order], ends[order]
    ms, me = [s[0]], [e[0]]
    for i in range(1, len(s)):
        if s[i] <= me[-1]:
            me[-1] = max(me[-1], e[i])
        else:
            ms.append(s[i]); me.append(e[i])
    return np.array(ms), np.array(me)


def covered_mask(pos, ms, me):
    """Boolean mask of positions covered by the merged intervals."""
    hit = np.zeros(len(pos), dtype=bool)
    if len(ms) == 0:
        return hit
    i = np.searchsorted(ms, pos, side="right") - 1
    ok = i >= 0
    hit[ok] = pos[ok] < me[i[ok]]
    return hit


def load_annotation(tss_bed, te_bed):
    """Parse promoter/gene-body and TE-class intervals per chromosome.

    Promoter = TSS +/- 2000 bp; gene body = min(tss,tes)..max(tss,tes)
    minus promoter (promoter wins). TE classes come from column 8 (class_id)
    of the canonical TE BED; '?' suffixes are stripped and
    Unknown/Unspecified/Retroposon collapse to otherTE. Intervals are
    merged per class.
    """
    ann = collections.defaultdict(
        lambda: {"promoter": ([], []), "gene_body": ([], []),
                 "te": collections.defaultdict(lambda: ([], []))})
    if tss_bed:
        with open(tss_bed) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                tss = int(c[2]) if c[5] == "-" else int(c[1])
                tes = int(c[7])
                a, b = min(tss, tes), max(tss, tes)
                ann[c[0]]["promoter"][0].append(max(0, tss - 2000))
                ann[c[0]]["promoter"][1].append(tss + 2000)
                ann[c[0]]["gene_body"][0].append(a)
                ann[c[0]]["gene_body"][1].append(b)
    if te_bed:
        with open(te_bed) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 8:
                    continue
                cls = c[7].rstrip("?")
                if cls in ("Unknown", "Unspecified", "Retroposon"):
                    cls = "otherTE"
                d = ann[c[0]]["te"][cls]
                d[0].append(int(c[1]))
                d[1].append(int(c[2]))
    out = {}
    for chrom, d in ann.items():
        prom = merge_intervals(np.array(d["promoter"][0], dtype=np.int64),
                               np.array(d["promoter"][1], dtype=np.int64))
        gb = merge_intervals(np.array(d["gene_body"][0], dtype=np.int64),
                             np.array(d["gene_body"][1], dtype=np.int64))
        te = {k: merge_intervals(np.array(v[0], dtype=np.int64),
                                 np.array(v[1], dtype=np.int64))
              for k, v in d["te"].items()}
        out[chrom] = {"promoter": prom, "gene_body": gb, "te": te}
    return out


# ---------------- aggregation ----------------
def aggregate_stage(samples, chroms, outdir, tss_bed, te_bed, win, min_obs, logger):
    """Join per-chromosome npz tables across samples; write summary TSVs."""
    ann = load_annotation(tss_bed, te_bed)
    global_stats = {s: collections.Counter() for s in samples}
    context_rows = []
    window_rows = {}
    for chrom in chroms:
        a = ann.get(chrom, {"promoter": (np.array([], dtype=np.int64),) * 2,
                            "gene_body": (np.array([], dtype=np.int64),) * 2,
                            "te": {}})
        dyads, wins = {}, {}
        for s in samples:
            dpath = os.path.join(outdir, "data", s, f"{s}.{chrom}.dyad.npz")
            if not os.path.exists(dpath):
                raise FileNotFoundError(f"missing extraction product {dpath}")
            d = np.load(dpath)
            dyads[s] = {k: d[k] for k in d.files}
            wpath = os.path.join(outdir, "data", s, f"{s}.{chrom}.window.npz")
            if os.path.exists(wpath):
                w = np.load(wpath)
                wins[s] = {k: w[k] for k in w.files}
        pos = dyads[samples[0]]["dyad"].astype(np.int64)
        for s in samples[1:]:
            if not np.array_equal(pos, dyads[s]["dyad"].astype(np.int64)):
                raise ValueError(f"dyad axis mismatch between samples on {chrom}")
        prom = covered_mask(pos, *a["promoter"])
        gbody = covered_mask(pos, *a["gene_body"]) & ~prom
        inter = ~(prom | gbody)
        genic_masks = {"promoter": prom, "gene_body": gbody, "intergenic": inter}
        assigned = np.zeros(len(pos), bool)
        te_order = []
        for cls in TE_CLASSES:
            iv = a["te"].get(cls)
            m = covered_mask(pos, *iv) & ~assigned if iv else np.zeros(len(pos), bool)
            assigned |= m
            te_order.append((cls, m))
        te_order.append(("nonTE", ~assigned))
        widx = pos // win
        for s in samples:
            dd = dyads[s]
            for axis, items in (("genic", genic_masks.items()), ("te", te_order)):
                for cls, mask in items:
                    context_rows.append((s, chrom, axis, cls, int(mask.sum()),
                                         int(dd["n_obs"][mask].sum()), int(dd["n_m"][mask].sum()),
                                         int(dd["n_h"][mask].sum()), float(dd["sum_pm"][mask].sum()),
                                         float(dd["sum_ph"][mask].sum())))
            g = global_stats[s]
            g["n_obs"] += int(dd["n_obs"].sum()); g["n_m"] += int(dd["n_m"].sum())
            g["n_h"] += int(dd["n_h"].sum()); g["sum_pm"] += float(dd["sum_pm"].sum())
            g["sum_ph"] += float(dd["sum_ph"].sum())
            g["n_h_part"] += int(dd["n_h_part"].sum())
            g["sum_ph_part"] += float(dd["sum_ph_part"].sum())
            nw = int(widx.max()) + 1 if len(widx) else 0
            if nw:
                agg = {k: np.bincount(widx, weights=dd[k], minlength=nw)
                       for k in ("n_obs", "n_m", "n_h", "sum_pm", "sum_ph")}
                for w in np.unique(widx):
                    rec = window_rows.setdefault((chrom, int(w)), {})
                    rec[s] = {k: float(v[w]) for k, v in agg.items()}
        for s in samples:
            if s not in wins:
                continue
            w = wins[s]
            for i, wi in enumerate(w["window"]):
                rec = window_rows.setdefault((chrom, int(wi)), {})
                rec.setdefault(s, {})
                rec[s].update({
                    "n_fibers": float(w["n_fibers"][i]), "n_mfib": float(w["n_mfib"][i]),
                    "n_hfib": float(w["n_hfib"][i]), "n_bothfib": float(w["n_bothfib"][i]),
                    "sum_m": float(w["sum_m"][i]), "sum_h": float(w["sum_h"][i]),
                })
        logger.info(f"aggregated {chrom}")
    summary = os.path.join(outdir, "summary")
    os.makedirs(summary, exist_ok=True)
    with open(os.path.join(summary, "window_rates.tsv"), "w") as fh:
        fh.write("chrom\twindow\t" + "\t".join(f"{s}.{c}" for s in samples for c in WIN_COLS) + "\n")
        for key in sorted(window_rows):
            rec = window_rows[key]
            if not all(s in rec for s in samples):
                continue
            vals = [rec[s].get(c, 0.0) for s in samples for c in WIN_COLS]
            fh.write(f"{key[0]}\t{key[1]}\t" + "\t".join(f"{v:.4f}" for v in vals) + "\n")
    with open(os.path.join(summary, "context_stats_long.tsv"), "w") as fh:
        fh.write("sample\tchrom\taxis\tclass\tn_dyads\tn_obs\tn_m\tn_h\tsum_pm\tsum_ph\n")
        for r in context_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(os.path.join(summary, "global_stats.tsv"), "w") as fh:
        fh.write("sample\tn_obs\tn_m\tn_h\tsum_pm\tsum_ph\tn_h_part\tsum_ph_part\n")
        for s in samples:
            g = global_stats[s]
            fh.write(f"{s}\t{g['n_obs']}\t{g['n_m']}\t{g['n_h']}\t{g['sum_pm']:.1f}"
                     f"\t{g['sum_ph']:.1f}\t{g['n_h_part']}\t{g['sum_ph_part']:.1f}\n")
    logger.info(f"summary tables written under {summary} "
                f"({len(window_rows)} windows, min_obs={min_obs} applied downstream)")
    return summary


def write_manifest(outdir, logger):
    """Write the data/ file manifest (declared module output)."""
    rows = []
    for s in sorted(os.listdir(os.path.join(outdir, "data"))):
        sdir = os.path.join(outdir, "data", s)
        if not os.path.isdir(sdir):
            continue
        for f in sorted(os.listdir(sdir)):
            p = os.path.join(sdir, f)
            rows.append((s, f, os.path.getsize(p)))
    with open(os.path.join(outdir, "data_manifest.tsv"), "w") as fh:
        fh.write("sample\tfile\tbytes\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    logger.info(f"data_manifest.tsv written ({len(rows)} files)")


def parse_args():
    """Parse CLI arguments."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-g", "--groups", required=True,
                    help='two-group design JSON {label:[samples]}, control group first')
    ap.add_argument("-b", "--bams", required=True,
                    help='JSON {sample: aligned_sorted_bam} with jasmine MM/ML calls')
    ap.add_argument("-f", "--fasta", required=True, help="reference fasta (indexed)")
    ap.add_argument("-o", "--out", required=True, help="output directory")
    ap.add_argument("-t", "--tss-bed", default=None,
                    help="optional genes_tss.bed for promoter/gene-body context")
    ap.add_argument("-e", "--te-bed", default=None,
                    help="optional rmsk TE BED (class in column 8) for TE context")
    ap.add_argument("-a", "--tau", type=float, default=0.5,
                    help="per-mod call threshold on ML probability (default 0.5)")
    ap.add_argument("-m", "--min-mapq", type=int, default=20,
                    help="minimum alignment MAPQ (default 20)")
    ap.add_argument("-w", "--win", type=int, default=10000,
                    help="single-molecule window size in bp (default 10000)")
    ap.add_argument("-n", "--min-obs", type=int, default=50,
                    help="minimum own-strand observations per window (default 50)")
    ap.add_argument("-F", "--min-fibers", type=int, default=20,
                    help="minimum fibers per window for single-molecule stats (default 20)")
    ap.add_argument("-j", "--threads", type=int, default=4,
                    help="parallel (sample, chromosome) extraction workers (default 4)")
    ap.add_argument("-l", "--log", default=None, help="log file path (also logs to stdout)")
    ap.add_argument("-x", "--force-rerun", action="store_true",
                    help="re-extract even when npz products already exist")
    return ap.parse_args()


def main():
    """Orchestrate extraction, aggregation and manifest writing."""
    args = parse_args()
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    logger = setup_logger("mods_relationship_run", log_file=args.log, stream=sys.stdout)
    groups = json.loads(args.groups)
    bams = json.loads(args.bams)
    if len(groups) != 2 or not all(groups.values()):
        raise ValueError(f"--groups must define exactly 2 non-empty groups, got {groups!r}")
    samples = [s for g in groups.values() for s in g]
    missing = [s for s in samples if s not in bams]
    if missing:
        raise ValueError(f"--bams is missing samples {missing}")
    fai = args.fasta + ".fai"
    if not os.path.exists(fai):
        raise FileNotFoundError(f"reference index not found: {fai}")
    with open(fai) as fh:
        chroms = [line.split("\t")[0] for line in fh if line.strip()]
    logger.info(f"groups={groups} samples={samples} chroms={len(chroms)}")
    extract_stage(samples, chroms, bams, args.fasta, args.out, args.tau,
                  args.min_mapq, args.win, args.threads, args.force_rerun, logger)
    aggregate_stage(samples, chroms, args.out, args.tss_bed, args.te_bed,
                    args.win, args.min_obs, logger)
    write_manifest(args.out, logger)
    logger.info("mods_relationship_run finished")


if __name__ == "__main__":
    main()
