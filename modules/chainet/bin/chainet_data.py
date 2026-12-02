#!/usr/bin/env python3
"""Training-data construction for ChAI-Net (chromatin co-accessibility).

Data layer of Lee et al., bioRxiv 2026 (10.64898/2026.10.29.762938),
adapted to fibertools element channels:

- per-fibre binarized accessibility: a 16-bp bin of a 2,048-bp window is
  accessible on a fibre when >= --bin-cov-min of the bin is covered by
  that fibre's MSP blocks (the paper binarizes per-nucleotide NN-HMM
  accessibility calls at 0.5; bin-level MSP coverage is the channel
  equivalent);
- windows are kept when >= --min-fibers fibres span the ENTIRE window
  (paper: 8; "contiguous coverage is important");
- observed co-accessibility matrix: for every bin pair, the fraction of
  spanning fibres on which BOTH bins are accessible (128 x 128 symmetric);
- average accessibility track: per-bin fraction of spanning fibres with
  the bin accessible (128; the baseline model's target);
- fold split by virtual contigs (chromosome hashing) into
  train/val/test = 80/10/10, fold-wise expected-matrix normalization done
  at training time to prevent leaky pre-processing;
- input features: one-hot 2,048-bp DNA sequence read via the .fai index.

Outputs (per fold suffix train/val/test):
  <out-prefix>.<fold>.npz : X_seq (n,4,2048) uint8, Y_obs (n,128,128)
  float32, Y_track (n,128) float32, n_fibers (n,), chrom (n,), start (n,)
  <out-prefix>.summary.tsv : counts of kept/skipped windows per fold.

Usage:
    python chainet_data.py --msp s1=s1.msp.bed.gz --fasta mm10.fa \
        --windows windows.bed --out-prefix out/chainet
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from chainet_lib import (  # noqa: E402
    load_fai,
    read_fasta_window,
    setup_logger,
    write_tsv,
)

FOLD_TRAIN, FOLD_VAL, FOLD_TEST = "train", "val", "test"


def fold_of_chrom(chrom: str) -> str:
    """Deterministic 80/10/10 virtual-contig split (chromosome hashing)."""
    h = int(hashlib.md5(chrom.encode()).hexdigest(), 16) % 10
    return FOLD_TRAIN if h < 8 else (FOLD_VAL if h == 8 else FOLD_TEST)


def load_windows(path: str, seq_len: int
                 ) -> List[Tuple[str, int, int, str]]:
    """Window BED: chrom, start, end, name; start must be seq_len-aligned
    shape (end - start == seq_len enforced by trimming)."""
    out: List[Tuple[str, int, int, str]] = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            if e - s < seq_len:
                continue
            out.append((f[0], s, s + seq_len, f[3] if len(f) > 3 else "."))
    if not out:
        raise ValueError(f"no windows parsed from {path}")
    return out


def stream_msp_blocks(path: str):
    """Stream (chrom, start, end, name, interior_blocks) from a BED12."""
    import gzip
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            try:
                start, end = int(f[1]), int(f[2])
                n = int(f[9])
            except ValueError:
                continue
            sizes = [int(x) for x in f[10].rstrip(",").split(",") if x != ""]
            starts = [int(x) for x in f[11].rstrip(",").split(",") if x != ""]
            blocks = []
            for i in range(min(n, len(sizes), len(starts))):
                bs = start + starts[i]
                blocks.append((bs, bs + sizes[i]))
            if len(blocks) >= 2:
                blocks = blocks[1:-1]  # fibertools sentinels
            yield f[0], start, end, f[3], blocks


def fibre_bins(blocks: Sequence[Tuple[int, int]], w0: int, n_bins: int,
               bin_bp: int, cov_min: float) -> np.ndarray:
    """Binarized accessibility of one fibre over a window (n_bins bool)."""
    acc = np.zeros(n_bins, dtype=bool)
    for bs, be in blocks:
        if be <= w0 or bs >= w0 + n_bins * bin_bp:
            continue
        s = max(bs, w0)
        e = min(be, w0 + n_bins * bin_bp)
        b0 = (s - w0) // bin_bp
        b1 = -((w0 + n_bins * bin_bp - e) // -bin_bp)
        for b in range(b0, min(b1, n_bins)):
            lo = max(w0 + b * bin_bp, s)
            hi = min(w0 + (b + 1) * bin_bp, e)
            if (hi - lo) / bin_bp >= cov_min:
                acc[b] = True
    return acc


def one_hot(seq: str) -> np.ndarray:
    """DNA one-hot (4, L) uint8; N maps to all zeros."""
    lut = {"A": 0, "C": 1, "G": 2, "T": 3}
    X = np.zeros((4, len(seq)), dtype=np.uint8)
    for i, ch in enumerate(seq.upper()):
        j = lut.get(ch)
        if j is not None:
            X[j, i] = 1
    return X


def run(args: argparse.Namespace, logger) -> int:
    windows = load_windows(str(args.windows), args.seq_len)
    msp = {}
    for kv in args.msp:
        if "=" not in kv:
            raise ValueError(f"--msp expects SAMPLE=PATH, got {kv!r}")
        sample, path = kv.split("=", 1)
        msp[sample] = path
    fai = load_fai(str(args.fasta) + ".fai")
    n_bins = args.seq_len // args.bin_size

    by_chrom: Dict[str, List[int]] = {}
    for i, w in enumerate(windows):
        by_chrom.setdefault(w[0], []).append(i)
    for c in by_chrom:
        by_chrom[c].sort(key=lambda i: windows[i][1])

    counts = np.zeros(len(windows), dtype=np.int32)
    obs_acc: Dict[int, np.ndarray] = {}
    track = np.zeros((len(windows), n_bins), dtype=np.int32)
    w_starts = {c: [windows[i][1] for i in by_chrom[c]] for c in by_chrom}

    from bisect import bisect_left, bisect_right
    for sample, path in msp.items():
        logger.info(f"streaming {sample}: {path}")
        for chrom, s, e, _name, blocks in stream_msp_blocks(path):
            idxs = by_chrom.get(chrom)
            if not idxs or not blocks:
                continue
            starts = w_starts[chrom]
            i0 = bisect_left(starts, s)
            i1 = bisect_right(starts, e - args.seq_len)
            for wi in idxs[i0:i1]:
                w = windows[wi]
                if w[1] < s or w[2] > e:
                    continue
                v = fibre_bins(blocks, w[1], n_bins, args.bin_size,
                               args.bin_cov_min)
                obs_acc.setdefault(wi, np.zeros((n_bins, n_bins),
                                                dtype=np.int32))
                obs_acc[wi] += np.outer(v, v)
                track[wi] += v.astype(np.int32)
                counts[wi] += 1
        logger.info(f"{sample} done; windows with data so far: {len(obs_acc)}")

    folds = {FOLD_TRAIN: [], FOLD_VAL: [], FOLD_TEST: []}
    skipped = {FOLD_TRAIN: 0, FOLD_VAL: 0, FOLD_TEST: 0}
    for wi, w in enumerate(windows):
        fold = fold_of_chrom(w[0])
        if counts[wi] >= args.min_fibers:
            folds[fold].append(wi)
        else:
            skipped[fold] += 1

    out_prefix = args.out_prefix
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for fold, idxs in folds.items():
        n = len(idxs)
        X = np.zeros((n, 4, args.seq_len), dtype=np.uint8)
        Y = np.zeros((n, n_bins, n_bins), dtype=np.float32)
        T = np.zeros((n, n_bins), dtype=np.float32)
        C = np.zeros((n,), dtype=np.int32)
        meta = []
        for k, wi in enumerate(idxs):
            w = windows[wi]
            seq = read_fasta_window(str(args.fasta), fai, w[0], w[1], w[2])
            X[k] = one_hot(seq)
            Y[k] = obs_acc[wi] / max(counts[wi], 1)
            T[k] = track[wi] / max(counts[wi], 1)
            C[k] = counts[wi]
            meta.append(f"{w[0]}\t{w[1]}")
        np.savez_compressed(
            f"{out_prefix}.{fold}.npz", X_seq=X, Y_obs=Y, Y_track=T,
            n_fibers=C, meta=np.array(meta))
        rows.append([fold, n, skipped[fold],
                     int(counts[idxs].min()) if n else 0,
                     int(counts[idxs].mean()) if n else 0])
        logger.info(f"{fold}: kept={n} skipped={skipped[fold]}")
    write_tsv(str(Path(f"{out_prefix}.summary.tsv")),
              ["fold", "windows_kept", "windows_skipped_low_fibers",
               "min_fibers_kept", "mean_fibers_kept"], rows)
    return 0


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="chainet_data.py",
        description="ChAI-Net training data from fibertools MSP channels.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-s", "--msp", action="append", required=True,
                   help="SAMPLE=PATH MSP BED12 channel (repeatable)")
    p.add_argument("-f", "--fasta", type=Path, required=True,
                   help="reference FASTA (with .fai)")
    p.add_argument("-w", "--windows", type=Path, required=True,
                   help="window BED (2,048-bp windows, any stride)")
    p.add_argument("-o", "--out-prefix", type=Path, required=True,
                   help="output prefix; writes <prefix>.<fold>.npz")
    p.add_argument("--seq-len", type=int, default=2048)
    p.add_argument("--bin-size", type=int, default=16,
                   help="co-accessibility matrix bin (bp)")
    p.add_argument("--bin-cov-min", type=float, default=0.5,
                   help="bin accessible when this fraction is MSP-covered")
    p.add_argument("--min-fibers", type=int, default=8,
                   help="fibres spanning the whole window (paper: 8)")
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("ChaiNetData",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for kv in args.msp:
        if "=" not in kv:
            logger.error(f"--msp expects SAMPLE=PATH, got {kv!r}")
            return 1
        if not Path(kv.split("=", 1)[1]).exists():
            logger.error(f"input not found: {kv.split('=', 1)[1]}")
            return 1
    for f in (args.fasta, args.windows):
        if not Path(f).exists():
            logger.error(f"input not found: {f}")
            return 1
    if not Path(str(args.fasta) + ".fai").exists():
        logger.error(f"FASTA index missing: {args.fasta}.fai "
                     "(run samtools faidx)")
        return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
