#!/usr/bin/env python3
"""Predict with a trained ChAI-Net checkpoint; in silico motif perturbation.

Prediction and interpretation layer of Lee et al., bioRxiv 2026
(10.64898/2026.10.29.762938):

- per-window prediction on a fold's npz (from chainet_data.py):
  per-window MSE / Pearson r against the fold-normalized observed matrix
  and the observed co-accessibility score (diagonal +/- 2 bins zeroed,
  8 x 8 sliding mean, maximum) for observed and predicted maps;
- in silico perturbation: insert a motif consensus (FASTA record) into
  GC-matched background windows (FASTA), or ablate / reverse-complement a
  span; effect = 1 - Pearson's r between the pre- and post-perturbation
  predicted maps (the paper's 1 - r effect size).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from chainet_lib import (  # noqa: E402
    co_access_score,
    setup_logger,
    write_tsv,
)


def load_model(checkpoint: Path, seq_len: int, n_bins: int):
    import torch
    from chainet_train import build_models
    model, _baseline = build_models(seq_len, n_bins)
    model.load_state_dict(torch.load(checkpoint, map_location="cpu"))
    model.eval()
    return model


def predict_windows(args: argparse.Namespace, logger) -> int:
    z = np.load(Path(f"{args.data_prefix}.{args.fold}.npz"))
    X, Y, C = z["X_seq"], z["Y_obs"].astype(np.float32), z["n_fibers"]
    meta = [m.split("\t") for m in z["meta"].tolist()]
    n_bins = Y.shape[-1]
    model = load_model(Path(args.checkpoint), X.shape[-1], n_bins)
    import torch
    with torch.no_grad():
        P = model(torch.tensor(X, dtype=torch.float32)).numpy()
    T = Y - Y.mean(axis=0, keepdims=True)
    rows = []
    for i in range(P.shape[0]):
        iu = np.triu_indices_from(T[i])
        y, p = T[i][iu], P[i][iu]
        mse = float(np.mean((p - y) ** 2))
        r = float(np.corrcoef(y, p)[0, 1]) if np.std(y) > 0 and np.std(p) > 0 \
            else float("nan")
        rows.append([meta[i][0], meta[i][1], int(C[i]),
                     co_access_score(Y[i]), co_access_score(P[i]),
                     round(mse, 6), round(r, 4)])
    out = Path(args.outdir) / f"chainet_window_scores.{args.fold}.tsv"
    write_tsv(str(out), ["chrom", "start", "n_fibers", "observed_score",
                         "predicted_score", "mse", "pearson_r"], rows)
    logger.info(f"wrote {out} ({len(rows)} windows)")
    if args.save_maps:
        np.savez_compressed(
            Path(args.outdir) / f"chainet_predictions.{args.fold}.npz",
            predicted=P, observed=Y, meta=z["meta"])
    return 0


def read_fasta_records(path: Path) -> List[Dict[str, str]]:
    records: List[Dict[str, str]] = []
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    records.append({"name": name, "seq": "".join(seq)})
                name, seq = line[1:].strip().split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        records.append({"name": name, "seq": "".join(seq)})
    return records


def perturb(args: argparse.Namespace, logger) -> int:
    backgrounds = read_fasta_records(Path(args.backgrounds))
    motifs = read_fasta_records(Path(args.motif_fasta))
    if not backgrounds or not motifs:
        logger.error("empty motif/background FASTA")
        return 1
    seq_len = len(backgrounds[0]["seq"])
    n_bins = seq_len // args.bin_size
    model = load_model(Path(args.checkpoint), seq_len, n_bins)
    from chainet_data import one_hot
    import torch

    def predict(seqs: Sequence[str]) -> np.ndarray:
        X = np.stack([one_hot(s) for s in seqs])
        with torch.no_grad():
            return model(torch.tensor(X, dtype=torch.float32)).numpy()

    rows = []
    for bg in backgrounds:
        seq = bg["seq"].upper()
        base_maps = predict([seq])
        for motif in motifs:
            ins = seq[:args.insert_offset] + motif["seq"].upper() + \
                seq[args.insert_offset + len(motif["seq"]):]
            abl = seq[:args.insert_offset] + \
                "N" * len(motif["seq"]) + \
                seq[args.insert_offset + len(motif["seq"]):]
            flip = seq[:args.insert_offset] + \
                motif["seq"].upper()[::-1].translate(
                    str.maketrans("ACGT", "TGCA")) + \
                seq[args.insert_offset + len(motif["seq"]):]
            maps = predict([ins, abl, flip])
            for label, m in (("insert", maps[0]), ("ablate", maps[1]),
                             ("flip", maps[2])):
                iu = np.triu_indices_from(base_maps[0])
                a, b = base_maps[0][iu], m[iu]
                effect = 1.0 - float(np.corrcoef(a, b)[0, 1]) \
                    if np.std(a) > 0 and np.std(b) > 0 else 0.0
                rows.append([bg["name"], motif["name"], label,
                             args.insert_offset, len(motif["seq"]),
                             round(effect, 4),
                             co_access_score(m)])
    out = Path(args.outdir) / "chainet_perturbation.tsv"
    write_tsv(str(out), ["background", "motif", "perturbation", "offset",
                         "motif_len", "effect_1_minus_r",
                         "predicted_co_access_score"], rows)
    logger.info(f"wrote {out} ({len(rows)} perturbation effects)")
    return 0


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="chainet_predict.py",
        description="ChAI-Net prediction + in silico motif perturbation.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    pw = sub.add_parser("windows", help="score a fold's windows")
    pw.add_argument("-d", "--data-prefix", type=Path, required=True)
    pw.add_argument("--fold", type=str, default="test")
    pw.add_argument("-c", "--checkpoint", type=Path, required=True,
                    help="chainet_best.pt from chainet_train.py")
    pw.add_argument("-o", "--outdir", type=Path, required=True)
    pw.add_argument("--save-maps", action="store_true",
                    help="also dump predicted maps npz")
    pw.add_argument("-l", "--log", type=Path, default=None)

    pt = sub.add_parser("perturb", help="in silico motif perturbation")
    pt.add_argument("-c", "--checkpoint", type=Path, required=True)
    pt.add_argument("-b", "--backgrounds", type=Path, required=True,
                    help="FASTA of 2,048-bp background windows")
    pt.add_argument("-m", "--motif-fasta", type=Path, required=True,
                    help="FASTA of motif consensus sequences (CWMs)")
    pt.add_argument("--insert-offset", type=int, default=1024,
                    help="motif insertion offset within the background")
    pt.add_argument("--bin-size", type=int, default=16)
    pt.add_argument("-o", "--outdir", type=Path, required=True)
    pt.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("ChaiNetPredict",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if not Path(args.checkpoint).exists():
        logger.error(f"checkpoint not found: {args.checkpoint}")
        return 1
    if args.cmd == "windows":
        return predict_windows(args, logger)
    return perturb(args, logger)


if __name__ == "__main__":
    sys.exit(main())
