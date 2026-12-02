#!/usr/bin/env python3
"""Train ChAI-Net (and the average-accessibility baseline) on co-accessibility.

Model and training of Lee et al., bioRxiv 2026 (10.64898/2026.10.29.762938),
adapted from the Akita architecture (Basenji software):

- trunk: 1D conv tower over the 2,048-bp one-hot sequence down to a
  length-128 representation;
- head: pairwise broadcast features (sum / |difference| of trunk
  positions) -> dilated residual 2D convolutions -> 1x1 conv -> a
  symmetrized 128 x 128 co-accessibility map;
- loss: MSE over the upper triangle of the map; the target is the
  observed matrix minus the FOLD-WISE expected matrix (bin-wise mean of
  the fold's observed matrices, computed separately per fold to prevent
  leaky pre-processing);
- training: SGD with momentum, batch 16, <= 60 epochs, early stopping on
  validation MSE (patience 12); augmentation = reverse-complement (the
  target map is flipped consistently) plus a one-bin random shift with
  zero-padding (the paper shifts by +/-11 bp, sub-bin at 16-bp bins);
- baseline: the same trunk with a 1D conv head predicting the average
  accessibility track (128), MSE loss, no normalization.

Usage:
    python chainet_train.py --data-prefix out/chainet \
        --outdir out/ --epochs 60 --lr 0.0065 --batch-size 16
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from chainet_lib import setup_logger, write_tsv  # noqa: E402

RC_LUT = np.array([3, 2, 1, 0], dtype=np.uint8)  # A<->T, C<->G


def load_fold(prefix: Path, fold: str) -> Dict[str, np.ndarray]:
    path = Path(f"{prefix}.{fold}.npz")
    if not path.exists():
        raise FileNotFoundError(f"missing fold data: {path}")
    z = np.load(path)
    return {k: z[k] for k in z.files}


def augment_pair(X: np.ndarray, Y: np.ndarray, rng: np.random.RandomState,
                 shift_bins: int) -> Tuple[np.ndarray, np.ndarray]:
    """Reverse-complement + one-bin shift; target flipped consistently."""
    n, _c, L = X.shape
    nb = Y.shape[-1]
    Xo, Yo = X.copy(), Y.copy()
    for i in range(n):
        if rng.rand() < 0.5:
            Xo[i] = X[i][:, ::-1][RC_LUT, :]
            Yo[i] = Y[i][::-1, ::-1]
    if shift_bins > 0 and rng.rand() < 0.5:
        side = rng.randint(0, 2)
        if side == 0:
            Xo = Xo[:, :, shift_bins:]
            Yo = np.pad(Yo[:, shift_bins:, shift_bins:],
                        ((0, 0), (0, shift_bins), (0, shift_bins)))
        else:
            Xo = Xo[:, :, :-shift_bins]
            Yo = np.pad(Yo[:, :-shift_bins, :-shift_bins],
                        ((0, 0), (shift_bins, 0), (shift_bins, 0)))
    return Xo, Yo


def augment_track(X: np.ndarray, T: np.ndarray, rng: np.random.RandomState,
                  shift_bins: int) -> Tuple[np.ndarray, np.ndarray]:
    """RC + shift for the 1D average-accessibility baseline."""
    Xo, To = X.copy(), T.copy()
    for i in range(X.shape[0]):
        if rng.rand() < 0.5:
            Xo[i] = X[i][:, ::-1][RC_LUT, :]
            To[i] = T[i][::-1]
    if shift_bins > 0 and rng.rand() < 0.5:
        if rng.randint(0, 2) == 0:
            Xo = Xo[:, :, shift_bins:]
            To = np.pad(To[:, shift_bins:], ((0, 0), (0, shift_bins)))
        else:
            Xo = Xo[:, :, :-shift_bins]
            To = np.pad(To[:, :-shift_bins], ((0, 0), (shift_bins, 0)))
    return Xo, To


def build_models(seq_len: int, n_bins: int, channels: int = 64,
                 head_channels: int = 32,
                 dilations: Sequence[int] = (1, 2, 4)):
    """(ChaiNet, AverageAccessNet) in PyTorch."""
    import torch
    import torch.nn as nn

    def trunk() -> nn.Sequential:
        layers = [
            nn.Conv1d(4, channels, kernel_size=17, stride=2, padding=8),
            nn.BatchNorm1d(channels), nn.ReLU(),
            nn.Conv1d(channels, channels, 9, 2, 4),
            nn.BatchNorm1d(channels), nn.ReLU(),
            nn.Conv1d(channels, channels, 9, 2, 4),
            nn.BatchNorm1d(channels), nn.ReLU(),
            nn.Conv1d(channels, channels, 9, 2, 4),
            nn.BatchNorm1d(channels), nn.ReLU(),
            nn.Conv1d(channels, channels, 9, 1, 4),
            nn.BatchNorm1d(channels), nn.ReLU(),
        ]
        return nn.Sequential(*layers)

    class ResBlock2d(nn.Module):
        def __init__(self, ch: int, dil: int):
            super().__init__()
            self.net = nn.Sequential(
                nn.Conv2d(ch, ch, 3, padding=dil, dilation=dil),
                nn.ReLU(),
                nn.Conv2d(ch, ch, 3, padding=dil, dilation=dil),
            )

        def forward(self, x):
            return torch.relu(x + self.net(x))

    class ChaiNet(nn.Module):
        def __init__(self):
            super().__init__()
            self.trunk = trunk()
            self.proj = nn.Conv1d(channels, head_channels, 1)
            blocks = [ResBlock2d(2 * head_channels, d) for d in dilations]
            self.head = nn.Sequential(*blocks)
            self.out = nn.Conv2d(2 * head_channels, 1, 1)

        def forward(self, x):
            h = self.proj(self.trunk(x))  # (B, C, 128)
            s = h.unsqueeze(3) + h.unsqueeze(2)      # (B, C, L, L)
            d = (h.unsqueeze(3) - h.unsqueeze(2)).abs()
            pair = torch.cat([s, d], dim=1)
            y = self.out(self.head(pair)).squeeze(1)
            return 0.5 * (y + y.transpose(1, 2))

    class AverageAccessNet(nn.Module):
        def __init__(self):
            super().__init__()
            self.trunk = trunk()
            self.head = nn.Sequential(
                nn.Conv1d(channels, channels, 9, 1, 4),
                nn.ReLU(),
                nn.Conv1d(channels, 1, 1),
            )

        def forward(self, x):
            return self.head(self.trunk(x)).squeeze(1)

    return ChaiNet(), AverageAccessNet()


def triu_loss(pred, target, mask):
    import torch
    diff = (pred - target) ** 2
    return (diff * mask).sum() / mask.sum().clamp(min=1)


def train_map_model(args, folds, logger) -> Dict[str, object]:
    import torch
    from torch.utils.data import DataLoader, TensorDataset
    torch.manual_seed(args.seed)
    rng = np.random.RandomState(args.seed)

    n_bins = folds["train"]["Y_obs"].shape[-1]
    triu = np.triu(np.ones((n_bins, n_bins), dtype=np.float32))
    mask = torch.tensor(triu)

    def targets(fold: str) -> np.ndarray:
        Y = folds[fold]["Y_obs"].astype(np.float32)
        return Y - Y.mean(axis=0, keepdims=True)

    model, _baseline = build_models(args.seq_len, n_bins)
    n_params = sum(p.numel() for p in model.parameters())
    logger.info(f"ChaiNet parameters: {n_params}")
    opt = torch.optim.SGD(model.parameters(), lr=args.lr, momentum=0.9)
    Xtr, Ytr = folds["train"]["X_seq"], targets("train")
    ds = TensorDataset(torch.tensor(Xtr, dtype=torch.float32),
                       torch.tensor(Ytr, dtype=torch.float32))
    dl = DataLoader(ds, batch_size=args.batch_size, shuffle=True,
                    drop_last=False)
    Xva, Yva = torch.tensor(folds["val"]["X_seq"], dtype=torch.float32), \
        torch.tensor(targets("val"), dtype=torch.float32)

    best_val, best_epoch, patience = float("inf"), -1, 0
    history = []
    ckpt = Path(args.outdir) / "chainet_best.pt"
    for epoch in range(1, args.epochs + 1):
        model.train()
        tot, nbatch = 0.0, 0
        for xb, yb in dl:
            xa, ya = augment_pair(xb.numpy(), yb.numpy(), rng,
                                  args.shift_bins)
            xb, yb = torch.tensor(xa, dtype=torch.float32), \
                torch.tensor(ya, dtype=torch.float32)
            opt.zero_grad()
            loss = triu_loss(model(xb), yb, mask)
            loss.backward()
            if args.clip_norm > 0:
                torch.nn.utils.clip_grad_norm_(model.parameters(),
                                               args.clip_norm)
            opt.step()
            tot += float(loss)
            nbatch += 1
        model.eval()
        with torch.no_grad():
            val = float(triu_loss(model(Xva), Yva, mask))
        if not np.isfinite(val):
            logger.info(f"epoch {epoch}: val loss not finite - stopping")
            break
        history.append([epoch, round(tot / max(nbatch, 1), 6), round(val, 6)])
        logger.info(f"epoch {epoch}: train={tot / max(nbatch, 1):.5f} "
                    f"val={val:.5f}")
        if val < best_val - 1e-9:
            best_val, best_epoch, patience = val, epoch, 0
            torch.save(model.state_dict(), ckpt)
        else:
            patience += 1
            if patience >= args.patience:
                logger.info(f"early stop at epoch {epoch} "
                            f"(best {best_epoch})")
                break
    if best_epoch < 0:
        raise RuntimeError(
            "validation loss never became finite; no checkpoint saved "
            "(lower --lr or raise --clip-norm)")
    model.load_state_dict(torch.load(ckpt))
    test = evaluate_map(model, folds, mask)
    write_tsv(str(Path(args.outdir) / "chainet_history.tsv"),
              ["epoch", "train_mse", "val_mse"], history)
    return {"model": "chainet", "params": int(n_params),
            "best_epoch": best_epoch, "val_mse": round(best_val, 6),
            "test": test, "checkpoint": str(ckpt)}


def evaluate_map(model, folds, mask) -> Dict[str, Optional[float]]:
    """Per-fold MSE / mean Pearson r over the fold-normalized target."""
    import torch
    model.eval()
    out: Dict[str, float] = {}
    for fold in ("val", "test"):
        n = folds[fold]["X_seq"].shape[0]
        if n == 0:
            out[f"{fold}_mse"] = None
            out[f"{fold}_pearson"] = None
            continue
        Y = folds[fold]["Y_obs"].astype(np.float32)
        T = Y - Y.mean(axis=0, keepdims=True)
        with torch.no_grad():
            P = model(torch.tensor(folds[fold]["X_seq"],
                                   dtype=torch.float32)).numpy()
        mses, rs = [], []
        for i in range(P.shape[0]):
            iu = np.triu_indices_from(T[i])
            y, p = T[i][iu], P[i][iu]
            mses.append(float(np.mean((p - y) ** 2)))
            if np.std(y) > 0 and np.std(p) > 0:
                rs.append(float(np.corrcoef(y, p)[0, 1]))
        out[f"{fold}_mse"] = round(float(np.mean(mses)), 6)
        out[f"{fold}_pearson"] = round(float(np.mean(rs)), 4) if rs else None
    return out


def train_track_model(args, folds, logger) -> Dict[str, object]:
    import torch
    from torch.utils.data import DataLoader, TensorDataset
    torch.manual_seed(args.seed)
    rng = np.random.RandomState(args.seed)
    n_bins = folds["train"]["Y_track"].shape[-1]
    _m, model = build_models(args.seq_len, n_bins)
    n_params = sum(p.numel() for p in model.parameters())
    logger.info(f"AverageAccessNet parameters: {n_params}")
    opt = torch.optim.SGD(model.parameters(), lr=args.lr, momentum=0.9)
    ds = TensorDataset(torch.tensor(folds["train"]["X_seq"],
                                       dtype=torch.float32),
                       torch.tensor(folds["train"]["Y_track"].astype(
                           np.float32)))
    dl = DataLoader(ds, batch_size=args.batch_size, shuffle=True)
    best_val, best_epoch, patience = float("inf"), -1, 0
    ckpt = Path(args.outdir) / "chainet_baseline_best.pt"
    for epoch in range(1, args.epochs + 1):
        model.train()
        tot, nbatch = 0.0, 0
        for xb, yb in dl:
            xa, ya = augment_track(xb.numpy(), yb.numpy(), rng,
                                   args.shift_bins)
            xb, yb = torch.tensor(xa, dtype=torch.float32), \
                torch.tensor(ya, dtype=torch.float32)
            opt.zero_grad()
            loss = torch.mean((model(xb) - yb) ** 2)
            loss.backward()
            opt.step()
            tot += float(loss)
            nbatch += 1
        model.eval()
        with torch.no_grad():
            val = float(torch.mean(
                (model(torch.tensor(folds["val"]["X_seq"],
                                    dtype=torch.float32))
                 - torch.tensor(folds["val"]["Y_track"].astype(np.float32)))
                ** 2))
        if val < best_val - 1e-9:
            best_val, best_epoch, patience = val, epoch, 0
            torch.save(model.state_dict(), ckpt)
        else:
            patience += 1
            if patience >= args.patience:
                break
    model.load_state_dict(torch.load(ckpt))
    return {"model": "chainet_baseline", "params": int(n_params),
            "best_epoch": best_epoch, "val_mse": round(best_val, 6),
            "checkpoint": str(ckpt)}


def run(args: argparse.Namespace, logger) -> int:
    folds = {f: load_fold(args.data_prefix, f) for f in ("train", "val",
                                                         "test")}
    logger.info("folds: train={0} val={1} test={2}".format(
        folds["train"]["X_seq"].shape[0], folds["val"]["X_seq"].shape[0],
        folds["test"]["X_seq"].shape[0]))
    if folds["train"]["X_seq"].shape[0] == 0:
        logger.error("empty train fold; check the chromosome fold split")
        return 1
    if folds["val"]["X_seq"].shape[0] == 0:
        logger.error("empty validation fold - early stopping needs it; "
                     "add more chromosomes/windows or rename contigs")
        return 1
    args.outdir.mkdir(parents=True, exist_ok=True)
    results = [train_map_model(args, folds, logger)]
    if args.with_baseline:
        results.append(train_track_model(args, folds, logger))
    with open(Path(args.outdir) / "chainet_metrics.json", "w") as fh:
        json.dump({"results": results,
                   "args": {k: getattr(args, k) for k in
                            ("lr", "batch_size", "epochs", "patience",
                             "shift_bins", "seed")}}, fh, indent=1)
    logger.info("wrote chainet_metrics.json")
    return 0


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="chainet_train.py",
        description="Train ChAI-Net and the average-accessibility baseline.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-d", "--data-prefix", type=Path, required=True,
                   help="prefix from chainet_data.py (<prefix>.<fold>.npz)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--seq-len", type=int, default=2048)
    p.add_argument("--lr", type=float, default=0.0065,
                   help="learning rate (paper optimum)")
    p.add_argument("--batch-size", type=int, default=16)
    p.add_argument("--epochs", type=int, default=60)
    p.add_argument("--patience", type=int, default=12,
                   help="early-stop patience on val MSE (paper: 12)")
    p.add_argument("--shift-bins", type=int, default=1,
                   help="random shift augmentation (bins; paper: +/-11 bp)")
    p.add_argument("--clip-norm", type=float, default=1.0,
                   help="gradient-norm clip (0 disables; stability guard "
                        "not in the paper)")
    p.add_argument("--with-baseline", action="store_true",
                   help="also train the average-accessibility baseline")
    p.add_argument("--seed", type=int, default=8)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("ChaiNetTrain",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
