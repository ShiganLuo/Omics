#!/usr/bin/env python
"""Decision table linking pathway responder profiles to communication edges.

For every gene set (pathway) the caller registers, leader cell types are the
strongest significant responders in the overview summary.tsv, followers are
the remaining significant responders; each leader->follower pair is checked
against the differential LR chain table for direction-concordant edges.

Concordance test: an edge is concordant in a contrast when it is significant
there and sign(delta_magnitude) == sign(follower's set NES). The pair-level
statistic is the concordance rate over all evaluated edges, tested against
p=0.5 by a one-sided binomial test with BH correction across rows. Labels are
evidence-level ('concordant_edges_enriched'), never causal claims; the plan's
criteria 3/4 (ligand-target attribution, common upstream driver) depend on
the P1/P2 analyses and stay 'pending' here.
"""

import argparse
import os
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chain-tsv", required=True)
    p.add_argument("--summary", action="append", required=True,
                   help="official_set_name=/path/to/summary.tsv (repeatable)")
    p.add_argument("--out", required=True)
    p.add_argument("--doc-out", required=True,
                   help="method-note markdown for the verdict columns")
    p.add_argument("--top-leaders", type=int, default=2)
    p.add_argument("--padj-cut", type=float, default=0.05)
    return p.parse_args()


def cell_type_key(name):
    """Canonical comparison key: summary uses '_' where h5ad uses spaces."""
    return str(name).replace("_", " ").strip().lower()


def bh_adjust(pvals):
    """Benjamini-Hochberg adjusted p-values (order-preserving)."""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    adj = [0.0] * n
    running = 1.0
    for rank, idx in reversed(list(enumerate(order, start=1))):
        val = pvals[idx] * n / rank
        running = min(running, val)
        adj[idx] = min(1.0, running)
    return adj


def main():
    args = parse_args()
    import pandas as pd
    from scipy.stats import binomtest

    chain = pd.read_csv(args.chain_tsv, sep="\t")
    for col in ("source", "target", "trajectory"):
        if col not in chain.columns:
            raise ValueError(f"{args.chain_tsv}: missing column {col!r}")
    delta_cols = [c for c in chain.columns
                  if c.startswith("delta_magnitude::")]
    sig_cols = [c for c in chain.columns if c.startswith("significant::")]
    tokens = [c.split("::", 1)[1] for c in delta_cols]
    if sorted(tokens) != sorted(c.split("::", 1)[1] for c in sig_cols):
        raise ValueError(
            f"{args.chain_tsv}: delta/significant contrast columns disagree")

    out_rows = []
    for spec in args.summary:
        if "=" not in spec:
            raise ValueError(f"--summary needs name=path, got {spec!r}")
        set_name, path = spec.split("=", 1)
        if not os.path.isfile(path):
            raise ValueError(f"--summary file not found: {path}")
        summary = pd.read_csv(path, sep="\t")
        for col in ("cell_type", "contrast", "nes", "gsea_padj"):
            if col not in summary.columns:
                raise ValueError(f"{path}: missing column {col!r}")
        summary = summary.copy()
        summary["ct_key"] = summary["cell_type"].map(cell_type_key)
        summary["token"] = summary["contrast"].map(str)

        responders = {}
        for _, r in summary.iterrows():
            entry = responders.setdefault(r["ct_key"], {})
            entry[r["token"]] = {"nes": float(r["nes"]),
                                 "padj": float(r["gsea_padj"])}
        scored = []
        for ct, per_token in responders.items():
            sig_tokens = [t for t, v in per_token.items()
                          if v["padj"] < args.padj_cut]
            if not sig_tokens:
                continue
            amp = max(abs(per_token[t]["nes"]) for t in sig_tokens)
            scored.append((amp, ct, sig_tokens))
        scored.sort(key=lambda x: (-x[0], x[1]))
        leaders = [ct for _, ct, _ in scored[:args.top_leaders]]
        followers = [ct for _, ct, _ in scored[args.top_leaders:]]

        for leader in leaders:
            leader_sig = [t for t, v in responders.get(leader, {}).items()
                          if v["padj"] < args.padj_cut]
            for follower in followers:
                edges = chain[(chain["source"].map(cell_type_key) == leader)
                              & (chain["target"].map(cell_type_key) == follower)]
                follower_sig_tokens = [
                    t for t in tokens
                    if responders.get(follower, {}).get(t, {}).get("padj", 1)
                    < args.padj_cut]
                per_token_counts = {}
                n_eval = 0
                n_conc = 0
                for token in follower_sig_tokens:
                    dcol = f"delta_magnitude::{token}"
                    scol = f"significant::{token}"
                    if len(edges) == 0:
                        per_token_counts[token] = (0, 0)
                        continue
                    sign_nes = (1 if responders[follower][token]["nes"] > 0
                                else -1)
                    sig = edges[edges[scol].fillna(False).astype(bool)]
                    concordant = sig[(sig[dcol] > 0) == (sign_nes > 0)]
                    per_token_counts[token] = (int(len(sig)),
                                               int(len(concordant)))
                    n_eval += len(sig)
                    n_conc += len(concordant)
                rate = (n_conc / n_eval) if n_eval else 0.0
                if n_eval:
                    pval = float(binomtest(n_conc, n_eval, 0.5,
                                          alternative="greater").pvalue)
                else:
                    pval = 1.0
                if not follower_sig_tokens:
                    verdict = "follower_not_significant"
                elif n_eval == 0:
                    verdict = "no_significant_edge"
                else:
                    verdict = "test_pending"
                top = (edges.sort_values("sum_abs_delta", ascending=False)
                       .iloc[0] if len(edges) else None)
                out_rows.append({
                    "set": set_name,
                    "leader": leader,
                    "follower": follower,
                    "leader_significant_contrasts": ",".join(leader_sig),
                    "follower_significant_contrasts":
                        ",".join(follower_sig_tokens),
                    "follower_nes": ";".join(
                        f"{t}:{responders[follower][t]['nes']:.3f}"
                        for t in sorted(responders.get(follower, {}))),
                    "n_edges_evaluated": n_eval,
                    "n_concordant_edges": n_conc,
                    "concordance_rate": round(rate, 4),
                    "binom_p_greater": pval,
                    "per_contrast_eval_conc": ";".join(
                        f"{t}:{per_token_counts.get(t, (0, 0))[0]}/"
                        f"{per_token_counts.get(t, (0, 0))[1]}"
                        for t in follower_sig_tokens),
                    "top_edge": (f"{top['ligand_complex']}->"
                                 f"{top['receptor_complex']}"
                                 if top is not None else ""),
                    "top_edge_trajectory": (top["trajectory"]
                                            if top is not None else ""),
                    "verdict": verdict,
                    "p1_ligand_target_attribution": "pending",
                    "p2_common_driver_check": "pending",
                })

    out = pd.DataFrame(out_rows)
    if out.empty:
        raise RuntimeError(
            "judge table is empty — no significant responders in the "
            "registered summary tables")
    tested = out["verdict"] == "test_pending"
    adj = bh_adjust(out.loc[tested, "binom_p_greater"].tolist())
    out.loc[tested, "binom_padj"] = adj
    out["binom_padj"] = out["binom_padj"].fillna(1.0)
    out.loc[tested & (out["concordance_rate"] > 0.5)
            & (out["binom_padj"] < args.padj_cut), "verdict"] = \
        "concordant_edges_enriched"
    out.loc[tested & (out["verdict"] == "test_pending"), "verdict"] = \
        "concordance_not_enriched"

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)

    with open(args.doc_out, "w") as fh:
        fh.write(
            "# 判定表 — 统计量定义与口径\n\n"
            "对象:每条通路基因集的 overview summary.tsv(领跑/跟随细胞 = 该集合\n"
            f"GSEA padj < {args.padj_cut} 的显著应答者,按 |NES| 排序取前 "
            f"{args.top_leaders} 为领跑,其余为跟随)。\n\n"
            "## 统计量\n\n"
            "- **n_edges_evaluated**:跟随细胞显著的对比里,该 leader→follower\n"
            "  对显著(样本内置换 p 阈值内)的 LR 边数(按对比累计);\n"
            "- **n_concordant_edges**:其中 sign(delta_magnitude) 与跟随细胞\n"
            "  该对比 NES 同号的边数;\n"
            "- **concordance_rate**:两者之比;\n"
            "- **binom_p_greater**:一致率对 p=0.5 的单侧二项检验 p 值,\n"
            f"  **binom_padj** = 全表 BH 校正(阈值 {args.padj_cut});\n"
            "- **verdict**:`concordant_edges_enriched` = 一致率 > 0.5 且\n"
            "  校正后显著;`concordance_not_enriched` = 不显著;\n"
            "  `no_significant_edge` / `follower_not_significant` = 无可评估边。\n\n"
            "## 口径边界\n\n"
            "- 判定只到**证据层**(通讯边存在且方向一致),不构成传播/因果结论;\n"
            "- 方向一致在每对细胞数百条显著边中较常见,须读一致率与校正 p,\n"
            "  单条边不构成证据;\n"
            "- 判据 3(配体→靶基因归因,P1 NicheNet)与判据 4(共同上游驱动,\n"
            "  激素响应对照)列为 pending,补齐前不得表述为\"传播\";\n"
            "- 每组 1 个样本,跨组差异只出效应量 + 样本内置换显著性。\n")

    n_enr = int((out["verdict"] == "concordant_edges_enriched").sum())
    print(f"judge table: {len(out)} rows over {out['set'].nunique()} sets, "
          f"{n_enr} concordance-enriched", file=sys.stderr)


if __name__ == "__main__":
    main()
