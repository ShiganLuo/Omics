#!/usr/bin/env python
"""TEsenescence 引擎:TE × 衰老/基因程序关联诊断(covariation / coupling / gsea / figures)。

四个子命令分别对应模块四条规则;所有路径参数 required=True,由 .smk 从 config
传入,引擎不带任何路径/数值硬编码默认(旋钮默认值住在模块 TEsenescence.json)。
统计实现移植自 HERVK_RVLP_diagnosis/scripts/(伪批量共变、超几何机会校准、BH、
单细胞 Spearman 耦合与深度对照、逐基因排序、gseapy prerank、判据图),统计代码
照抄不改;仅做通用化(路径/阈值走旗标、面板与候选走输入)。

单细胞输入为双文件契约:--h5ad-counts-json 提供整数 counts(merged h5ad 的 X),
--h5ad-annot-json 提供注释(auto h5ad 的 obs.cell_type / obs.sample_id),两文件
按 obs_names(barcode)交集关联(auto 是 merged 的细胞子集);面板分数从整数
counts 现算 log1p(CP10k),深度对照 = 基因行(gene_type != 'TE')counts 之和。
"""
import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, rankdata, spearmanr, t as tdist

# ---- 统计口径常量(照搬源脚本,非 CLI 默认) ----
AGING_TAG = "age_effect"        # 衰老对比名标记
MAJORITY_MIN = 2                # 面板"多数同向"最少基因数
MIN_DET = 0.10                  # 排序表 TE 检出率下限
MIN_N = 200                     # 排序表最少细胞数
MIN_FAM_COMBOS = 3              # 家族层相关最少组合数
POOLED = "pooled_all_samples"   # 汇总 scope 标签
SAMPLE_COL = "sample_id"        # obs 样本列
MIN_COPY_LEN = 6000             # ≥6 kb 近全长拷贝长度下限
RANK_STEP = 1500                # 排序表分块宽度
GSEA_THREADS = 4                # gseapy 线程数
VERDICT_STYLE = {               # verdict 色块(文字, 颜色)
    "green": ("capable family + aging up", "#d9ead3"),
    "yellow": ("capable family,\nno aging up", "#fff2cc"),
    "orange": ("aging up,\nnot particle-capable", "#f9cb9c"),
    "gray": ("no capability,\nno aging up", "#eeeeee"),
}
VERDICT_ORDER = ["green", "yellow", "orange", "gray"]


# ===================== CLI =====================
def load_json_map(raw, what):
    try:
        m = json.loads(raw)
    except json.JSONDecodeError as e:
        raise SystemExit(f"--{what} 不是合法 JSON: {e}")
    if not isinstance(m, dict):
        raise SystemExit(f"--{what} 必须是 JSON 对象(dict)")
    return m


def require_files(paths, what):
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        raise SystemExit(f"{what} 文件缺失: {missing}")


def add_shared(p):
    p.add_argument("--panels-json", required=True,
                   help='面板定义 JSON 对象: {"panel_name": ["GENE", ...], ...}')
    p.add_argument("--te-candidates", nargs="*", default=None,
                   help="TE 亚家族白名单;省略=全部,裸标志=空(报错)")
    p.add_argument("--outdir", required=True, help="输出目录")


def parse_args(argv):
    ap = argparse.ArgumentParser(prog="te_senescence.py", description=__doc__)
    sub = ap.add_subparsers(dest="sub", required=True)

    c = sub.add_parser("covariation", help="伪批量 TE×面板共变 + 超几何校准 + 家族聚合")
    add_shared(c)
    c.add_argument("--deg-te-json", required=True,
                   help='组织→TE 伪批量 DEG 表路径,JSON 对象: {"tissue": "path", ...}')
    c.add_argument("--deg-gene-json", required=True,
                   help='组织→基因伪批量 DEG 表路径,JSON 对象')
    c.add_argument("--tissues", nargs="+", required=True, help="组织名列表")
    c.add_argument("--strict-padj", type=float, required=True)
    c.add_argument("--strict-lfc", type=float, required=True)
    c.add_argument("--nominal-padj", type=float, required=True)
    c.add_argument("--family-aggregate", action="store_true",
                   help="按 rmsk family 聚合(需 --rmsk-gtf)")
    c.add_argument("--rmsk-gtf", help="rmsk TE 注释 GTF(family_id)")

    u = sub.add_parser("coupling", help="单细胞 TE×面板耦合 + 各面板深度对照")
    add_shared(u)
    u.add_argument("--h5ad-counts-json", required=True,
                   help='组织→整数 counts h5ad(merged,X=counts)路径,JSON 对象')
    u.add_argument("--h5ad-annot-json", required=True,
                   help='组织→注释 h5ad(auto,obs.cell_type)路径,JSON 对象')
    u.add_argument("--focus-cell-types-json", required=True,
                   help='焦点细胞类型 JSON 对象: {"tissue": ["cell type", ...]}, {}=全部')
    u.add_argument("--gmts", nargs="*", default=None,
                   help="GMT 文件路径列表;排序表基因全集取其基因(缺省=全部基因行)")
    u.add_argument("--depth-control", action="store_true")

    g = sub.add_parser("gsea", help="TE 相关基因排序 + GSEA + 深度对照裁剪")
    add_shared(g)
    g.add_argument("--h5ad-counts-json", required=True)
    g.add_argument("--h5ad-annot-json", required=True)
    g.add_argument("--coupling-tsv", required=True, help="tesen_coupling 产物(选行)")
    g.add_argument("--focus-cell-types-json", required=True)
    g.add_argument("--gmts", nargs="*", default=None,
                   help="GMT 文件路径列表;空/缺省只写 manifest")
    g.add_argument("--permutation-num", type=int, required=True)
    g.add_argument("--min-set-size", type=int, required=True)
    g.add_argument("--max-set-size", type=int, required=True)
    g.add_argument("--seed", type=int, required=True)
    g.add_argument("--depth-control", action="store_true")

    f = sub.add_parser("figures", help="判据表/耦合图 + 口径文档")
    f.add_argument("--outdir", required=True)
    f.add_argument("--formats", nargs="*", default=None, help="输出图格式列表")
    f.add_argument("--dpi", type=int, required=True)
    f.add_argument("--rmsk-gtf", default=None,
                   help="rmsk GTF(可选):判据表 family / copies≥6kb 列由此取")
    f.add_argument("--capable-families", nargs="*", default=None,
                   help="有产颗粒先例的 family_id 列表;缺省=无家族有先例")
    f.add_argument("--max-rows", type=int, default=30,
                   help="判据表图与耦合图最多画 N 行(<=0 = 不截断);超限时按 "
                        "strict 衰老上调数降序 -> co-up 组合数降序 -> TE 名升序 选行截断,"
                        "全量行见 te_panel_covariation.tsv(默认 30)")

    return ap.parse_args(argv)


def main(argv):
    args = parse_args(argv)
    panels = load_json_map(args.panels_json, "panels-json") if hasattr(args, "panels_json") else {}
    if hasattr(args, "panels_json") and not panels:
        raise SystemExit("--panels-json 为空:面板定义必须来自 config(Params.TEsenescence.shared.panels)")
    te_candidates = getattr(args, "te_candidates", None)
    if te_candidates is not None and len(te_candidates) == 0:
        raise SystemExit("--te-candidates 裸标志=空名单;要全部候选请省略该标志")

    deg_te = deg_gene = None
    if args.sub == "covariation":
        deg_te = load_json_map(args.deg_te_json, "deg-te-json")
        deg_gene = load_json_map(args.deg_gene_json, "deg-gene-json")
        require_files([deg_te[t] for t in args.tissues], "TE DEG")
        require_files([deg_gene[t] for t in args.tissues], "gene DEG")
        if args.family_aggregate:
            if not args.rmsk_gtf:
                raise SystemExit("--family-aggregate 需要 --rmsk-gtf")
            require_files([args.rmsk_gtf], "rmsk GTF")
    elif args.sub == "coupling":
        counts_map = load_json_map(args.h5ad_counts_json, "h5ad-counts-json")
        annot_map = load_json_map(args.h5ad_annot_json, "h5ad-annot-json")
        load_json_map(args.focus_cell_types_json, "focus-cell-types-json")
        require_files(list(counts_map.values()) + list(annot_map.values()), "h5ad")
        if args.gmts:
            require_files(list(args.gmts), "gmt")
    elif args.sub == "gsea":
        counts_map = load_json_map(args.h5ad_counts_json, "h5ad-counts-json")
        annot_map = load_json_map(args.h5ad_annot_json, "h5ad-annot-json")
        load_json_map(args.focus_cell_types_json, "focus-cell-types-json")
        require_files(list(counts_map.values()) + list(annot_map.values()) + [args.coupling_tsv],
                      "h5ad/coupling")
        if args.gmts:
            require_files(list(args.gmts), "gmt")
    elif args.sub == "figures":
        require_files([os.path.join(args.outdir, "te_panel_coupling.tsv"),
                       os.path.join(args.outdir, "te_panel_covariation.tsv")], "上游产物")
        if args.rmsk_gtf:
            require_files([args.rmsk_gtf], "rmsk GTF")

    print(f"[te_senescence:{args.sub}] 参数面校验通过")
    if args.sub == "covariation":
        run_covariation(args, panels, deg_te, deg_gene)
    elif args.sub == "coupling":
        run_coupling(args, panels)
    elif args.sub == "gsea":
        run_gsea(args, panels)
    elif args.sub == "figures":
        run_figures(args)


# ===================== 统计工具(照搬源脚本) =====================
def bh(p):
    p = np.nan_to_num(np.asarray(p, dtype=float), nan=1.0)
    order = np.argsort(p)
    q = np.empty_like(p)
    q[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def spear(x, y):
    """Spearman rho/p;NA if too few cells or either variable constant."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 3:
        return None, None, "n_cells<3"
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return None, None, "constant_variable"
    r, p = spearmanr(x, y)
    if not np.isfinite(r):
        return None, None, "non_finite"
    return float(r), float(p), None


def spear_cols(x_rank_c, y_rank_c, n):
    """Vectorized Spearman from pre-ranked centered columns; returns rho, p."""
    num = x_rank_c.T @ y_rank_c
    den = np.sqrt((x_rank_c ** 2).sum(axis=0) * (y_rank_c ** 2).sum())
    rho = num / den
    rho = np.clip(rho, -1 + 1e-12, 1 - 1e-12)
    tstat = rho * np.sqrt((n - 2) / (1 - rho ** 2))
    p = 2 * tdist.sf(np.abs(tstat), n - 2)
    return rho, p


def fisher_ci(rho, n):
    if n <= 3 or not np.isfinite(rho) or abs(rho) >= 1:
        return (np.nan, np.nan)
    z = np.arctanh(rho)
    se = 1.0 / np.sqrt(n - 3)
    return (float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se)))


def fmt_rho(v):
    return f"{v:.2f}" if abs(v) >= 0.005 else "0.00"


# ===================== rmsk GTF 解析 =====================
_ATTR_RE = {
    "gene_id": re.compile(r'gene_id "([^"]*)"'),
    "family_id": re.compile(r'family_id "([^"]*)"'),
}


def parse_rmsk_gtf(path):
    """解析 rmsk GTF → (gene→family, gene→≥6kb 拷贝数, family→成员集合)。"""
    gene_family, gene_copies = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            mg = _ATTR_RE["gene_id"].search(f[8])
            if not mg:
                continue
            gene = mg.group(1)
            mf = _ATTR_RE["family_id"].search(f[8])
            if mf and mf.group(1):
                gene_family[gene] = mf.group(1)
            try:
                length = int(f[4]) - int(f[3]) + 1
            except ValueError:
                continue
            if length >= MIN_COPY_LEN:
                gene_copies[gene] = gene_copies.get(gene, 0) + 1
    family_members = {}
    for gene, fam in gene_family.items():
        family_members.setdefault(fam, set()).add(gene)
    return gene_family, gene_copies, family_members


# ===================== covariation =====================
COV_COLS = ["te", "tissue", "comparison", "cell_type", "te_log2FC", "te_strict",
            "panel", "n_tested", "n_nominal", "n_up", "n_dn",
            "med_lfc_nominal", "med_lfc_all"]
ENRICH_COLS = ["tissue", "te", "panel", "co_up", "n_up_rows", "K_up_combos",
               "N_combos", "p_hyper", "max_lfc", "q_bh"]
FAM_COLS = ["family", "panel", "n_combos", "rho_fam_vs_panel", "p_spearman",
            "n_fam_up_panel_up", "n_fam_dn_panel_dn"]


def load_deg(path, nominal_padj, strict_padj, strict_lfc, what):
    d = pd.read_csv(path)
    need = {"gene", "cell_type", "comparison", "log2FC", "pval_adj"}
    lack = need - set(d.columns)
    if lack:
        raise SystemExit(f"{what} 缺列 {sorted(lack)}: {path}")
    d["nominal"] = d["pval_adj"] < nominal_padj
    d["strict"] = (d["pval_adj"] < strict_padj) & (d["log2FC"].abs() >= strict_lfc)
    return d


def _gene_panel_long(gene_df, panels, tissue):
    """基因 DEG 表 × 面板定义 → gene×panel 长表(面板基因缺失即跳过)。"""
    membership = pd.DataFrame(
        [(g, p) for p, gs in panels.items() for g in gs], columns=["gene", "panel"])
    m = gene_df.merge(membership, on="gene", how="inner")
    m = m.assign(tissue=tissue)
    m["is_up"] = m["nominal"] & (m["log2FC"] > 0)
    m["is_dn"] = m["nominal"] & (m["log2FC"] < 0)
    return m


def panel_covariation(te_frames, gene_frames, panels, tissues, te_candidates):
    """TE 名义档行 × 面板:上/下计数与位移中位数(源 te_senescence_panel_covariation)。"""
    grp = ["tissue", "comparison", "cell_type", "panel"]
    out_frames = []
    for tissue in tissues:
        te = te_frames[tissue]
        te = te[te["nominal"]]
        if te_candidates is not None:
            te = te[te["gene"].isin(te_candidates)]
        gl = _gene_panel_long(gene_frames[tissue], panels, tissue)
        all_agg = gl.groupby(grp, as_index=False).agg(
            n_tested=("gene", "size"), med_lfc_all=("log2FC", "median"))
        sig = gl[gl["nominal"]]
        sig_agg = sig.groupby(grp, as_index=False).agg(
            n_nominal=("gene", "size"), n_up=("is_up", "sum"), n_dn=("is_dn", "sum"),
            med_lfc_nominal=("log2FC", "median"))
        te2 = te.assign(tissue=tissue, _k=1)
        cross = te2.merge(pd.DataFrame({"panel": list(panels), "_k": 1}), on="_k").drop(columns="_k")
        m = cross.merge(all_agg, on=grp, how="left").merge(sig_agg, on=grp, how="left")
        for col in ("n_tested", "n_nominal", "n_up", "n_dn"):
            m[col] = m[col].fillna(0).astype(int)
        m = m.rename(columns={"gene": "te", "log2FC": "te_log2FC", "strict": "te_strict"})
        out_frames.append(m[COV_COLS])
    if not out_frames:
        return pd.DataFrame(columns=COV_COLS)
    return pd.concat(out_frames, ignore_index=True)


def panel_enrichment(te_all, gene_all, panels, tissues, nominal_padj, te_candidates):
    """TE 上调行与"面板多数同向组合"的超几何机会校准 + BH(源 te_covariation_enrichment)。"""
    te = te_all.copy()
    te["nom"] = te["pval_adj"] < nominal_padj
    if te_candidates is not None:
        te = te[te["gene"].isin(te_candidates)]
    pan = gene_all[gene_all["pval_adj"] < nominal_padj]
    # 面板聚合:仅名义档基因行
    membership = pd.DataFrame(
        [(g, p) for p, gs in panels.items() for g in gs], columns=["gene", "panel"])
    gl = pan.merge(membership, on="gene", how="inner")
    agg = gl.groupby(["tissue", "comparison", "cell_type", "panel"])["log2FC"].agg(
        n_up=lambda s: int((s > 0).sum()), n_dn=lambda s: int((s < 0).sum()),
        med="median").reset_index()
    agg["up_combo"] = (agg["n_up"] >= MAJORITY_MIN) & (agg["n_up"] > agg["n_dn"])
    aging = agg["comparison"].str.contains(AGING_TAG)
    res = []
    for tissue in tissues:
        ag = te[te["nom"] & te["comparison"].str.contains(AGING_TAG) & (te["tissue"] == tissue)]
        for panel in panels:
            pu = agg[(agg["tissue"] == tissue) & (agg["panel"] == panel) & aging]
            N = len(pu)
            K = int(pu["up_combo"].sum())
            combos_up = set(map(tuple, pu.loc[pu["up_combo"], ["comparison", "cell_type"]].values))
            combos_all = set(map(tuple, pu[["comparison", "cell_type"]].values))
            for gene, g in ag.groupby("gene"):
                up = g[g["log2FC"] > 0]
                mask = np.array([(c, t) in combos_all
                                 for c, t in zip(up["comparison"], up["cell_type"])], dtype=bool)
                up = up.loc[mask]
                x = len(set(map(tuple, up[["comparison", "cell_type"]].values)) & combos_up)
                n = len(up)
                if n == 0:
                    continue
                res.append({"tissue": tissue, "te": gene, "panel": panel,
                            "co_up": x, "n_up_rows": n, "K_up_combos": K, "N_combos": N,
                            "p_hyper": float(hypergeom.sf(x - 1, N, K, n)),
                            "max_lfc": float(up["log2FC"].max())})
    out = pd.DataFrame(res, columns=ENRICH_COLS)
    if len(out):
        out["q_bh"] = bh(out["p_hyper"].to_numpy())
        out = out.sort_values(["q_bh", "p_hyper", "co_up"], ascending=[True, True, False])
    return out.reset_index(drop=True)


def run_covariation(args, panels, deg_te, deg_gene):
    os.makedirs(args.outdir, exist_ok=True)
    te_frames, gene_frames = {}, {}
    for t in args.tissues:
        te_frames[t] = load_deg(deg_te[t], args.nominal_padj, args.strict_padj,
                                args.strict_lfc, "TE DEG")
        gene_frames[t] = load_deg(deg_gene[t], args.nominal_padj, args.strict_padj,
                                  args.strict_lfc, "gene DEG")
    te_all = pd.concat([f.assign(tissue=t) for t, f in te_frames.items()], ignore_index=True)
    gene_all = pd.concat([f.assign(tissue=t) for t, f in gene_frames.items()], ignore_index=True)

    cov = panel_covariation(te_frames, gene_frames, panels, args.tissues, args.te_candidates)
    cov_path = os.path.join(args.outdir, "te_panel_covariation.tsv")
    cov.to_csv(cov_path, sep="\t", index=False)
    print(f"[te_senescence:covariation] {cov_path} rows={len(cov)}")

    enr = panel_enrichment(te_all, gene_all, panels, args.tissues, args.nominal_padj,
                           args.te_candidates)
    enr_path = os.path.join(args.outdir, "te_covariation_enrichment.tsv")
    enr.to_csv(enr_path, sep="\t", index=False)
    print(f"[te_senescence:covariation] {enr_path} rows={len(enr)}")

    if args.family_aggregate:
        gene_family, _gene_copies, _fam_members = parse_rmsk_gtf(args.rmsk_gtf)
        fam = te_all[te_all["gene"].isin(gene_family)].copy()
        fam["family"] = fam["gene"].map(gene_family)
        rows = []
        if len(fam):
            membership = pd.DataFrame(
                [(g, p) for p, gs in panels.items() for g in gs], columns=["gene", "panel"])
            pan = gene_all[gene_all["pval_adj"] < args.nominal_padj]
            gl = pan.merge(membership, on="gene", how="inner")
            agg = gl.groupby(["tissue", "comparison", "cell_type", "panel"])["log2FC"].agg(
                n_up=lambda s: int((s > 0).sum()), n_dn=lambda s: int((s < 0).sum()),
                med="median").reset_index()
            fagg = fam.groupby(["family", "tissue", "comparison", "cell_type"])["log2FC"].agg(
                n_members="size", fam_med_lfc="median").reset_index()
            mm = fagg.merge(agg, on=["tissue", "comparison", "cell_type"])
            mm["aging"] = mm["comparison"].str.contains(AGING_TAG)
            for family, gf in mm.groupby("family"):
                for panel in panels:
                    g = gf[(gf["panel"] == panel) & gf["aging"]]
                    if len(g) < MIN_FAM_COMBOS:
                        continue
                    rho, p = spearmanr(g["fam_med_lfc"], g["med"])
                    rows.append({"family": family, "panel": panel, "n_combos": len(g),
                                 "rho_fam_vs_panel": rho, "p_spearman": p,
                                 "n_fam_up_panel_up": int(
                                     ((g["fam_med_lfc"] > 0) & (g["med"] > 0)).sum()),
                                 "n_fam_dn_panel_dn": int(
                                     ((g["fam_med_lfc"] < 0) & (g["med"] < 0)).sum())})
        fam_out = pd.DataFrame(rows, columns=FAM_COLS)
        fam_path = os.path.join(args.outdir, "te_family_covariation.tsv")
        fam_out.to_csv(fam_path, sep="\t", index=False)
        print(f"[te_senescence:covariation] {fam_path} rows={len(fam_out)}"
              f"(family 层组合门槛 n_combos>={MIN_FAM_COMBOS})")
    print("[te_senescence:covariation] 完成")


# ===================== 单细胞上下文(双 h5ad 契约) =====================
def load_tissue_context(tissue, counts_path, annot_path, panels):
    """读入一对 h5ad:counts 源(X)+ 注释源(obs),按 obs_names 交集对齐后现算矩阵。"""
    try:
        import scanpy as sc
    except ImportError:
        raise SystemExit("缺少 scanpy:单细胞步骤需 scanpy 环境"
                         "(如 apptainer exec --cleanenv <scanpy.sif> python)")
    import scipy.sparse as sp

    annot = sc.read_h5ad(annot_path, backed="r")
    if "cell_type" not in annot.obs.columns:
        annot.file.close()
        raise SystemExit(f"[{tissue}] 注释 h5ad 缺少 obs['cell_type']: {annot_path}")
    ann_names = [str(x) for x in annot.obs_names]
    ann_ct = annot.obs["cell_type"].astype(str).to_numpy()
    if SAMPLE_COL in annot.obs.columns:
        ann_sample = annot.obs[SAMPLE_COL].astype(str).to_numpy()
    else:
        ann_sample = [None] * len(ann_names)
    raw_gene_type = None
    try:
        rv = annot.raw.var
        if "gene_type" in rv.columns:
            raw_gene_type = pd.Series(rv["gene_type"].astype(str).to_numpy(),
                                      index=[str(x) for x in rv.index])
    except Exception:
        raw_gene_type = None
    annot.file.close()

    ann = {}
    for n, c, s in zip(ann_names, ann_ct, ann_sample):
        if n not in ann:
            ann[n] = (c, s)

    counts = sc.read_h5ad(counts_path)
    X = counts.X.tocsr() if sp.issparse(counts.X) else sp.csr_matrix(counts.X)
    count_names = [str(x) for x in counts.obs_names]
    pos_count = {n: i for i, n in enumerate(count_names)}
    common = sorted(set(count_names) & set(ann))
    if not common:
        raise SystemExit(f"[{tissue}] counts 与注释 h5ad 无 obs_names 交集: "
                         f"{counts_path} vs {annot_path}")
    rows = np.array([pos_count[n] for n in common])
    X = X[rows]
    ct = np.array([ann[n][0] for n in common], dtype=object)
    sample_src = [ann[n][1] for n in common]
    if all(s is None for s in sample_src):
        if SAMPLE_COL not in counts.obs.columns:
            raise SystemExit(f"[{tissue}] 两个 h5ad 都缺少 obs['{SAMPLE_COL}']")
        cobs = counts.obs[SAMPLE_COL].astype(str).to_numpy()
        sample = np.array([cobs[pos_count[n]] for n in common], dtype=object)
    else:
        sample = np.array([str(s) for s in sample_src], dtype=object)
    print(f"[{tissue}] 细胞交集 {len(common)}/{len(count_names)}"
          f"(注释源 {len(ann_names)});counts 源 {counts_path}")

    var_names = [str(x) for x in counts.var_names]
    if "gene_type" in counts.var.columns:
        gene_type = counts.var["gene_type"].astype(str).to_numpy()
    elif raw_gene_type is not None:
        unmapped = sum(1 for v in var_names if v not in raw_gene_type.index)
        gene_type = np.array([str(raw_gene_type.get(v, "gene")) for v in var_names])
        print(f"[{tissue}] counts var 无 gene_type,由注释源 raw.var 映射;"
              f"未映射 {unmapped} 个按 gene 处理")
    else:
        raise SystemExit(f"[{tissue}] 无法确定 gene_type(两个 h5ad 均无该注释)")

    # 面板分数 = 整数 counts 现算 log1p(CP10k)
    total = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
    total = np.where(total > 0, total, 1.0)
    ln = X.copy()
    scale = 1e4 / total
    ln.data = np.log1p(ln.data * np.repeat(scale, np.diff(ln.indptr)).astype(np.float32))
    pos = {v: i for i, v in enumerate(var_names)}
    gene_cols = np.where(gene_type != "TE")[0]
    depth = np.asarray(X[:, gene_cols].sum(axis=1)).ravel().astype(np.float64)
    te_names = [var_names[i] for i in np.where(gene_type == "TE")[0]]

    scores, n_genes = {}, {}
    for name, genes in panels.items():
        present = [g for g in genes if g in pos]
        missing = [g for g in genes if g not in pos]
        if missing:
            print(f"[{tissue}] panel {name}: 矩阵缺失 {len(missing)} 个基因 {missing}")
        if present:
            scores[name] = np.asarray(ln[:, [pos[g] for g in present]].todense()).mean(axis=1)
        else:
            scores[name] = np.full(X.shape[0], np.nan)
            print(f"[{tissue}] panel {name}: 无面板基因在矩阵中,分数为 NaN")
        n_genes[name] = len(present)

    return {"tissue": tissue, "counts": X, "ln": ln, "depth": depth, "ct": ct,
            "sample": sample, "pos": pos, "var_names": var_names, "gene_type": gene_type,
            "gene_cols": gene_cols, "te_names": te_names, "scores": scores,
            "n_genes": n_genes}


def map_focus(requested, actual):
    """把请求的焦点细胞类型映射到实际 obs 取值(源 core9_sasp_coupling.map_focus 口径)。"""
    mapping = {}
    for want in requested:
        if want in actual:
            mapping[want] = want
            continue
        hit = [a for a in actual if a.strip().lower() == want.strip().lower()]
        if not hit:
            hit = [a for a in actual if want.split()[0].lower() in a.lower()]
        mapping[want] = hit[0] if hit else None
    return mapping


def resolve_te_candidates(flag, outdir, available, where):
    """TE 候选:白名单优先;否则取共变表中的名义档显著 TE;共变表缺失/为空时退回全部 TE。"""
    available = list(available)
    if flag is not None:
        hit = [t for t in flag if t in available]
        miss = [t for t in flag if t not in available]
        if miss:
            print(f"[{where}] 白名单中不在矩阵/耦合表的 TE: {miss}")
        return hit, f"白名单({len(hit)}/{len(flag)})"
    path = os.path.join(outdir, "te_panel_covariation.tsv")
    if os.path.exists(path):
        named = pd.read_csv(path, sep="\t")
        if len(named):
            uniq = list(dict.fromkeys(named["te"].astype(str)))
            hit = [t for t in uniq if t in available]
            if hit:
                return hit, f"共变表名义档 TE({len(hit)})"
            print(f"[{where}] 共变表名义档 TE 均不在矩阵/耦合表,退回全部 TE")
    print(f"[{where}] 未取到共变表名义档 TE,退回全部 TE(共变表 {path} 缺失或为空)")
    return available, f"全部 TE({len(available)})"


def gmt_gene_universe(gmt_paths):
    """GMT 基因全集(兼容制表/空格分隔的基因字段)。"""
    genes = set()
    for f in gmt_paths:
        with open(f) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > 2:
                    for field in parts[2:]:
                        genes.update(field.split())
    return genes


def rank_universe(ctx, gmt_paths):
    """排序表基因全集:给了 GMT 取 GMT∩矩阵,否则取全部基因行。"""
    if gmt_paths:
        gset = gmt_gene_universe(gmt_paths)
        ggenes = sorted(g for g in gset if g in ctx["pos"])
        src = f"gmt∩矩阵({len(ggenes)})"
    else:
        ggenes = sorted(ctx["var_names"][i] for i in ctx["gene_cols"])
        src = f"全部基因行({len(ggenes)})"
    return ggenes, src


def write_rank_table(ctx, ggenes, mask, y_raw, path):
    """逐基因 Spearman rho(基因 log1p-CP10k, y)排序表(源 candidate_te_singlecell)。"""
    if not ggenes:
        print(f"[rank] 基因全集为空,跳过 {os.path.basename(path)}")
        return False
    n = int(mask.sum())
    gcols = [ctx["pos"][g] for g in ggenes]
    Xsp = ctx["ln"][mask][:, gcols]
    y = rankdata(y_raw[mask]).astype(np.float64)
    yc = y - y.mean()
    rho = np.empty(len(ggenes))
    pval = np.empty(len(ggenes))
    for i in range(0, len(ggenes), RANK_STEP):
        Xc = np.asarray(Xsp[:, i:i + RANK_STEP].todense())
        R = rankdata(Xc, axis=0)
        R -= R.mean(axis=0)
        r_, p_ = spear_cols(R, yc, n)
        rho[i:i + RANK_STEP], pval[i:i + RANK_STEP] = r_, p_
    rnk = pd.DataFrame({"gene": ggenes, "rho": rho, "pval": pval})
    rnk.sort_values("rho", ascending=False).to_csv(path, sep="\t", index=False)
    return True


def rank_file_stem(tissue, te, cell_type):
    return (tissue + "__" + te + "__" + cell_type).replace("/", "_").replace(" ", "-")


def depth_file_stem(tissue, cell_type):
    return (tissue + "__" + cell_type).replace("/", "_").replace(" ", "-")


# ===================== coupling =====================
COUPLE_COLS = ["tissue", "cell_type", "scope", "te", "panel", "n_cells", "n_panel_genes",
               "te_detection_frac", "rho_te_panel", "p_te_panel", "rho_depth_panel",
               "p_depth_panel", "note", "delta"]


def run_coupling(args, panels):
    counts_map = load_json_map(args.h5ad_counts_json, "h5ad-counts-json")
    annot_map = load_json_map(args.h5ad_annot_json, "h5ad-annot-json")
    focus = load_json_map(args.focus_cell_types_json, "focus-cell-types-json")
    if set(counts_map) != set(annot_map):
        raise SystemExit("--h5ad-counts-json 与 --h5ad-annot-json 的组织键必须一致: "
                         f"{sorted(counts_map)} vs {sorted(annot_map)}")
    os.makedirs(args.outdir, exist_ok=True)
    rank_dir = os.path.join(args.outdir, "gsea_ranks")
    os.makedirs(rank_dir, exist_ok=True)
    depth_dir = os.path.join(args.outdir, "gsea_ranks_depth")
    if args.depth_control:
        os.makedirs(depth_dir, exist_ok=True)

    rows = []
    n_tables = 0
    for tissue, cpath in counts_map.items():
        ctx = load_tissue_context(tissue, cpath, annot_map[tissue], panels)
        cands, how = resolve_te_candidates(args.te_candidates, args.outdir, ctx["te_names"],
                                           f"coupling/{tissue}")
        print(f"[te_senescence:coupling/{tissue}] TE 候选来源: {how}")
        te_um = {}
        for te in cands:
            te_um[te] = np.asarray(ctx["counts"][:, ctx["pos"][te]].todense()).ravel()
        ct, sample = ctx["ct"], ctx["sample"]
        actual = sorted(set(ct))
        requested = focus.get(tissue) or actual
        mapping = map_focus(requested, actual)
        unmapped = [w for w, g in mapping.items() if not g]
        if unmapped:
            print(f"[{tissue}] 焦点细胞类型未匹配到 obs 取值: {unmapped}")
        keep = sorted({g for g in mapping.values() if g})
        if not keep:
            print(f"[{tissue}] 无可用焦点细胞类型,跳过")
            continue
        ggenes, gsrc = rank_universe(ctx, args.gmts)
        print(f"[{tissue}] 排序表基因全集: {gsrc}")
        scopes_all = sorted(set(sample))
        for cname in keep:
            m = ct == cname
            n = int(m.sum())
            if n == 0:
                continue
            scopes = [(s, m & (sample == s)) for s in scopes_all]
            scopes.append((POOLED, m))
            for te, x in te_um.items():
                for scope, sel in scopes:
                    ns = int(sel.sum())
                    if ns == 0:
                        continue
                    for name in panels:
                        r1, p1, w1 = spear(x[sel], ctx["scores"][name][sel])
                        r2, p2, w2 = spear(ctx["depth"][sel], ctx["scores"][name][sel])
                        delta = (r1 - r2) if (r1 is not None and r2 is not None) else None
                        rows.append({
                            "tissue": tissue, "cell_type": cname, "scope": scope,
                            "te": te, "panel": name, "n_cells": ns,
                            "n_panel_genes": ctx["n_genes"][name],
                            "te_detection_frac": float((x[sel] > 0).mean()),
                            "rho_te_panel": r1, "p_te_panel": p1,
                            "rho_depth_panel": r2, "p_depth_panel": p2,
                            "note": w1 or w2 or "", "delta": delta,
                        })
                det = float((x[m] > 0).mean())
                if det >= MIN_DET and n >= MIN_N:
                    fn = rank_file_stem(tissue, te, cname)
                    if write_rank_table(ctx, ggenes, m, x, f"{rank_dir}/{fn}.rnk.tsv"):
                        n_tables += 1
                        print(f"[{tissue}] 排序表 {fn} n={n} det={det:.2f} genes={len(ggenes)}")
        if args.depth_control:
            for cname in keep:
                m = ct == cname
                n = int(m.sum())
                if n < MIN_N:
                    continue
                fn = depth_file_stem(tissue, cname)
                if write_rank_table(ctx, ggenes, m, ctx["depth"],
                                    f"{depth_dir}/{fn}.rnk.tsv"):
                    n_tables += 1
                    print(f"[{tissue}] 深度排序表 {fn} n={n} genes={len(ggenes)}")
        del ctx

    out = pd.DataFrame(rows, columns=COUPLE_COLS)
    out_path = os.path.join(args.outdir, "te_panel_coupling.tsv")
    out.to_csv(out_path, sep="\t", index=False)
    n_scope = out[["tissue", "cell_type", "scope"]].drop_duplicates().shape[0] if len(out) else 0
    print(f"[te_senescence:coupling] {out_path} rows={len(out)} scope 组={n_scope} "
          f"排序表={n_tables}(门槛 det>={MIN_DET}, n>={MIN_N})")
    if not args.depth_control:
        print("[te_senescence:coupling] --depth-control 未开启,不产 gsea_ranks_depth/")
    print("[te_senescence:coupling] 完成")


# ===================== gsea =====================
GSEA_COLS = ["te", "tissue", "cell_type", "collection", "term", "es", "nes", "pval", "fdr",
             "gene_size", "lead_genes"]


def write_manifest(path, lines):
    with open(path, "w") as fh:
        for k, v in lines:
            fh.write(f"{k}\t{v}\n")


def _prerank_one(rnk_path, gmts, min_set_size, max_set_size, permutation_num, seed):
    import gseapy as gp
    rnk = pd.read_csv(rnk_path, sep="\t")[["gene", "rho"]].rename(columns={"rho": "score"})
    rnk = rnk.sort_values("score", ascending=False)
    try:
        res = gp.prerank(rnk=rnk, gene_sets=gmts, min_size=min_set_size, max_size=max_set_size,
                         permutation_num=permutation_num, seed=seed, no_plot=True,
                         outdir=None, threads=GSEA_THREADS, verbose=False).res2d
    except LookupError as e:
        raise SystemExit(f"gseapy 无基因集通过过滤(min_set_size={min_set_size}): {e}\n"
                         f"检查 GMT 是否制表符分隔基因、基因符号是否与排序表一致")
    res = res.rename(columns={c: c.lower().replace(" ", "_").replace("-", "_")
                              for c in res.columns})
    return res


def run_gsea(args, panels):
    counts_map = load_json_map(args.h5ad_counts_json, "h5ad-counts-json")
    annot_map = load_json_map(args.h5ad_annot_json, "h5ad-annot-json")
    focus = load_json_map(args.focus_cell_types_json, "focus-cell-types-json")
    if set(counts_map) != set(annot_map):
        raise SystemExit("--h5ad-counts-json 与 --h5ad-annot-json 的组织键必须一致")
    os.makedirs(args.outdir, exist_ok=True)
    manifest_path = os.path.join(args.outdir, "te_gsea_manifest.tsv")
    gmts = list(args.gmts) if args.gmts else []

    if not gmts:
        write_manifest(manifest_path, [
            ("note", "gmts 未配置:GSEA 层跳过,te_gsea.tsv / depth_control_gsea.tsv 不产出")])
        print(f"[te_senescence:gsea] {manifest_path}(gmts 为空,仅一行说明)")
        return

    coupling = pd.read_csv(args.coupling_tsv, sep="\t")
    if not len(coupling):
        raise SystemExit(f"耦合表为空,无法选行: {args.coupling_tsv}")
    # 选行:pooled 作用域 × 面板一致 × TE 候选 × 焦点细胞类型
    sel = coupling[coupling["scope"] == POOLED]
    panel_keys = set(panels)
    if panel_keys:
        in_panels = sel[sel["panel"].isin(panel_keys)]
        if not len(in_panels):
            raise SystemExit(f"耦合表面板 {sorted(set(sel['panel']))} 与 --panels-json "
                             f"{sorted(panel_keys)} 不一致,无行可选")
        sel = in_panels
    cands, how = resolve_te_candidates(args.te_candidates, args.outdir,
                                       sorted(set(sel["te"].astype(str))), "gsea")
    print(f"[te_senescence:gsea] TE 候选来源: {how}")
    sel = sel[sel["te"].isin(cands)]
    keep_rows = []
    for _, r in sel.iterrows():
        requested = focus.get(r["tissue"])
        if requested:
            mapping = map_focus(requested, sorted(set(coupling[coupling["tissue"] == r["tissue"]]
                                                      ["cell_type"].astype(str))))
            if r["cell_type"] not in {g for g in mapping.values() if g}:
                continue
        keep_rows.append(r)
    sel = pd.DataFrame(keep_rows) if keep_rows else sel.iloc[0:0]
    units = list(dict.fromkeys(zip(sel["te"].astype(str), sel["cell_type"].astype(str),
                                   sel["tissue"].astype(str))))
    depth_cts = list(dict.fromkeys((ct, ti) for _, ct, ti in units))
    print(f"[te_senescence:gsea] 选行 TE×细胞类型={len(units)},深度对照单元={len(depth_cts)}")

    rank_dir = os.path.join(args.outdir, "gsea_ranks")
    depth_dir = os.path.join(args.outdir, "gsea_ranks_depth")
    # 缺失的排序表按 h5ad 现算(scanpy 依赖步骤;已有表则不触碰 h5ad)
    need_te = [(te, ct, ti) for te, ct, ti in units
               if not os.path.exists(os.path.join(rank_dir, rank_file_stem(ti, te, ct) + ".rnk.tsv"))]
    need_depth = [(ct, ti) for ct, ti in depth_cts if args.depth_control and
                  not os.path.exists(os.path.join(depth_dir, depth_file_stem(ti, ct) + ".rnk.tsv"))]
    if need_te or need_depth:
        by_tissue = {}
        for te, ct, ti in need_te:
            by_tissue.setdefault(ti, {"te": [], "depth": []})["te"].append((te, ct))
        for ct, ti in need_depth:
            by_tissue.setdefault(ti, {"te": [], "depth": []})["depth"].append(ct)
        for ti, job in by_tissue.items():
            if ti not in counts_map:
                raise SystemExit(f"排序表缺失且组织 {ti} 不在 --h5ad-counts-json 中")
            print(f"[te_senescence:gsea/{ti}] 排序表缺失 {len(job['te'])} 个 TE 单元、"
                  f"{len(job['depth'])} 个深度单元,按 h5ad 现算")
            ctx = load_tissue_context(ti, counts_map[ti], annot_map[ti], panels)
            ggenes, _ = rank_universe(ctx, gmts)
            actual = sorted(set(ctx["ct"]))
            for te, ct in job["te"]:
                if te not in ctx["pos"]:
                    print(f"[{ti}] TE {te} 不在矩阵,跳过")
                    continue
                m = ctx["ct"] == ct
                n = int(m.sum())
                x = np.asarray(ctx["counts"][:, ctx["pos"][te]].todense()).ravel()
                det = float((x[m] > 0).mean()) if n else 0.0
                if det < MIN_DET or n < MIN_N:
                    print(f"[{ti}] {te}@{ct} 未过排序门槛(det={det:.2f}, n={n}),跳过")
                    continue
                write_rank_table(ctx, ggenes, m, x,
                                 os.path.join(rank_dir, rank_file_stem(ti, te, ct) + ".rnk.tsv"))
            if args.depth_control:
                for ct in job["depth"]:
                    m = ctx["ct"] == ct
                    n = int(m.sum())
                    if n < MIN_N:
                        print(f"[{ti}] 深度表 {ct} n={n}<{MIN_N},跳过")
                        continue
                    write_rank_table(ctx, ggenes, m, ctx["depth"],
                                     os.path.join(depth_dir, depth_file_stem(ti, ct) + ".rnk.tsv"))
            del ctx
    else:
        print("[te_senescence:gsea] 排序表齐全,不触碰 h5ad(scanpy 非必需)")

    rows = []
    for te, ct, ti in units:
        rnk_path = os.path.join(rank_dir, rank_file_stem(ti, te, ct) + ".rnk.tsv")
        if not os.path.exists(rnk_path):
            print(f"[te_senescence:gsea] 缺排序表 {os.path.basename(rnk_path)},跳过")
            continue
        res = _prerank_one(rnk_path, gmts, args.min_set_size, args.max_set_size,
                           args.permutation_num, args.seed)
        for _, r in res.iterrows():
            rows.append({
                "te": te, "tissue": ti, "cell_type": ct,
                "collection": r.get("gene_set", ""), "term": r.get("term", ""),
                "es": r.get("es"), "nes": r.get("nes"),
                "pval": r.get("nom_p_val"), "fdr": r.get("fdr_q_val"),
                "gene_size": r.get("gene_size"), "lead_genes": r.get("lead_genes", ""),
            })
        print(f"[te_senescence:gsea] {rank_file_stem(ti, te, ct)}: {len(res)} sets")
    out = pd.DataFrame(rows, columns=GSEA_COLS)
    out_path = os.path.join(args.outdir, "te_gsea.tsv")
    out.to_csv(out_path, sep="\t", index=False)
    print(f"[te_senescence:gsea] {out_path} rows={len(out)}")

    depth_rows = []
    if args.depth_control:
        for ct, ti in depth_cts:
            rnk_path = os.path.join(depth_dir, depth_file_stem(ti, ct) + ".rnk.tsv")
            if not os.path.exists(rnk_path):
                print(f"[te_senescence:gsea] 缺深度排序表 {os.path.basename(rnk_path)},跳过")
                continue
            res = _prerank_one(rnk_path, gmts, args.min_set_size, args.max_set_size,
                               args.permutation_num, args.seed)
            for _, r in res.iterrows():
                depth_rows.append({
                    "te": "DEPTH_CONTROL", "tissue": ti, "cell_type": ct,
                    "collection": r.get("gene_set", ""), "term": r.get("term", ""),
                    "es": r.get("es"), "nes": r.get("nes"),
                    "pval": r.get("nom_p_val"), "fdr": r.get("fdr_q_val"),
                    "gene_size": r.get("gene_size"), "lead_genes": r.get("lead_genes", ""),
                })
            print(f"[te_senescence:gsea] depth {depth_file_stem(ti, ct)}: {len(res)} sets")
    depth_path = os.path.join(args.outdir, "depth_control_gsea.tsv")
    pd.DataFrame(depth_rows, columns=GSEA_COLS).to_csv(depth_path, sep="\t", index=False)
    print(f"[te_senescence:gsea] {depth_path} rows={len(depth_rows)}")

    lines = [
        ("note", "gmts 已配置:产出 te_gsea.tsv 与 depth_control_gsea.tsv"),
        ("outdir", args.outdir),
        ("coupling_tsv", args.coupling_tsv),
        ("rank_dir", rank_dir),
        ("depth_rank_dir", depth_dir if args.depth_control else "未启用(--depth-control 未开启)"),
        ("te_candidate_source", how),
        ("n_units", str(len(units))),
        ("permutation_num", str(args.permutation_num)),
        ("min_set_size", str(args.min_set_size)),
        ("max_set_size", str(args.max_set_size)),
        ("seed", str(args.seed)),
        ("te_gsea_rows", str(len(out))),
        ("depth_control_gsea_rows", str(len(depth_rows)) if args.depth_control else "0"),
    ]
    for g in gmts:
        lines.append(("gmt", g))
    write_manifest(manifest_path, lines)
    print(f"[te_senescence:gsea] {manifest_path} 行数={len(lines)}")
    print("[te_senescence:gsea] 完成")


# ===================== figures:墨迹级自检 =====================
def _as_named_pairs(named_artists):
    if isinstance(named_artists, dict):
        return list(named_artists.items())
    return [(lbl, a) for lbl, a in named_artists]


def _buffer(fig):
    return np.asarray(fig.canvas.buffer_rgba())


def collect_text_artists(fig):
    """收集图内全部可见文本叶子(刻度、轴标签、轴内文字、图例、图级文字)。"""
    from matplotlib.legend import Legend
    named = []
    for ax in fig.axes:
        if isinstance(ax, Legend):
            continue
        for i, t in enumerate(ax.texts):
            if t.get_visible() and str(t.get_text()).strip():
                named.append((f"axtext[{i}]", t))
        for axis in (ax.xaxis, ax.yaxis):
            lbl = axis.label
            if lbl.get_visible() and str(lbl.get_text()).strip():
                named.append((f"{axis.axis_name}.label", lbl))
            lo, hi = sorted(ax.get_xlim() if axis is ax.xaxis else ax.get_ylim())
            for i, t in enumerate(axis.get_ticklabels()):
                if not (t.get_visible() and str(t.get_text()).strip()):
                    continue
                pos = t.get_position()
                v = pos[0] if axis is ax.xaxis else pos[1]
                if not (lo - 1e-9 <= v <= hi + 1e-9):   # 视窗外刻度不绘制,不入自检
                    continue
                named.append((f"{axis.axis_name}.tick[{i}]", t))
        leg = ax.get_legend()
        if leg is not None:
            for i, t in enumerate(leg.get_texts()):
                if t.get_visible() and str(t.get_text()).strip():
                    named.append((f"legend[{i}]", t))
    for i, t in enumerate(fig.texts):
        if t.get_visible() and str(t.get_text()).strip():
            named.append((f"figtext[{i}]", t))
    for li, leg in enumerate(fig.legends):
        for i, t in enumerate(leg.get_texts()):
            if t.get_visible() and str(t.get_text()).strip():
                named.append((f"figlegend[{li}][{i}]", t))
    return named


def _ink_mask(fig, artist, baseline):
    """单独显形一个文本(其余保持 alpha=0)渲染,返回其墨迹掩码裁剪 (oy, ox, crop)。"""
    artist.set_alpha(1.0)
    fig.canvas.draw()
    buf = _buffer(fig)
    artist.set_alpha(0.0)
    diff = np.any(buf != baseline, axis=-1)
    if not diff.any():
        raise AssertionError(
            f"[figures] 文本 {artist.get_text()!r} 隔离渲染无墨迹:静音机制失效或文字与背景同色")
    ys, xs = np.where(diff)
    oy, ox = int(ys.min()), int(xs.min())
    return oy, ox, diff[oy:ys.max() + 1, ox:xs.max() + 1]


def _mask_overlaps(m1, m2):
    _, oy1, ox1, c1 = m1
    _, oy2, ox2, c2 = m2
    if oy1 + c1.shape[0] <= oy2 or oy2 + c2.shape[0] <= oy1:
        return False
    if ox1 + c1.shape[1] <= ox2 or ox2 + c2.shape[1] <= ox1:
        return False
    oy0, ox0 = max(oy1, oy2), max(ox1, ox2)
    oyE = min(oy1 + c1.shape[0], oy2 + c2.shape[0])
    oxE = min(ox1 + c1.shape[1], ox2 + c2.shape[1])
    s1 = c1[oy0 - oy1:oyE - oy1, ox0 - ox1:oxE - ox1]
    s2 = c2[oy0 - oy2:oyE - oy2, ox0 - ox2:oxE - ox2]
    return bool(np.any(s1 & s2))


def _touches_canvas_edge(m, shape):
    _, oy, ox, c = m
    H, W = shape[0], shape[1]
    return oy == 0 or ox == 0 or oy + c.shape[0] >= H or ox + c.shape[1] >= W


def _mute(named):
    saved = []
    for _, a in named:
        saved.append(a.get_alpha())
        a.set_alpha(0.0)
    return saved


def _unmute(named, saved):
    for (_, a), al in zip(named, saved):
        a.set_alpha(1.0 if al is None else al)


def _window_box_px(a, fig, shape, m):
    """文本预过滤框(像素坐标,行向下):窗口 bbox(显示坐标,四边膨胀 2px)换算到
    像素坐标后与实际墨迹 bbox 取并集,保证是墨迹的超集(不漏检)。"""
    try:
        bb = a.get_window_extent(renderer=fig.canvas.get_renderer())
    except Exception:
        bb = a.get_window_extent()
    H = shape[0]
    wx0, wy0, wx1, wy1 = bb.x0 - 2.0, H - (bb.y1 + 2.0), bb.x1 + 2.0, H - (bb.y0 - 2.0)
    _, oy, ox, c = m
    return (min(wx0, ox), min(wy0, oy),
            max(wx1, ox + c.shape[1]), max(wy1, oy + c.shape[0]))


def assert_no_text_overlaps(fig, named_artists):
    """墨迹级自检:逐叶子文本静音(alpha=0,不隐藏父级 Axes)隔离渲染取墨迹掩码,
    每位艺术家只渲染一次(共 n 次渲染);两两比对先用窗口 bbox(膨胀 2px)预过滤,
    bbox 不相交的文本对直接跳过墨迹比对,相交的才做数组级掩码与运算。
    任两掩码相交或掩码触画布边即抛错(不出图)。"""
    items = [(lbl, a) for lbl, a in _as_named_pairs(named_artists)
             if a.get_visible() and str(a.get_text()).strip()]
    if not items:
        raise AssertionError("[figures] named_artists 为空,无法自检")
    saved = _mute(items)
    fig.canvas.draw()
    baseline = _buffer(fig).copy()
    masks, boxes = [], []
    for lbl, a in items:
        m = (lbl,) + _ink_mask(fig, a, baseline)     # 每位艺术家只渲染这一次
        if _touches_canvas_edge(m, baseline.shape):
            raise AssertionError(f"[figures] 文本触画布边: {lbl}'{a.get_text()[:40]}'")
        masks.append(m)
        boxes.append(_window_box_px(a, fig, baseline.shape, m))
    checked = 0
    for i in range(len(masks)):
        xi0, yi0, xi1, yi1 = boxes[i]
        for j in range(i + 1, len(masks)):
            xj0, yj0, xj1, yj1 = boxes[j]
            if xi1 <= xj0 or xj1 <= xi0 or yi1 <= yj0 or yj1 <= yi0:
                continue                      # 窗口 bbox 不相交:跳过墨迹比对
            checked += 1
            if _mask_overlaps(masks[i], masks[j]):
                li, ai = items[i]
                lj, aj = items[j]
                raise AssertionError(
                    f"[figures] 文本墨迹重叠: {li}'{ai.get_text()[:30]}' × "
                    f"{lj}'{aj.get_text()[:30]}'")
    _unmute(items, saved)
    fig.canvas.draw()
    return len(masks), checked


def greedy_place(fig, static_named, jobs):
    """贪心避让:逐标注按阶梯位移找首个不与已放墨迹/画布边冲突的位置;
    阶梯用尽即弃该标注(不可见)并计数。jobs=[(name, artist, anchor, ladder)]。"""
    named = list(static_named) + [(n, a) for n, a, _, _ in jobs]
    saved = _mute(named)
    fig.canvas.draw()
    baseline = _buffer(fig).copy()
    placed = [(lbl,) + _ink_mask(fig, a, baseline) for lbl, a in static_named]
    dropped = []
    for name, artist, anchor, ladder in jobs:
        chosen = None
        for dx, dy in ladder:
            artist.set_position((anchor[0] + dx, anchor[1] + dy))
            m = (name,) + _ink_mask(fig, artist, baseline)
            if _touches_canvas_edge(m, baseline.shape):
                continue
            if any(_mask_overlaps(m, p) for p in placed):
                continue
            chosen = m
            break
        if chosen is None:
            dropped.append(name)
            artist.set_visible(False)
        else:
            placed.append(chosen)
    _unmute(named, saved)
    fig.canvas.draw()
    return dropped


def _text_size_in(fig, s, fontsize):
    from matplotlib.font_manager import FontProperties
    rend = fig.canvas.get_renderer()
    fp = FontProperties(size=fontsize)
    w, h, d = rend.get_text_width_height_descent(s, fp, ismath=False)
    return w / fig.dpi, h / fig.dpi, d / fig.dpi


def _max_width_in(fig, lines, fontsize):
    return max(_text_size_in(fig, ln, fontsize)[0] for ln in lines)


def _verdict_of(family, aging_up, capable):
    if capable is None:
        capable = []
    is_capable = family is not None and family in capable
    if is_capable and aging_up >= 1:
        return "green"
    if is_capable:
        return "yellow"
    if aging_up >= 1:
        return "orange"
    return "gray"


def build_criteria_records(cov, coupling, gene_family, gene_copies, capable):
    """判据表数据:每 TE 一行(family / strict 衰老上调对比数 / co-up·co-down /
    copies≥6kb / verdict),共变表为准绳,耦合表供选行与选面板。"""
    dedup = cov.drop_duplicates(["te", "tissue", "comparison", "cell_type"])
    aging = dedup[dedup["comparison"].str.contains(AGING_TAG)]
    aging_strict = aging[aging["te_strict"]]
    aging_up_keys, aging_up_n, aging_dn_n = {}, {}, {}
    up_rows = aging_strict[aging_strict["te_log2FC"] > 0]
    for te, g in up_rows.groupby("te"):
        aging_up_keys[te] = set(zip(g["tissue"], g["cell_type"]))
    for te, g in aging_strict.groupby("te"):
        aging_up_n[te] = int(g["te_log2FC"].gt(0).groupby(g["comparison"]).any().sum())
        aging_dn_n[te] = int(g["te_log2FC"].lt(0).groupby(g["comparison"]).any().sum())

    te_order = list(dict.fromkeys(cov["te"].astype(str)))
    pool = coupling[coupling["scope"] == POOLED] if len(coupling) else coupling
    # 每 TE 的 (co_up, co_dn):按 TE×面板先算 maj2 规则计数
    co_counts = {}
    for (te, panel), g in cov.groupby(["te", "panel"]):
        gg = g.drop_duplicates(["tissue", "comparison", "cell_type"])
        up = int(((gg["te_log2FC"] > 0) & (gg["n_up"] >= MAJORITY_MIN)
                  & (gg["n_up"] > gg["n_dn"])).sum())
        dn = int(((gg["te_log2FC"] < 0) & (gg["n_dn"] >= MAJORITY_MIN)
                  & (gg["n_dn"] > gg["n_up"])).sum())
        co_counts[(te, panel)] = (up, dn)

    records, skipped = [], []
    for te in te_order:
        cand = pool[pool["te"] == te] if len(pool) else pool
        sel_panel = None
        if len(cand):
            keys = aging_up_keys.get(te)
            sub = cand
            if keys:
                hit = cand[[(t, c) in keys for t, c in zip(cand["tissue"], cand["cell_type"])]]
                if len(hit):          # 衰老上调细胞类型不在耦合表时回退全部候选行
                    sub = hit
            sel = sub.sort_values("rho_te_panel", ascending=False, na_position="last").iloc[0]
            sel_panel = str(sel["panel"])
        if sel_panel is None:
            # 无耦合行时退回该 TE 共变计数最大的面板(操作化选择,记入 diag_readme)
            panels_here = [p for (t, p) in co_counts if t == te]
            if panels_here:
                sel_panel = max(panels_here,
                                key=lambda p: sum(co_counts[(te, p)]))
        co_up, co_dn = co_counts.get((te, sel_panel), (0, 0)) if sel_panel else (0, 0)
        family = gene_family.get(te)
        records.append({
            "te": te,
            "family": family if family else "NA",
            "aging_up": int(aging_up_n.get(te, 0)),
            "aging_dn": int(aging_dn_n.get(te, 0)),
            "co_up": co_up, "co_dn": co_dn,
            "copies": int(gene_copies.get(te, 0)) if gene_family.get(te) else None,
            "sel_panel": sel_panel,
            "verdict": _verdict_of(family, int(aging_up_n.get(te, 0)), capable),
        })
        if sel_panel is None:
            skipped.append(f"{te}: 无面板可算 co-up/co-down")
    return records, skipped, aging_up_keys


def build_criteria_figure(records, outdir, formats, dpi):
    """判据表图:行=TE,列=family / up with aging(strict) / same-cell co-up·co-down /
    copies≥6kb / verdict;显式留白 + 墨迹级自检。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    if not records:
        raise SystemExit("[figures] 共变表无 TE 行,判据表图无内容")
    n = len(records)
    headers = ["family", "up with aging\n(strict)", "same-cell co-up /\nco-down",
               "copies >= 6 kb", "verdict"]
    fs_h, fs_cell, fs_verdict, fs_te = 7.5, 8.5, 7.0, 9.0
    pad = 0.10
    verdict_keys = list(dict.fromkeys(r["verdict"] for r in records))
    verdict_keys = [k for k in VERDICT_ORDER if k in verdict_keys]

    probe = plt.figure(figsize=(4, 3), dpi=dpi)
    col_w = []
    for j, head in enumerate(headers):
        lines = head.split("\n")
        if j == 4:
            cells = [VERDICT_STYLE[r["verdict"]][0] for r in records]
        elif j == 0:
            cells = [r["family"] for r in records]
        elif j == 1:
            cells = [str(r["aging_up"]) for r in records]
        elif j == 2:
            cells = [f"{r['co_up']} / {r['co_dn']}" for r in records]
        else:
            cells = ["NA" if r["copies"] is None else str(r["copies"]) for r in records]
        w = _max_width_in(probe, lines, fs_h)
        for c in cells:
            w = max(w, _max_width_in(probe, str(c).split("\n"), fs_cell))
        col_w.append(w + 2 * pad + 0.06)
    te_w = _max_width_in(probe, [r["te"] for r in records], fs_te)
    legend_lines = [VERDICT_STYLE[k][0].replace("\n", " ") for k in verdict_keys]
    leg_w = _max_width_in(probe, legend_lines, 7.5) + 0.35
    plt.close(probe)

    row_h = max(0.42, max(len(VERDICT_STYLE[r["verdict"]][0].split("\n"))
                          for r in records) * 0.16 + 0.18)
    left = te_w + 0.30
    right = 0.30
    axes_w = float(sum(col_w))
    axes_h = (n + 0.95) * row_h
    top, bottom = 0.30, 0.25
    n_leg_rows = int(np.ceil(len(verdict_keys) / 2))
    legend_band = n_leg_rows * 0.24 + 0.20 if verdict_keys else 0.10
    legend_w = (min(2, max(len(verdict_keys), 1)) * (leg_w + 0.10)) if verdict_keys else 0.0
    fig_w = max(left + axes_w + right, left + legend_w + right)
    fig_h = top + axes_h + legend_band + bottom

    fig = plt.figure(figsize=(fig_w, fig_h), dpi=dpi)
    ax = fig.add_axes([left / fig_w, (bottom + legend_band) / fig_h,
                       axes_w / fig_w, axes_h / fig_h])
    ax.set_xlim(0, 1)
    ax.set_ylim(n - 0.5, -1.45)
    ax.tick_params(length=0, pad=6)
    ax.set_xticks([])
    for s in ax.spines.values():
        s.set_visible(False)

    starts = np.cumsum([0.0] + col_w[:-1]) / axes_w
    widths = [w / axes_w for w in col_w]
    for j, head in enumerate(headers):
        ax.text(starts[j] + widths[j] / 2, -1.05, head, ha="center", va="center", fontsize=fs_h)
        ax.plot([starts[j], starts[j]], [-0.55, n - 0.5], color="0.8", lw=0.7, zorder=1)
    ax.plot([1, 1], [-0.55, n - 0.5], color="0.8", lw=0.7, zorder=1)
    ax.plot([0, 1], [-0.55, -0.55], color="0.5", lw=0.9, zorder=1)

    for i, r in enumerate(records):
        vals = [r["family"], str(r["aging_up"]), f"{r['co_up']} / {r['co_dn']}",
                "NA" if r["copies"] is None else str(r["copies"])]
        for j, v in enumerate(vals):
            ax.text(starts[j] + widths[j] / 2, i, v, ha="center", va="center",
                    fontsize=fs_cell, zorder=3)
        x0, w = starts[4], widths[4]
        ax.add_patch(Rectangle((x0 + 0.004, i - 0.42), w - 0.008, 0.84,
                               facecolor=VERDICT_STYLE[r["verdict"]][1],
                               edgecolor="0.7", linewidth=0.6, zorder=2))
        ax.text(x0 + w / 2, i, VERDICT_STYLE[r["verdict"]][0], ha="center", va="center",
                fontsize=fs_verdict, zorder=3)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r["te"] for r in records], fontsize=fs_te)

    if verdict_keys:
        handles = [Rectangle((0, 0), 1, 1, facecolor=VERDICT_STYLE[k][1],
                             edgecolor="0.7", linewidth=0.6) for k in verdict_keys]
        labels = [VERDICT_STYLE[k][0].replace("\n", " ") for k in verdict_keys]
        fig.legend(handles, labels, loc="upper left",
                   bbox_to_anchor=(left / fig_w, (bottom + legend_band - 0.04) / fig_h),
                   ncol=2, frameon=False, fontsize=7.5, handlelength=1.2,
                   handleheight=1.0, columnspacing=1.0, labelspacing=0.4)

    named = collect_text_artists(fig)
    assert_no_text_overlaps(fig, named)
    written = []
    for fmt in formats:
        p = os.path.join(outdir, f"fig_te_program_criteria.{fmt}")
        fig.savefig(p, dpi=dpi)
        written.append(p)
    plt.close(fig)
    return written


def build_coupling_figure(records, outdir, formats, dpi):
    """耦合哑铃图:行=TE 的选行细胞类型;黑圆=rho(TE UMI, 面板分数),
    橙方=深度对照 rho,误差线=Fisher-z 95% CI;值标注走贪心避让阶梯。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    rows = [r["dumbbell"] for r in records if r.get("dumbbell")]
    if not rows:
        raise SystemExit("[figures] 无可绘制的耦合行(全部 rho 缺失或无耦合数据)")
    n = len(rows)
    ylabels = [f"{r['te']} @ {r['cell_type']}\n{r['tissue']} · {r['sel_panel']}"
               for r in rows]
    fs_y, fs_val, fs_tick, fs_lab, fs_leg = 7.5, 7.0, 7.0, 9.0, 7.5

    probe = plt.figure(figsize=(4, 3), dpi=dpi)
    y_w = max(_max_width_in(probe, yl.split("\n"), fs_y) for yl in ylabels)
    plt.close(probe)

    row_h = 0.46
    axes_h = n * row_h
    plot_w = 7.0
    left = y_w + 0.30
    right = 0.70
    top = 0.55
    legend_h = 0.58
    xlabel_band = 0.30
    xtick_band = 0.26
    bottom = 0.22
    fig_w = left + plot_w + right
    fig_h = top + axes_h + xtick_band + xlabel_band + legend_h + bottom
    y0 = bottom + legend_h + xlabel_band + xtick_band

    vals = []
    for r in rows:
        vals += [r["rho"], r["depth"]]
        for v in (r["rho"], r["depth"]):
            lo, hi = fisher_ci(v, r["n_cells"])
            vals += [lo, hi]
    vals = [v for v in vals if v is not None and np.isfinite(v)]
    if not vals:
        raise SystemExit("[figures] 耦合 rho 全为缺失,无法定 x 范围")
    span = max(vals) - min(vals)
    pad = 0.08 * span if span > 0 else 0.1
    xmin, xmax = min(min(vals), 0.0) - pad, max(max(vals), 0.0) + pad

    fig = plt.figure(figsize=(fig_w, fig_h), dpi=dpi)
    ax = fig.add_axes([left / fig_w, y0 / fig_h, plot_w / fig_w, axes_h / fig_h])
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xlim(xmin, xmax)
    ax.tick_params(length=0)
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.tick_params(axis="x", labelsize=fs_tick)
    ax.axvline(0, color="0.6", lw=0.8, zorder=1)
    ax.grid(axis="x", color="0.9", lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("0.6")

    labels_jobs = []
    for i, r in enumerate(rows):
        rho, dep = r["rho"], r["depth"]
        for val, color, filled in [(dep, "darkorange", False), (rho, "0.25", True)]:
            lo, hi = fisher_ci(val, r["n_cells"])
            if np.isfinite(lo) and np.isfinite(hi):
                ax.plot([lo, hi], [i, i], color=color, lw=1.0, zorder=2)
            ax.scatter([val], [i], marker="o" if filled else "s", s=52,
                       facecolor=color if filled else "white",
                       edgecolor=color, linewidth=1.2, zorder=5 if filled else 4)
        span_x = xmax - xmin
        ladder_up = [(dx, -(0.30 + 0.14 * k)) for k in range(4)
                     for dx in (0.0, -0.03 * span_x, 0.03 * span_x)]
        ladder_dn = [(dx, +(0.30 + 0.14 * k)) for k in range(4)
                     for dx in (0.0, -0.03 * span_x, 0.03 * span_x)]
        t_rho = ax.text(rho, i, fmt_rho(rho), ha="center", va="bottom",
                        fontsize=fs_val, color="0.25")
        t_dep = ax.text(dep, i, fmt_rho(dep), ha="center", va="top",
                        fontsize=fs_val, color="darkorange")
        labels_jobs.append((f"rho@{r['te']}@{r['cell_type']}", t_rho, (rho, i), ladder_up))
        labels_jobs.append((f"depth@{r['te']}@{r['cell_type']}", t_dep, (dep, i), ladder_dn))

    ax.set_yticks(range(n))
    ax.set_yticklabels(ylabels, fontsize=fs_y)
    fig.text((left + plot_w / 2) / fig_w, (bottom + legend_h + xlabel_band) / fig_h,
             "Spearman rho, pooled cells", ha="center", va="center", fontsize=fs_lab)

    handles = [
        Line2D([], [], marker="o", ls="none", markersize=7, color="0.25",
               markeredgecolor="black", markeredgewidth=0.5),
        Line2D([], [], marker="s", ls="none", markersize=7, color="white",
               markeredgecolor="darkorange", markeredgewidth=1.2),
    ]
    labels = ["rho (TE UMI, panel score)",
              "rho (total gene UMI, panel score) — control for sequencing depth"]
    fig.legend(handles, labels, loc="upper left",
               bbox_to_anchor=(left / fig_w, (bottom + legend_h) / fig_h),
               ncol=1, frameon=False, fontsize=fs_leg, handletextpad=0.6)

    named = collect_text_artists(fig)
    label_ids = {id(a) for _, a, _, _ in labels_jobs}
    static = [(l, a) for l, a in named if id(a) not in label_ids]
    dropped = greedy_place(fig, static, labels_jobs)
    assert_no_text_overlaps(fig, named)
    written = []
    for fmt in formats:
        p = os.path.join(outdir, f"fig_te_coupling.{fmt}")
        fig.savefig(p, dpi=dpi)
        written.append(p)
    plt.close(fig)
    return written, dropped


def write_diag_readme(outdir, args, records, skipped, dropped, fig_written, cov_rows,
                      coupling_rows, capable, max_rows=30, truncated=None,
                      total_records=None):
    """随图口径文档:统计名词定义、操作化选择、布局自检计数、文献依据。"""
    lines = []
    A = lines.append
    A("# TEsenescence 诊断口径(diag_readme)")
    A("")
    A("本文件随 `fig_te_program_criteria.*` / `fig_te_coupling.*` 生成,记录两张图的")
    A("统计名词定义、操作化选择、布局自检计数与文献依据。全部读数为共变/位移口径,")
    A("不作通路激活或因果结论。")
    A("")
    A("## 1. 输入与数据契约")
    A("")
    A("- 伪批量层:`--deg-te-json` / `--deg-gene-json`(组织→csv,列 gene/cell_type/")
    A("  comparison/log2FC/pval_adj);strict 档 = padj < --strict-padj 且")
    A("  |log2FC| >= --strict-lfc,名义档 = padj < --nominal-padj。")
    A("- 单细胞层:双 h5ad 契约。`--h5ad-counts-json` 指向整数 counts(merged h5ad 的 X),")
    A("  `--h5ad-annot-json` 指向注释(auto h5ad 的 obs.cell_type / obs.sample_id);")
    A("  两文件按 obs_names(barcode)交集关联,auto 是 merged 的细胞子集。")
    A("  面板分数 = 从整数 counts 现算 log1p(CP10k) 的面板基因均值;深度对照 =")
    A("  基因行(gene_type != 'TE')counts 之和。不使用 .raw 重建计数。")
    A("- 家族层:`--rmsk-gtf` 现场解析 family_id;copies>=6kb = 该 gene_id 在 GTF 中")
    A(f"  长度 >= {MIN_COPY_LEN} bp 的记录数。")
    A("")
    A("## 2. 统计名词定义")
    A("")
    A("- **共变(te_panel_covariation)**:TE 名义档行(细胞类型×对比)× 面板一行;")
    A("  n_up/n_dn = 同组合内面板名义档基因上/下调计数,med_lfc_nominal/med_lfc_all =")
    A("  显著行/全部受检基因 log2FC 中位数。")
    A("- **机会校准(te_covariation_enrichment)**:TE 上调行与『面板多数同向")
    A(f"  (>={MAJORITY_MIN} 基因且上>下)』组合的重叠 co_up,超几何 p =")
    A("  hypergeom.sf(co_up-1, N, K, n),N/K = 该组织衰老对比的组合总数/同向组合数;")
    A("  q_bh = 跨 TE×面板 BH。衰老对比 = comparison 含 '" + AGING_TAG + "'。")
    A("- **家族层(te_family_covariation)**:同 family_id 成员 log2FC 的 median")
    A(f"  (fam_med_lfc)与面板名义档位移中位数的 Spearman;组合数 < {MIN_FAM_COMBOS} 不算。")
    A("- **耦合(te_panel_coupling)**:rho_te_panel = 单细胞 Spearman(TE UMI, 面板分数);")
    A("  rho_depth_panel = 同细胞 rho(总基因 UMI, 面板分数);delta = 两者之差,")
    A("  delta<=0 即『耦合不超过测序深度本身』;scope=样本内行优先于 pooled_all_samples。")
    A("- **GSEA(te_gsea / depth_control_gsea)**:gseapy prerank,逐基因 Spearman")
    A("  (基因 log1p-CP10k, TE UMI)为排序统计量;深度对照表用总基因 UMI 替代 TE。")
    A("  NES>0 = 与 TE UMI 正相关的基因集位移;两侧都显著的条目按 RNA 含量混杂弃读。")
    A("- **判据列**:up with aging(strict) = 衰老对比中该 TE strict 上调的对比数;")
    A("  same-cell co-up/co-down = 该 TE 名义上调(下调)行中面板同向多数的组合数;")
    A("  copies >= 6 kb = rmsk 近全长拷贝数。")
    A("")
    A("## 3. 操作化选择")
    A("")
    A(f"- TE 候选:`--te-candidates` 白名单优先;省略时取共变表中的名义档显著 TE")
    A("  (te_panel_covariation.tsv 的 te 列),该表缺失或为空时退回全部 TE 并打印提示;")
    A("  裸 `--te-candidates` 空名单由 argparse/引擎直接报错。")
    A("- 哑铃图选行(沿用 build_fig3_criteria 口径):先取 pooled 行;该 TE 有 strict")
    A("  衰老上调的(组织,细胞类型)时只在这些行里选,rho_te_panel 最大者胜出;")
    A("  若衰老上调细胞类型不在耦合表(焦点细胞类型不含它)则回退全部候选行。")
    A("- 面板选择:源脚本固定 SASP_cytokine;本引擎无面板旗标,改用该 TE 耦合最强的")
    A("  面板(与哑铃图同一面板),co-up/co-down 也在该面板上计;无耦合行时退回")
    A("  共变计数最大的面板。")
    A("- verdict 规则(`--capable-families`,缺省=无家族有产颗粒先例):")
    A("  绿 = family ∈ capable 且 aging_up>=1;黄 = family ∈ capable 且 aging_up=0;")
    A("  橙 = family ∉ capable 且 aging_up>=1;灰 = 其余。family 未知(未配 rmsk)")
    A("  按非 capable 处理。")
    A(f"- 排序表门槛(照搬源脚本):TE 检出率 >= {MIN_DET} 且细胞数 >= {MIN_N};")
    A(f"  深度排序表仅要求细胞数 >= {MIN_N};基因全集 = --gmts 的基因∩矩阵,未配 --gmts")
    A("  时为全部基因行。")
    A(f"- 判据表行序:未超 `--max-rows` 上限时 = 共变表中 TE 首次出现顺序;超限时按"
      "图行数上限的选行规则重排并截断(见下)。衰老对比标记 = comparison 含 '"
    + AGING_TAG + "'。")
    A(f"- 图行数上限:`--max-rows`(config `Params.TEsenescence.tesen_figures.max_rows`,"
      f"默认 30,本次 {max_rows};<=0 = 不截断)。")
    if max_rows and max_rows > 0:
        A(f"  判据表图与耦合图最多画 {max_rows} 行;超限时选行规则:strict 衰老上调数降序 → "
          f"co-up 组合数降序 → TE 名升序,截断尾部;本次输入 "
          f"{total_records if total_records is not None else len(records)} "
          f"个 TE、入图 {len(records)} 个、截断 {len(truncated or [])} 个。")
        A("  被截断的 TE 不出现在两张图中;全量行见 te_panel_covariation.tsv。")
    else:
        A(f"  本次未截断(上限 {max_rows} 未启用),判据表图与耦合图画全部 "
          f"{len(records)} 个 TE;全量行见 te_panel_covariation.tsv。")
    A("")
    A("## 4. 布局自检与贪心避让计数")
    A("")
    A("- 两张图内置 `assert_no_text_overlaps(fig, named_artists)`:逐叶子文本以")
    A("  alpha=0 静音(不隐藏父级 Axes)后单独渲染,取其墨迹掩码(每位文本只渲染一次,"
      "共 n 次);两两比对先用窗口 bbox(四边膨胀 2px)预过滤,bbox 不相交的文本对")
    A("  直接跳过墨迹比对,相交的才做数组级掩码与运算;任两掩码相交或")
    A("  掩码触画布边即 raise,不出图。布局为显式留白(不用 bbox_inches='tight' 救济)。")
    A("- 哑铃图数值标注走贪心避让阶梯(先就近上下,再左右错开,逐级加大位移);")
    A(f"  阶梯用尽即弃该标注。本次弃标注 {len(dropped)} 个:")
    if dropped:
        for d in dropped:
            A(f"  - {d}")
    else:
        A("  - (无)")
    A(f"- 判据表无 co-up/co-down 面板可用的 TE {len(skipped)} 个:")
    if skipped:
        for s in skipped:
            A(f"  - {s}")
    else:
        A("  - (无)")
    A(f"- 本次输入:te_panel_covariation.tsv {cov_rows} 行,te_panel_coupling.tsv "
      f"{coupling_rows} 行,判据表 {len(records)} 个 TE。")
    A(f"- 产出图:{', '.join(os.path.basename(p) for p in fig_written)}")
    A("")
    A("## 5. 文献依据")
    A("")
    A("- Liu X, et al. Resurrection of endogenous retroviruses during aging reinforces")
    A("  senescence. Cell (2023). DOI:10.1016/j.cell.2023.06.014(机制假设来源,待检验)")
    A("- Subramanian A, et al. Gene set enrichment analysis. PNAS (2005).")
    A("  DOI:10.1073/pnas.0506580102(GSEA 统计框架)")
    A("- Lower R, et al. Identification of human endogenous retroviruses... PNAS (1993)")
    A("  (ERV 产颗粒能力的家族先例判据来源)")
    A("- gseapy 文档(prerank 实现);BH 见 Benjamini & Hochberg (1995)")
    A("- 本模块口径出处:HERVK_RVLP_diagnosis/README.md §8(2026-12-15 排查)")
    path = os.path.join(outdir, "diag_readme.md")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def run_figures(args):
    formats = args.formats or ["png"]
    cov = pd.read_csv(os.path.join(args.outdir, "te_panel_covariation.tsv"), sep="\t")
    coupling = pd.read_csv(os.path.join(args.outdir, "te_panel_coupling.tsv"), sep="\t")
    if not len(cov):
        raise SystemExit("[figures] te_panel_covariation.tsv 为空,无法生成判据表")
    gene_family, gene_copies, _ = ({}, {}, {})
    if args.rmsk_gtf:
        gene_family, gene_copies, _ = parse_rmsk_gtf(args.rmsk_gtf)
    records, skipped, _ = build_criteria_records(
        cov, coupling, gene_family, gene_copies, args.capable_families)

    # 行数上限:判据表图与耦合图最多画 --max-rows 行;超限时按
    # strict 衰老上调数降序 -> co-up 组合数降序 -> TE 名升序 选行并截断
    max_rows = getattr(args, "max_rows", 30)
    total_records = len(records)
    truncated = []
    if max_rows and max_rows > 0 and total_records > max_rows:
        records = sorted(records,
                         key=lambda r: (-int(r["aging_up"]), -int(r["co_up"]),
                                        str(r["te"])))
        truncated = [str(r["te"]) for r in records[max_rows:]]
        records = records[:max_rows]
        kept = {str(r["te"]) for r in records}
        skipped = [s for s in skipped if s.split(":", 1)[0] in kept]
        print(f"[te_senescence:figures] --max-rows={max_rows}: 输入 {total_records} 个 TE,"
              f"入图 {len(records)} 个,截断 {len(truncated)} 个"
              "(选行规则:strict 衰老上调数降序 -> co-up 组合数降序 -> TE 名升序;"
              "全量行见 te_panel_covariation.tsv)")

    # 哑铃行:耦合表中与判据表同源的 pooled 最优行
    pool = coupling[coupling["scope"] == POOLED] if len(coupling) else coupling
    dumbbell = []
    for r in records:
        cand = pool[pool["te"] == r["te"]] if len(pool) else pool
        if not len(cand):
            continue
        keys = None
        aging = cov.drop_duplicates(["te", "tissue", "comparison", "cell_type"])
        aging = aging[aging["comparison"].str.contains(AGING_TAG) & aging["te_strict"]]
        up = aging[aging["te_log2FC"] > 0]
        keys = set(zip(up[up["te"] == r["te"]]["tissue"], up[up["te"] == r["te"]]["cell_type"]))
        sub = cand
        if keys:
            hit = cand[[(t, c) in keys for t, c in zip(cand["tissue"], cand["cell_type"])]]
            if len(hit):
                sub = hit
        sel = sub.sort_values("rho_te_panel", ascending=False, na_position="last").iloc[0]
        if pd.isna(sel["rho_te_panel"]):
            skipped.append(f"{r['te']}: pooled rho 全缺,哑铃图跳过该行")
            continue
        dumbbell.append({
            "te": r["te"], "cell_type": str(sel["cell_type"]), "tissue": str(sel["tissue"]),
            "sel_panel": str(sel["panel"]), "rho": float(sel["rho_te_panel"]),
            "depth": float(sel["rho_depth_panel"]) if not pd.isna(sel["rho_depth_panel"])
            else np.nan, "n_cells": int(sel["n_cells"]),
        })
    # 哑铃选行回填到判据记录(诊断文档与图行名共用)
    for rec in records:
        hit = [d for d in dumbbell if d["te"] == rec["te"]]
        rec["dumbbell"] = hit[0] if hit else None

    fig_crit = build_criteria_figure(records, args.outdir, formats, args.dpi)
    fig_coup, dropped = build_coupling_figure(records, args.outdir, formats, args.dpi)
    readme = write_diag_readme(args.outdir, args, records, skipped, dropped,
                               fig_crit + fig_coup, len(cov), len(coupling),
                               args.capable_families, max_rows=max_rows,
                               truncated=truncated, total_records=total_records)
    print(f"[te_senescence:figures] {', '.join(fig_crit + fig_coup + [readme])}")
    print(f"[te_senescence:figures] 判据行={len(records)}(输入 {total_records},"
          f"截断 {len(truncated)}) 哑铃行={len(dumbbell)} 弃标注={len(dropped)}")
    print("[te_senescence:figures] 完成")


if __name__ == "__main__":
    main(sys.argv[1:])
