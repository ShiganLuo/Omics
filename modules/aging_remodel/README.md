# aging_remodel — 衰老 TE 去甲基化与 TAD 边界重塑模块

顶层模块(规则 `aging_remodel_te` + `aging_remodel_tad` +
`aging_remodel_compartment` + `aging_remodel_result`)。
实现 Zeng et al., Cell 2026(衰老小鼠脑)的三个核心统计:TE
位点的细胞类型特异去甲基化分型(LSI+Leiden+漂移速率)、TAD 边界
的 insulation/boundary probability/年龄差异边界(chi-square +
FDR<1e-3)、compartment score(距离归一化+PC1)。甲基化侧输入为
TE 长表(与 fiberseq/mods 的 TE 轴同形);contact 侧输入为 4 列
TSV(chrom, pos_i, pos_j, count)。当前未接入 subworkflow。

**范围声明**:DSS 差异甲基化(R 包)、scHiCluster 插补、GAT 置换
富集、HOMER motif、EAT transformer、dcHiC 不在本模块——长表/矩阵
由上游(如 ALLCools/YAP 流程)产出,本模块只做分型与统计;
compartment 差异为描述性 delta(非 dcHiC 检验)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `Params.aging_remodel.te_table` | TE 甲基化长表:chrom,start,end,cell_type,age,mcg(可选 te_subfamily/family/class 列) |
| `Params.aging_remodel.ages` | 三个有序年龄标签,如 "2mo,9mo,18mo"(te/tad;compartment 允许 ≥2) |
| `inputs.aging_remodel.contacts` | {GROUP: 路径} 字典,GROUP=CELLTYPE@AGE[@REP](TAD 用,25kb) |
| `inputs.aging_remodel.contacts_100k` | 同形态(compartment 用,100kb) |
| `Params.aging_remodel.gc_track` | 可选 GC/CpG 轨道 TSV(chrom,pos,value),compartment PC1 定向 |

### 1.2 输出

```
<outdir>/te_clusters.tsv              # TE 位点→聚类
<outdir>/te_cluster_drift.tsv         # 细胞类型×簇:三龄 mCG+早晚漂移
<outdir>/te_demeth_heatmap.<fmt>      # 簇×(细胞类型,年龄) 平均 mCG 热图
<outdir>/insulation.tsv               # 逐组逐 bin insulation+z
<outdir>/boundaries.tsv               # 边界调用
<outdir>/boundary_probability.tsv     # 细胞类型×年龄×bin 边界概率
<outdir>/age_db.tsv                   # 年龄差异边界(χ²+BH)
<outdir>/domain_counts.tsv            # 每组边界数/平均域长
<outdir>/compartment_scores.tsv       # 每组 PC1
<outdir>/compartment_delta.tsv        # 首末龄 PC1 差
<outdir>/compartment_pc1.<fmt>        # PC1 轨道图
```

### 1.3 参数(`Params.aging_remodel.*`)

| 子段.参数 | 默认 | 论文值 |
|---|---|---|
| `aging_remodel_te.meth_thresh` | 0.75 | 低甲基化二值阈(论文 mCG<0.75) |
| `aging_remodel_te.n_comp` / `resolution` | 30 / 1.0 | LSI 维度 / Leiden |
| `aging_remodel_tad.bin_size` | 25000 | 25kb |
| `aging_remodel_tad.window` | 10 | insulation 半窗(论文 10 bins) |
| `aging_remodel_tad.smooth` | 3 | insulation 平滑窗 |
| `aging_remodel_tad.db_fdr` | 0.001 | age-DB FDR(论文 1e-3) |
| `aging_remodel_tad.db_prob_diff` | 0.05 | 概率极差(论文 >0.05) |
| `aging_remodel_compartment.bin_size` / `min_contacts` | 100000 / 5 | 100kb / 覆盖门槛 |
| `*.formats` / `*.dpi` | [png] / 300 | 图格式 |

直接调用示例:

```bash
python modules/aging_remodel/bin/te_demeth.py -t te_meth_long.tsv \
  -a 2mo,9mo,18mo -o out/
python modules/aging_remodel/bin/tad_boundary.py -a 2mo,9mo,18mo -o out/ \
  --contacts Glut@2mo@0=g2_0.tsv --contacts Glut@2mo@1=g2_1.tsv ...
python modules/aging_remodel/bin/compartment.py -a 2mo,9mo,18mo -o out/ \
  --gc gc.tsv --contacts Glut@2mo=g2.tsv --contacts Glut@18mo=g18.tsv
```

## 2. 结果解读(怎么读)

- **te_cluster_drift**:drift_early(9mo−2mo)/drift_late(18mo−9mo)
  为负且幅度大 = 该细胞类型该簇 TE 随龄去甲基化(论文 Fig.2E 的
  早/晚期漂移速率;LINE 族在特定神经元类型显著)。热图中颜色随
  年龄变深的行 = 渐进去甲基化。
- **boundary_probability**:某 bin 在某组被判边界的(重复/单细胞)
  比例;**age_db** 的 class=age-DB 行 = chi² p 经 BH 后 q<1e-3 且
  概率极差 >0.05 的 bin(论文 2,469 个 age-DB;93.7% 表现为概率
  升高+insulation 下降 → 边界随龄增强、TAD 碎化)。
- **domain_counts**:边界数增加/平均域长缩短 = TAD 数量随龄上升
  (论文 Fig.4A,FDR<1e-10)。
- **compartment_delta**:delta<0 记 A_to_B(B 化),>0 记 B_to_A;
  delta 幅度大且成片 = compartment 重塑(描述性,未见 dcHiC 检验)。

## 3. 算法原理(怎么算)

1. **TE 二值化与分型**:长表透视为 TE 位点×(细胞类型@年龄) mCG
   矩阵;mCG<meth_thresh 记低甲基化 1;仅在 ≥1 个细胞类型低甲基
   化的位点保留(论文规则);log-TF-IDF + TruncatedSVD(ALLCools
   LSI 路线)→ cosine kNN → Leiden。
2. **漂移**:每细胞类型×簇:三龄平均 mCG;early=中龄−低龄、
   late=高龄−中龄(论文的 demethylation/drifting rate)。
3. **insulation**:每 bin 取 [i−w, i)×[i, i+w) 菱形均值,除以组内
   全部有效菱形均值(归一化);`smooth` 窗滑动后,局部极小且 ≤
   染色体中位数者判边界(TopDom 式局部极小,论文用 scHiCluster
   `hicluster domain`=TopDom)。
4. **boundary probability**:组内各 replicate 矩阵独立判界后取
   「判界比例」(论文为单细胞层面比例,replicate 层面等价)。
5. **age-DB**:每 bin 建 3(年龄)×2(界/非界)计数表(各重复求
   和),chi-square;BH 后 q<db_fdr 且 max−min 概率 >db_prob_diff。
6. **compartment**:100kb 矩阵按对角线均值做 obs/exp 距离归一;
   覆盖 <min_contacts 的 bin 剔除;bin 间 Pearson 相关矩阵;
   每染色体 PC1;有 GC 轨道时定向(PC1 与 GC 正相关为正,论文
   CpG 密度定向);delta = 末龄−首龄。

与论文的偏差:输入为已聚合长表/TSV 而非 ALLC/MCDS/cool(DSS、
scHiCluster 插补、GAT、HOMER、EAT、dcHiC 不实现,见范围声明);
boundary probability 在 replicate 层面(论文为单细胞层面);TopDom
替代为局部极小规则;compartment 差异为描述性 delta。

## 4. 参考文献

1. Zeng Q, Wang W, Tian W, et al. Cell-type-specific transposon
   demethylation and TAD remodeling in aging mouse brain.
   Cell 189:2148–2166, 2026. DOI: 10.1016/j.cell.2026.02.015
   (代码 github.com/rachelzeng98/aging-mouse-brain;数据
   GSE132489/GSE213262/GSE292803/GSE313770)
2. ALLCools(LSI/聚类路线):https://github.com/lhqing/ALLCools
3. TopDom(边界调用思想):Shin et al., NAR 2016
