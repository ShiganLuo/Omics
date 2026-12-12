# fiberseq/spacing — 单分子核小体间距分型与 fiber 同型互作子模块

C 形态子模块(规则 `spacing_typing`(单样本)+
`spacing_homotypy`(群组)+ `spacing_result`)。
实现 Zhang et al., bioRxiv 2026(LASSI)与 Ostrowski et al., Cell
2025(RASAM)的 fiber 类型分析(自相关图 + Leiden)与 fiber
homotypy 统计层(类型配对 OR / 距离衰减 / 分层 Wald 检验)。
分型引擎 `modules/fiberseq/bin/fiber_typing.py` 为家族共享
(replication 子模块复用);LASSI 连接分子对(ligation pairs)由
上游实验产生,本模块只消费成对 TSV。已接入 Fiberseq:subworkflow 以
`Fiberseq_spacing_typing`(逐样本)/`Fiberseq_spacing_homotypy`(群组)/
`Fiberseq_spacing_result` 注册;分型输入取 common/4_elements 的
`{sample_id}.nuc.bed.gz`,分子对表由用户配置 `Params.spacing.pairs_tsv`
(映射模块键 `Params.fiberseq_spacing.pairs_tsv`,LASSI 上游产出、流程
之外);该键留空时 node.py 与 subworkflow 均告警跳过、不注册规则。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `{indir}/{sample_id}/{sample_id}.nuc.bed.gz` | 逐纤维核小体 BED12(分型) |
| `Params.fiberseq_spacing.pairs_tsv` | LASSI 分子对表(必填,homotypy 用) |
| `Params.fiberseq_spacing.type_nrl` | 可选,类型→NRL 映射 TSV(用 fiber_typing 的 `{sample}.fiber_type_summary.tsv`),用于类型对角排序 |

pairs_tsv 必需列:`m1 m2 type1 type2 chrom distance`;可选列
`within_tad` / `same_compartment` / `same_histone` / `condition`
(各为两级标签,启用分层检验;condition 如 DMSO/dTAG)。

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.fiber_types.tsv           # 纤维→类型
{outdir}/{sample_id}/{sample_id}.fiber_type_summary.tsv    # 类型汇总(NRL/regularity)
{outdir}/{sample_id}/{sample_id}.fiber_type_profiles.tsv   # 各类型平均 ACF 曲线
{outdir}/{sample_id}/{sample_id}.fiber_types.<fmt>         # 分型图
{outdir}/homotypy/pair_or.tsv               # 类型配对 OR 热图表
{outdir}/homotypy/homotypy_score.tsv        # identical/similar/dissimilar OR
{outdir}/homotypy/distance_decay.tsv        # 距离分箱的同型分数衰减
{outdir}/homotypy/stratified_tests.tsv      # 分层 Wald 检验
{outdir}/homotypy/homotypy.<fmt>            # 热图+衰减曲线
logdir/{sample_id}/spacing_typing.log
logdir_combine/spacing/spacing_homotypy.log
```

### 1.3 参数(`Params.fiberseq_spacing.*`)

`spacing_typing` 子段:

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `window` | `-w` | 1000 | 纤维前导窗口(bp),ACF 计算范围 |
| `max_lag` | `-L` | 300 | 保留的最大 ACF 滞后(bp) |
| `min_nuc` | `-m` | 6 | 窗口内最少核小体数 |
| `min_fibers` | `-f` | 200 | 最少分型纤维数 |
| `resolution` | `-r` | 0.4 | Leiden resolution(RASAM 论文 0.4) |
| `n_neighbors` / `n_pcs` | `--n-neighbors/--n-pcs` | 15 / 20 | kNN/PCA |
| `max_removed_frac` | `--max-removed-frac` | 0.10 | 低丰度簇剔除 |
| `min_nrl` / `max_nrl` | `--min-nrl/--max-nrl` | 140 / 240 | NRL 搜索带 |
| `ir_prominence` | `--ir-prominence` | 0.05 | ACF 峰显著度低于此判 IR |
| `seed` / `formats` / `dpi` | `--seed/-f/--dpi` | 0 / [png,pdf] / 300 | |

`spacing_homotypy` 子段:`n_shuffle` 100、`n_bins` 12、
`min_pairs` 200、`min_pairs_bin` 50、`seed` 8、`formats`、`dpi`。

直接调用示例:

```bash
python modules/fiberseq/bin/fiber_typing.py \
  -n common/4_elements/S1/S1.nuc.bed.gz -o out/ --sample S1
python modules/fiberseq/spacing/bin/homotypy.py \
  -p lassi_pairs.tsv -o out/ --type-nrl out/S1.fiber_type_summary.tsv
```

## 2. 结果解读(怎么读)

- **分型图**:左 = 各类型平均自相关曲线(竖线 = 类型 NRL 估计),
  曲线在 NRL 处的峰越高排列越规则;右 = 类型占比。规则类型以 NRL
  命名语境解读(论文 6 类 ≈ 183–204bp + 1 个 IR 不规则类)。
- **pair_or 热图**:对角线(log2 观测/打乱)自发亮 = 同型配对富集
  (fiber homotypy);对角相邻格 = 相似 NRL 配对;远离对角 = 异型。
- **homotypy_score.tsv**:identical 类别的 OR 即论文的 homotypy
  score(同型互作强度);similar/dissimilar 作对照带。
- **distance_decay**:identical OR 随 cis 距离衰减,衰减到仍高于
  打乱基线的平台即论文 Fig.2D 的结论形态(~100kb 后仍显著)。
- **stratified_tests**:within vs across TAD/compartment/histone 的
  Wald z 与 q:z > 0 = 层内同型性更强(论文:同 TAD/同修饰/同
  compartment 的 homotypy 显著更高)。

## 3. 算法原理(怎么算)

1. **ACF**:每纤维在 [起始, 起始+window) 上构造核小体占据 0/1 向量
   (BED12 内部块,去哨兵),`np.correlate` 全自相关除以滞后 0 值,
   取滞后 1..max_lag。
2. **分型**:ACF 矩阵 → PCA(≤20)→ correlation kNN(15)→ Leiden;
   累计 ≤10% 的小簇剔除;类型 NRL = 平均 ACF 在 [min_nrl, max_nrl]
   带内最高峰位置,峰显著度(峰值−带外基线中位数)低于
   `ir_prominence` 判 IR(不规则)。
3. **homotypy OR**:观测类型配对计数矩阵 O_ij;对照 = 在分子集合上
   置换类型标签(`n_shuffle` 次)的期望 S_ij;类别(identical /
   similar=对角相邻 / dissimilar)按 NRL 排序后的位置划分;
   每类别 Fisher 2×2 [[O_cat, O_noncat], [S_cat, S_noncat]]。
4. **距离衰减**:log 等距分箱,箱内同样置换对照(置换数取
   n_shuffle/4 至少 10);每箱输出三类 OR 与 identical 的 p。
5. **分层 Wald**:每层分别算 identical log2 OR;每类型也各算一个
   log2 OR 组成集合;两层的集合均值差除以
   sqrt(var/n) 的 z 检验(论文用 R 的 Wald test);各因子 BH q。
6. **类型排序**:提供 type_nrl 时按 NRL 升序排(论文热图的
   NRL 阶梯),缺省字典序。

与论文的偏差:论文的 z-score 公式为图片无法提取,本模块距离衰减
用置换对照而非 z-score;论文的 MD 模拟(PMF/T-REMD/直接共存)与
C-Walks 三方连接分析不在本模块(前者是物理模拟,后者需三方
ligation 数据,接口预留为 pairs 表扩展)。

## 生物学意义

核小体间距(NRL)由染色质装配与重塑过程设定,决定
单条纤维的折叠几何;LASSI 研究显示间距相近的纤维倾向互相接触,
即同型互作是染色质纤维间组织的一个原则 [1]。因此分型读数(NRL
分布、不规则类占比)反映样本的染色质装配状态构成,homotypy OR
与距离衰减反映同型纤维共聚集的强度。样本间对比可观察衰老/处理
对这两类读数的影响,分层检验可观察同型互作是否随 TAD/compartment
/组蛋白修饰边界而变化 [1];类型分析框架(NRL 命名、IR 判据)取自
新生染色质研究 [2]。以上限于读数口径内的关联:间距与互作之间的
因果解释以论文的物理模拟为依据,本模块不作因果推断。

## 4. 参考文献

1. Zhang K, Maristany MJ, Huertas J, Collepardo-Guevara R, Ramani V.
   Single-molecule nucleosome spacing coordinates chromatin fiber
   interactions. bioRxiv, 2026. DOI: 10.64898/2026.06.02.729033
2. Ostrowski MS, Yang MG, McNally CP, et al. The single-molecule
   accessibility landscape of newly replicated mammalian chromatin.
   Cell, 2025. DOI: 10.1016/j.cell.2024.10.039(fiber 类型分析的
   resolution=0.4 与 10% 簇剔除规则出处)
