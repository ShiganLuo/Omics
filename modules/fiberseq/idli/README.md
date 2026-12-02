# fiberseq/idli — IDLI 核小体形变分型子模块

C 形态子模块(单样本两规则 `fiberseq_idli_run` + `fiberseq_idli_fig` +
`fiberseq_idli_result` 锚点)。实现 Yang et al., Nature 2026 的 IDLI
(Iteratively Defined Lengths of Inaccessibility)计算层,输入为
fibertools 元件通道而非论文的 SAMOSA NN-HMM:足迹图谱取「纤维跨度
减去 MSP 可及段」的保护区间,核小体内可及性特征取 m6A 标记密度。
共享父目录环境需另建(idli.yaml,scanpy 栈);当前未接入
Fiberseq.smk 子流程,standalone 运行。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `{indir}/{sample_id}/{sample_id}.msp.bed.gz` | 逐纤维 MSP BED12(可及段) |
| `{indir}/{sample_id}/{sample_id}.m6a.bed.gz` | 逐纤维 m6A BED12(可及性标记) |
| `Params.fiberseq_idli.anchor_bed` | 锚点 BED(col4=类别如 domain/motif 类,col6=链方向) |

锚点 BED 的类别列直接用于富集分析(相当于论文的 epigenomic
domains/repeats/TF motif 集合);链方向列用于非回文 motif 的取向
(论文按 motif 链方向 orient 特征)。

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.idli_footprints.tsv   # 逐足迹:类型/UMAP 坐标
{outdir}/{sample_id}/{sample_id}.idli_type_summary.tsv # 类型汇总
{outdir}/{sample_id}/{sample_id}.idli_horizon.tsv      # horizon z 值长表
{outdir}/{sample_id}/{sample_id}.idli_enrichment.tsv   # 类型×锚点类别 OR
{outdir}/{sample_id}/{sample_id}.idli_triplets.tsv     # 三连足迹共现
{outdir}/{sample_id}/{sample_id}.idli_qc.tsv           # MDR 等 QC
{outdir}/{sample_id}/fiberseq_idli_run_{sample_id}.sh  # 回执(无时间戳,覆盖式)
{outdir}/{sample_id}/{sample_id}.idli_{horizon,umap,enrichment}.<fmt>  # 图
logdir/{sample_id}/fiberseq_idli_{run,fig}.log
```

`idli_footprints.tsv` 列:`fiber chrom start end size anchor_class
pos_vs_anchor_mid footprint_type umap1 umap2`;`idli_triplets.tsv` 列:
`type_up type_mid type_down observed expected log2_oe p_value q_bh`。

### 1.3 参数(`Params.fiberseq_idli.fiberseq_idli_run.*`)

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `flank` | `-f` | 500 | 足迹中点距锚点中点的最大距离(bp) |
| `window` | `-W` | 140 | 特征窗口(足迹中点两侧,论文 140bp) |
| `feature_bin` | `--feature-bin` | 5 | 特征归并粒度(bp) |
| `scales` | `--scales` | "1,5,15" | 高斯平滑尺度梯(替代论文多 t 值) |
| `max_footprint` | `--max-footprint` | 200 | 参与聚类的足迹长度上限 |
| `min_footprint` | `--min-footprint` | 20 | 参与聚类的足迹长度下限 |
| `mdr_min` | `--mdr-min` | 10.0 | MDR 纳入门槛(0 关闭;论文 >10) |
| `resolution` | `-r` | 0.5 | Leiden resolution(论文 0.5–0.6) |
| `n_neighbors` | `--n-neighbors` | 15 | kNN(correlation metric) |
| `n_pcs` | `--n-pcs` | 20 | PCA 成分数 |
| `max_removed_frac` | `--max-removed-frac` | 0.10 | 低丰度簇累计剔除上限 |
| `min_footprints` | `--min-footprints` | 500 | 最少足迹数门槛 |
| `size_bin` / `pos_bin` | `--size-bin/--pos-bin` | 10 / 5 | horizon 分箱 |
| `seed` | `--seed` | 0 | 随机种子 |
| `anchor_bed` | `-a` | 必填 | 锚点 BED(config 键传入) |

`fiberseq_idli_fig` 规则:`formats`(默认 png,pdf)、`dpi` 300、
`ncols` 4(horizon 每行面板数)、`q_grey` 0.1(Storey q 超过此值灰显)。

直接调用示例(模块外独立可用):

```bash
python modules/fiberseq/idli/bin/idli_run.py \
  -s common/4_elements/S1/S1.msp.bed.gz -m common/4_elements/S1/S1.m6a.bed.gz \
  -a anchors.bed -o fiberseq_analysis/idli/S1/ --sample S1
python modules/fiberseq/idli/bin/idli_fig.py \
  -o fiberseq_analysis/idli/S1/ --sample S1 -f png -f pdf
```

## 2. 结果解读(怎么读)

- **horizon 图**(每类型一小面板):x = 足迹中点相对锚点中点的位置
  (±70bp),y = 足迹长度(20–200bp),颜色 = z 值(红正蓝负,色标按
  |z| 的 0–95 百分位截断)。dyad 附近的斜向条纹模式即论文判读
  octamer/hexasome/tetrasome 亚基排布的依据:某长度档在某位置富集
  → 该类型核小体在该处出现亚核小体尺度的保护缺口。
- **umap 图**:每个足迹一点,按 Leiden 类型着色;右侧条形为类型
  占比。饼图/占比即论文 Fig.2a 的类型构成。
- **enrichment 图**:类型×锚点类别 log2 OR 热图,q_storey > q_grey
  的格子灰显(论文灰点 = 不显著,q > 0.1)。OR > 1 且显著 = 该类型
  足迹在该类锚点富集。
- **triplets 表**:`log2_oe > 0` 且 q < 0.05 的行 = 单纤维上连续三
  足迹的类型组合出现频率高于独立期望,是「编程性」排布的组合证据。
- **qc 表**:MDR(单/双核小体足迹峰高比)低于 10 的库按论文口径
  应剔除(甲基转移酶足迹化不足)。

## 3. 算法原理(怎么算)

1. **足迹图谱**:对每条纤维,BED12 记录的 start–end 为纤维跨度,
   内部 MSP block(去掉首末哨兵块)取并集,保护区间 = 跨度 −
   MSP 并集,与 EcoGII 不可及段同义;长度 20–400bp 进 MDR 直方图,
   20–200bp 且中点落在锚点 ±flank 内的进入聚类。
2. **MDR**:保护区间长度直方图(5bp 箱,3 箱滑动)上 scipy
   `find_peaks`,单核小体带(100–200)最高峰 ÷ 双核小体带(260–360)
   最高峰;无双峰时为 ∞(全部解析为单核尺寸,足迹化充分)。
3. **特征**:每足迹取 [mid−70, mid+70) 的 m6A 二值占据曲线(论文
   为三档 t 值的 NN-HMM 可及性,420 维);本实现先按 `feature_bin`
   归并、再以 `scales` 三档 σ 高斯平滑后拼接(84 维),构成与论文
   同构的「多分辨率可及性」特征;负链锚点取向反转。
4. **分型**:特征矩阵 → scanpy PCA(≤20 维)→ correlation kNN(15)
   → Leiden(`resolution`);按簇规模升序累计 ≤10% 的小簇剔除(论文
   同规则);UMAP(min_dist=0.5)仅用于可视化。
5. **horizon z 值**:类型 c 在 (长度档, 位置档) 格子的占比 p_c 与全
   体背景占比 p_bg,二项近 z = (p_c−p_bg)/sqrt(p_bg(1−p_bg)/n_c)
   (论文为跨 t 值求和的 z,本实现单一数据源)。
6. **富集**:类型×锚点类别 2×2 Fisher(双侧)→ Storey q(π0 由
   p>0.5 估计,与论文 R qvalue 包同法)。
7. **triplets**:每纤维 ≥3 个已分型足迹时,取位置居中者及其上下游
   最近邻组成三元组;期望频率 = 三个类型边际概率之积;
   log2(观测/期望);富集 p 用 Fisher(one-sided greater,期望四舍
   五入为计数;期望为 0 时退化为 binomial 检验)→ BH q。

与论文的偏差(诚实声明):①输入为 fibertools 通道而非 SAMOSA
NN-HMM 多 t 值可及性,分辨率梯用平滑尺度替代;②Storey q 仅在富集
分析,triplets 用 BH(论文写 FDR 未指明方法);③horizon z 为单源
而非跨 t 求和;④不做 PDB 结构映射与 IGV 轨道生成。

## 4. 参考文献

1. Yang MG, Richter HJ, Wang S, et al. Pervasive and programmed
   nucleosome distortion on single chromatin fibres. Nature, 2026.
   DOI: 10.1038/s41586-026-10418-6(代码 github.com/RamaniLab/IDLI;
   数据 GEO GSE288933)
2. 家族方法背景与输入契约:见 `modules/fiberseq/README.md`
3. scanpy(Leiden/UMAP):https://scanpy.readthedocs.io/
