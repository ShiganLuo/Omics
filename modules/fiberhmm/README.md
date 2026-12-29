# fiberhmm — FiberHMM 单分子足迹调用模块

独立模块（Form B，自有 conda 环境 `fiberhmm.yaml`；规则 `fiberhmm_call`（单样本）、
`fiberhmm_extract`（单样本）、`fiberhmm_metagene`（单样本尺寸分群 TSS metagene）、
`fiberhmm_result`（聚合）、`fiberhmm_metagene_result`（两组比较 + `tss_metagene.{fmt}` 图）。
封装 FiberHMM 3.3.2（Tullius et al., Mol Cell 2024 论文方法的上游实现，PyPI `fiberhmm`），
在已比对的 Fiber-seq BAM 上做 per-read 足迹调用（两状态 HMM + 核小体/TF 召回），
写出带 `MA`/`AQ` 标签的 called BAM、bounded QC 报告与四类 BED12 轨道，并基于
`tf`/`nucleosome`/`m6a` 轨道做 TSS 尺寸分群 metagene 及两组比较。

已接入 Fiberseq.smk（`Fiberseq_fiberhmm_call`/`Fiberseq_fiberhmm_extract`/
`Fiberseq_fiberhmm_metagene`/`Fiberseq_fiberhmm_result`/`Fiberseq_fiberhmm_metagene_result`）：
输入 BAM 由 subworkflow 从 `common/3_align_bam/{sample}/{sample}.fiberseq.fire.sorted.bam`
注入（`inputs.fiberhmm.bam`），TSS BED 由 subworkflow 从 genome 参考注入
（`config["genome"]["genes_bed"]`），用户配置键为 `Params.fiberhmm`；**默认关闭**
（`Params.fiberhmm.enabled=false`，需显式置 true 启用），node.py 与
subworkflow 用同一谓词：未启用时既不注册输出、也不注册 `Fiberseq_fiberhmm_*` 规则
（缺 `Params.fiberhmm` 键的旧配置同样默认关闭）。`Params.fiberhmm.fiberhmm_metagene.enabled`
（默认 `true`）只门控 metagene 两块输出；缺少可用 `genes_bed`（也无 GTF 可生成）时
node.py 告警并跳过 metagene。

## 模块输入输出与参数

### 输入

| 输入 | 说明 |
|---|---|
| `inputs.fiberhmm.bam` | 逐样本字典 `{sample_id: path}`；已坐标排序并索引的 Fiber-seq 比对 BAM，须带 `MM`/`ML` m6A 标签（PacBio `A+a` 与 `T-a` 通道；SPRQ 在机标注或 `ft predict-m6a` 产出均可）。`fiberhmm_extract` 的输入是 `fiberhmm_call` 的 called BAM，不需额外输入 |
| `genome.genes_bed` | TSS 锚点文件（制表符文本，`#` 开头行跳过）。至少 6 列：`chrom  tss_start  tss_end  gene  score  strand`（多出的 TES 等列忽略）；第 2 列 `tss_start` 当作 TSS 坐标（1 bp 位置），第 4 列为基因名（仅回传标注），第 6 列为 `+`/`-` 链。参考文件示例：`/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/genes_tss.bed`（8 列：`#chrom tss_start tss_end gene score strand tes_start tes_end`）。仅 `fiberhmm_metagene` / `fiberhmm_metagene_result` 使用 |

### 输出

目录分两个根（配置键 `bam_outdir` / `outdir`，见「规则与流程接线」）：called BAM 及其 QC 属于
工作流公共数据（`common` 阶段，Fiberseq 中为 `{OUTDIR_ROOT}/common/7_fiberhmm_bam`），
其余分析产物落在模块 `outdir`（Fiberseq 中为 `{OUTDIR_ROOT}/fiberhmm`）。

```
# fiberhmm_call 输出（BAM 规则）—— bam_outdir 默认 {OUTDIR_ROOT}/common/7_fiberhmm_bam
{bam_outdir}/{sample_id}/{sample_id}.fiberhmm.bam                   # MA/AQ 标注的 called BAM
{bam_outdir}/{sample_id}/{sample_id}.fiberhmm.bam.bai
{bam_outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.tsv             # 一行 scorecard
{bam_outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.json            # 完整 QC 指标
{bam_outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.curves.json     # 图上曲线数据
{bam_outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.png
{bam_outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.pdf

# fiberhmm_extract / fiberhmm_metagene / fiberhmm_result / fiberhmm_metagene_result 输出
# outdir 默认 fiberhmm；Fiberseq 工作流传 {OUTDIR_ROOT}/fiberhmm
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_nucleosome.bed.gz
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_msp.bed.gz
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_tf.bed.gz
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_m6a.bed.gz
{outdir}/{sample_id}/metagene/{sample_id}.fiberhmm_metagene.tsv       # bin-level 尺寸分群曲线表
{outdir}/{sample_id}/metagene/{sample_id}.fiberhmm_tss_proximal.tsv   # 逐 anchor 近端密度表
{outdir}/metagene_compare/metagene_compare.tsv                       # 两组 bin-level 曲线对比表
{outdir}/metagene_compare/proximal_class_tests.tsv                   # 两组逐 anchor 近端检验表
{outdir}/metagene_compare/tss_metagene.{fmt}                         # 两组对比图（formats）
```

BED 轨道为 BED12、一行一 read 一特征类型（`fiberhmm-extract --bed-only` 后由
wrapper 用 `bgzip` 压缩）；某类型无特征时写空 bgzf，保证声明输出始终存在。

日志与回执：`{logdir}/{sample_id}/fiberhmm_call.log`、`fiberhmm_extract.log`、
`fiberhmm_metagene.log`，组级 `{logdir}/group/fiberhmm_metagene_result.log`；命令回执
双写（`log/cmd/` 带时间戳副本 + outdir 下无时间戳副本）。容器为只读 SIF，上游 CLI 由
`bin/run_call.py` / `bin/run_extract.py` 以参数列表形式在 Python 内调用
（`subprocess.run(list)`）：wrapper 为每次运行建 `tempfile.mkdtemp` 并把
`NUMBA_CACHE_DIR`/`MPLCONFIGDIR` 指向其子目录（否则 numba 默认缓存落在只读
site-packages 旁会报错），`run_extract.py` 顺手完成四类 BED 的 bgzip 压缩与中间
`.bed` 清理；回执脚本只含线程 export 与一条 `python` 命令。

#### metagene 输出字段（`fiberhmm_metagene`，逐样本）

`{sample}.fiberhmm_metagene.tsv`（每行 = 一个尺寸分群 × 一个 TSS 相对 bin；所有染色体
上的 anchor 合并为一行，表头：`sample  class  bin_start_offset  n_hits  exposure_bp
density_per_kb  fold_vs_genome`）：

| 列 | 含义 |
|---|---|
| `sample` | 样本 ID |
| `class` | 8 个尺寸分群之一（见「TSS metagene 口径」）：`tf_1_10`、`tf_11_20`、`tf_21_30`、`tf_31_50`、`tf_51_90`、`tf_gt90`、`nuc_85_250`、`long_gt250` |
| `bin_start_offset` | bin 相对 TSS 的起始偏移（bp，负=上游），范围 `-window_up .. window_down-bin`，步长 `bin`（默认 `-500 .. +990`，步 10） |
| `n_hits` | 所有 anchor 在该 bin 落入的该类 footprint 块中心数 |
| `exposure_bp` | 所有 anchor 在该 bin 的 m6a read-span 覆盖总 bp |
| `density_per_kb` | `n_hits / (exposure_bp / 1000)` |
| `fold_vs_genome` | `density_per_kb / 全基因组同类密度`（见「TSS metagene 口径」） |

`{sample}.fiberhmm_tss_proximal.tsv`（每行 = 一个 anchor × 一个 class，限于
`TSS ± proximal` 窗口；表头：`sample  chrom  tss  name  strand  class  n_hits_win
exposure_win  density_per_kb`）：`tss` = 第 2 列原值，`name` = 第 4 列基因名，
`strand` = 第 6 列，`n_hits_win` / `exposure_win` 为近端窗口内该类的块中心数 / m6a
read-span 覆盖 bp，`density_per_kb = n_hits_win / (exposure_win / 1000)`；
`exposure_win == 0` 时写 `NA`（检验阶段按 `min_exposure` 过滤）。

#### metagene 比较输出字段（`fiberhmm_metagene_result`，两组）

`metagene_compare.tsv`（表头：`class  bin_start_offset  hits_<g1>  exposure_<g1>
density_<g1>  fold_<g1>  hits_<g2>  exposure_<g2>  density_<g2>  fold_<g2>
log2_fold_ratio_<g2>_over_<g1>`）：两组的 bin-level 曲线并排放，末列为
`log2(fold_<g2> / fold_<g1>)`（任一 fold 为 0 时写 `NA`）。`<g1>`/`<g2>` 是 `groups`
里第一/第二个组标签（依次为 control、experimental）。

`proximal_class_tests.tsv`（每行 = 一个 class；表头：`class  n_anchors
median_density_<g1>  median_density_<g2>  median_diff_<g2>_minus_<g1>  mean_diff
pooled_density_<g1>  pooled_density_<g2>  z  p_pooled  q_pooled  p_wilcoxon
q_wilcoxon  wilcoxon_stat`）：`n_anchors` = 两组都有记录且 `exposure_win ≥ min_exposure`
的 anchor 数；median/mean_diff 为逐 anchor 密度差（第二组 − 第一组）的中位数/均值；
`pooled_density_*` 为组内全部 anchor 合并的每 kb 密度（`Σhits / (Σexposure_bp/1000)`）；
`z`/`p_pooled` 为 pooled 两比例 z 检验；`p_wilcoxon`/`wilcoxon_stat` 为逐 anchor 配对
Wilcoxon 符号秩检验（`q_*` 为按 class 做 BH 的 FDR）。

### 参数（用户侧 `Params.fiberhmm.*`，模块内映射 `Params.fiberseq_fiberhmm`）

`keep_intermediates`（默认 `true`）：`fiberhmm_call` 产出的 called BAM（`bam_outdir`）
保留开关；置 `false` 时该 BAM/索引输出标 `temp()`，最后一个消费者
（`fiberhmm_extract` / `fiberhmm_result`）跑完即删，QC 报告与四类 BED12 轨道不受影响。

`fiberhmm_call` 子段：

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `enzyme` | `--enzyme` | `hia5` | 化学反应预设（`hia5`/`ddda`/`dddb`） |
| `seq` | `--seq` | `pacbio` | 测序平台，选择随附 emission 模型（`pacbio`/`nanopore`） |
| `region_parallel` | `--region-parallel` | `true` | 按基因组区间并行（需排序+索引输入 BAM；关闭则流式） |
| `region_size` | `--region-size` | `10000000` | 并行区间大小（bp） |
| `skip_scaffolds` | `--skip-scaffolds` | `false` | 并行模式跳过 scaffold/alt contig；**非标准 contig 命名（如猕猴 `CM*`）会被全部排除，保持 false** |
| `min_read_length` | `--min-read-length` | `1000` | 最小 read 长度（bp，含 soft clip） |
| `min_mapq` | `--min-mapq` | `0` | 最小比对质量 |
| `prob_threshold` | `--prob-threshold` | `null` | m6A ML 概率阈值覆盖（0–255）；null 用化学预设（PacBio Hia5 = 128） |
| `legacy_tags` | `--legacy-tags` | `false` | 除 `MA`/`AQ` 外同时写 legacy `ns`/`nl`/`nq`、`as`/`al`（fibertools ≤0.12 / 旧 FiberBrowser 兼容） |

`fiberhmm_extract` 子段（固定输出四类：`--bed-only --nucleosome --msp --tf --m6a`）：

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `min_tq` | `--min-tq` | `50` | tf 轨道质量下限（`tq`，0–255 制；50 ≈ LLR ≥ 5 nats） |
| `min_mapq` | `--min-mapq` | `0` | 提取的最小比对质量 |
| `prob_threshold` | `--prob-threshold` | `null` | m6a 轨道 ML 阈值；null 用工具默认（PacBio = 125） |
| `block_scores` | `--block-scores` | `false` | BED12 追加 per-block 质量列 |

`fiberhmm_metagene` 子段（`fiberhmm_metagene` 与 `fiberhmm_metagene_result` 共用；需 `config["genome"]["genes_bed"]`）：

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `enabled` | —（node.py 门控） | `true` | 需 `Params.fiberhmm.enabled=true` 且 genome `genes_bed` 可用，否则跳过并告警 |
| `window_up` | `--window UP` | `500` | TSS 上游窗口（bp） |
| `window_down` | `--window DOWN` | `1000` | TSS 下游窗口（bp） |
| `bin` | `--bin` | `10` | 分 bin 宽度（bp） |
| `proximal` | `--proximal` | `100` | 近端检验窗口半宽（bp，TSS ± proximal） |
| `min_exposure` | `--min-exposure` | `100` | 近端窗口内每个 anchor 的最小 exposure（bp），双侧都达标才纳入检验 |
| `formats` | `--formats` | `["png","pdf"]` | 图格式（`tss_metagene.<fmt>`） |
| `dpi` | `--dpi` | `300` | 图 DPI |
| `groups` | `--g1/--g2-*` | `{}` | 两组 `{label: [sample_id]}`，每组单样本；空时由 meta 对照自动推导（control 在前、experimental 在后）；效应方向 = 第二组 − 第一组 |

直接调用示例（等价引擎命令）：

```bash
fiberhmm-call -i aligned.bam -o S1.fiberhmm.bam --enzyme hia5 --seq pacbio \
  -c 16 --min-read-length 1000 --min-mapq 0 --region-parallel --region-size 10000000
fiberhmm-extract -i S1.fiberhmm.bam -o tracks -c 4 --bed-only \
  --nucleosome --msp --tf --m6a --min-tq 50 --min-mapq 0

# 单样本 metagene（tracks 目录含 {sample}.fiberhmm_{m6a,tf,nucleosome}.bed.gz）
python bin/tss_metagene.py --sample S1 --tracks-dir tracks --tss genes_tss.bed \
  --outdir out/S1/metagene --window 500 1000 --bin 10 --proximal 100
# 两组比较 + 图（indir 下按 {sample}/metagene/{sample}.fiberhmm_*.tsv 布局）
python bin/compare_metagene.py --indir out --outdir out/metagene_compare \
  --g1-label control --g1-sample S_ctrl --g2-label experiment --g2-sample S_exp \
  --formats png pdf --dpi 300 --min-exposure 100
```

### 规则与流程接线

- `fiberhmm_call`（单样本）→ called BAM + QC 图/表；`fiberhmm_extract`（单样本）→ 四类轨道。
- `fiberhmm_metagene`（单样本）读 `tracks/{sample}.fiberhmm_{m6a,tf,nucleosome}.bed.gz`
  与 `genome.genes_bed`，写出 `metagene/` 两张表；`fiberhmm_metagene_result` 汇总 `groups`
  指定的样本到 `metagene_compare/`（两组比较表 + 图）。`fiberhmm_result` 及
  `fiberhmm_metagene_result` 为聚合规则，位于文件末尾；node.py 只在存在对应输出时才
  把规则拉进 DAG。
- 组别来源：node.py 先读 `Params.fiberhmm.fiberhmm_metagene.groups`；缺失时用 meta
  design 的 `group_pairs` 调 `_derive_two_groups`（仅单一 contrast 时生效，control 在
  前、experimental 在后）并回写到 datajson；仍为空时只产出逐样本 metagene 表并告警；
  组数不等于 2 时直接报错。
- 输出根：模块配置 `outdir`（默认 `fiberhmm`）放 extract/metagene 等分析产物；
  `bam_outdir`（默认 `{OUTDIR_ROOT}/common/7_fiberhmm_bam`）放 `fiberhmm_call` 的 called
  BAM 与 QC。Fiberseq 工作流在 `fiberseq_fiberhmm_config` 里把 `outdir` 设为
  `{OUTDIR_ROOT}/fiberhmm`、`bam_outdir` 设为 `{OUTDIR_ROOT}/common/7_fiberhmm_bam`，
  node.py 按同一路径注册 outfiles；`fiberhmm_extract` 与 `fiberhmm_result` 的 BAM 输入
  也取自 `bam_outdir`。
- 所有规则 `conda: fiberhmm.yaml`、`container: sif("fiberhmm.yaml", "<rule>")`（config
  `env.fiberhmm` → `/data/16T/Database/env/fiberhmm/fiberhmm.sif`）；资源键走
  `rule_res("<rule>")`。

## 核心口径

- **footprint**：两状态 HMM（protected / accessible）Viterbi 解码后，protected
  状态的每个连续 run 即一个 footprint。
- **nucleosome / msp**：footprint 长度 ≥ `--nuc-min-size`（默认 85 bp）记为核小体
  注释（`nuc.Q` = 0 或 HMM 后验均值字节），相邻足迹之间 accessible 的连续段为
  MSP（methylase-sensitive patch）。
- **tf**：短于 `--nuc-min-size` 的 footprint 记为 TF 注释（`tf+QQQ`，以 LLR 判定），
  质量字节 $tq = \min(255, \mathrm{round}(\mathrm{LLR} \times 10))$，`--min-tq 50`
  对应 LLR ≥ 5 nats；另有 `--unify-threshold`（默认 90 bp）会把部分 `nl < 90` 的
  v2 核小体降级为 `tf+`，所以 `tf` 轨道可能出现 >85 bp 的块。
- **QC 指标**（`qc.tsv`/`qc.json`）：`median_signal_rate`（每 read 标记率中位数）、
  `nrl_bp`/`periodicity_ac`（标记间距自相关核小体重复长与峰强）、
  `median_msp_rate`（in-MSP 标记率 = 效率）、`median_outside_msp_rate`
  （outside-MSP 标记率 = 背景）、`msp_to_outside_ratio`、
  `n_nucleosomes`/`median_nucleosome_bp`/`n_tf_footprints` 等。整体判读
  `overall_status` 由 in-MSP 效率、outside-MSP 背景与周期性合成（`verdict_basis`）。
- **BED12 行**：一行一 read 一类型；`name` = read 名、`strand` = 比对链、
  `score` = 该 read 该类型特征质量字节的均值（tf 为 `tq` 均值）；块结构即
  该 read 上该类型的各个特征区间。

### TSS metagene 口径（`tss_metagene.{fmt}` 与 metagene 表所用的量）

**尺寸分群（`class`）**：由 footprint 块长度（BED12 每行的各 block 长度 `size`）划分：

| 轨道 | class | block 长度范围 | 边界来源 |
|---|---|---|---|
| `tf` | `tf_1_10` | 1–10 bp | 分析分箱（极短足迹，含噪声级短块） |
| `tf` | `tf_11_20` | 11–20 bp | 分析分箱（典型 TF 足迹尺度 10–30 bp 的下一半） |
| `tf` | `tf_21_30` | 21–30 bp | 分析分箱（TF 尺度上界） |
| `tf` | `tf_31_50` | 31–50 bp | 分析分箱（较大复合物 / 核小体过渡） |
| `tf` | `tf_51_90` | 51–90 bp | 分析分箱，上沿对齐上游 `--unify-threshold` 90 |
| `tf` | `tf_gt90` | ≥ 91 bp | 分析分箱（tf 轨道长尾；很少，参考类） |
| `nucleosome` | `nuc_85_250` | 85–250 bp | 下沿 = 上游 `--nuc-min-size` 85；上沿 250 为分析分箱 |
| `nucleosome` | `long_gt250` | > 250 bp | 分析分箱（长保护块，参考类，不计入核小体密度） |

`nucleosome` 轨道里 85 bp 以下的块不计入任何 class；`tf` 轨道里 >90 bp 的块计
`tf_gt90`（不并入核小体类）。各 class 的**全基因组密度** = 该样本轨道中该类全部块数 /
（该样本 `m6a` 轨道全部 read span 覆盖 bp / 1000），即所有 read 的 bp 为分母，
与 anchor 的选择无关。

**尺寸分箱的依据与局限（重要口径）**
- **两层来源**：`tf`/`nucleosome` 两轨道的划分来自上游 FiberHMM 调用（`--nuc-min-size`
  默认 85 bp：≥85 bp 为 nuc 注释、<85 bp 为 tf 注释；`--unify-threshold` 默认 90 bp：
  部分短 nuc 降级为 tf+），本模块**尊重上游口径，不再另造分类**。在此之上
  `tss_metagene.py` 只按 block 长度做**纯机械的整数分箱**：tf 轨道切 1–10 / 11–20 /
  21–30 / 31–50 / 51–90 / ≥91，nuc 轨道切 85–250 / >250。这些切点是脚本里的常量
  （`TF_CLASSES`、`NUC_MIN = 85`、`NUC_MAX = 250`），未暴露为配置参数。
- **为什么这样切**：
  - 10–30 bp 是单个 TF / DNA 结合域足迹的典型尺度（Tullius 2024 用此尺度论证 FiberHMM
    可分辨 TF-sized footprints），所以把 1–10（极短、噪声级）、11–20/21–30（典型 TF）、
    31–50（较大复合物/过渡）分开；
  - 90 bp 直接沿用上游 `--unify-threshold`（tf 轨道长尾从 91 bp 起单列为 `tf_gt90`）；
  - 核小体侧下沿 85 bp 沿用上游 `--nuc-min-size`，85–250 覆盖核小体主峰
    （本数据实测 nucleosome 轨道 block 长度 p10/中位/p90 = 112/147/317 bp，
    tf 轨道 = 5/12/44 bp，均为抽样前 20 万行统计），>250 bp 单列为 `long_gt250`
    参考类，避免把合并核小体/大复合物长保护块混进核小体密度。
- **不要误读为生物学身份**：HMM 本身只有 protected / accessible 两个状态；上述
  `class` 是**长度分箱**而非蛋白身份/功能分类——`tf_11_20` 只表示「一次 11–20 bp 的
  protected footprint」，不代表某个具体 TF（类内混有不同因子/复合物）；`long_gt250`
  也不等于核小体。结论应表述为「某尺寸分群的保护块密度在 TSS 附近的差异」。
- **方法局限**：
  - 分箱边界是人为选的整数阈值，存在边界效应（跨边界 1 bp 的块落入不同类）；
    85–90 bp 区间在两轨道都可能有块（上游阈值与 `tf_51_90` 上沿对齐所致），
    且 nuc 轨道 <85 bp 块被丢弃；
  - `tf_gt90`、`long_gt250` 稀疏（检验/作图常因 `n_anchors < 10` 不出现或仅参考）；
  - 长度分布本身是连续的，离散分箱会损失连续性信息；如需稳健性检验可移动边界
    （±10–20 bp）或直接看未分箱的长度分布；
  - 每类在 TSS 上的曲线形态应与已知染色质组织一致（Tullius 2024 Fig 1b：TF 尺寸类
    在 TSS 附近富集、核小体类在 +1 位置成峰），这是分箱合理性的间接检验。

**坐标映射（按链方向）**：anchor 的 TSS 记为 $c$（第 2 列），链方向 $s \in \{+1,-1\}$；
footprint 块中心 $\mathrm{ctr} = \mathrm{blockStart} + \lfloor \mathrm{size}/2 \rfloor$；
相对偏移 $p$ 为：正链 $p = \mathrm{ctr} - c + \mathrm{window\_up}$，负链
$p = c - \mathrm{ctr} + \mathrm{window\_up}$；$p$ 落入
$[0, \mathrm{window\_up} + \mathrm{window\_down})$ 后归入 bin
$b = \lfloor p / \mathrm{bin} \rfloor$，记录的 `bin_start_offset` 为
$b \cdot \mathrm{bin} - \mathrm{window\_up}$（即相对 TSS 的 bp）。

**hits 与 exposure**：
- `n_hits`（单 anchor 为 `n_hits_win`）= 块中心落入该 bin（近端窗口取
  `TSS ± proximal` 对应的连续 bin，默认 = $[-100, +100)$ 内 20 个 10 bp bin）的该类块数。
- `exposure_bp`（单 anchor 为 `exposure_win`）= 该 bin 内 `m6a` 轨道 read span 与该
  anchor 窗口重叠的总 bp（表示「有多少被纤维覆盖的 bp 可用于观察该类 footprint」）。

**密度与 fold**：
$$\mathrm{density\_per\_kb} = \frac{n\_hits}{\mathrm{exposure\_bp}/1000},\qquad
\mathrm{fold\_vs\_genome} = \frac{\mathrm{density\_per\_kb}}{\mathrm{genome\_density\_class}}$$
其中 `genome_density_class` = 该样本该类全基因组密度（上段定义）。`fold = 1` 即与
全基因组背景相同。

**数值示例（单 anchor 走完全链）**：某正链 TSS $c = 1{,}000{,}000$，取
`bin_start_offset = -200` 的 10 bp bin：该 anchor 该 bin 的 m6a 覆盖
`exposure_bp = 60` bp，块中心落在 bin 内的 `tf_11_20` 块数 `n_hits = 2` →
`density_per_kb = 2 / (60/1000) = 33.33`。若该样本 `tf_11_20` 全基因组密度为
`0.95 /kb`，则 `fold_vs_genome = 33.33 / 0.95 = 35.1`。跨 anchor 的 bin 表行是
各 anchor 的 `n_hits`、`exposure_bp` 求和后再算密度（pooled），不是逐 anchor 密度的平均。

**两组比较量**：
- 逐 anchor 密度 $d_{a,g} = \text{n\_hits\_win}_{a,g} / (\text{exposure\_win}_{a,g}/1000)$，
  仅保留两组 `exposure_win ≥ min_exposure` 且两表都出现的 anchor 对（`n_anchors`）。
- `median_density_<g>` = 该组 anchor 密度的中位数；`median_diff` / `mean_diff` 为
  配对差 $d_{a,2} - d_{a,1}$ 的中位数 / 均值（效应方向 = 第二组 − 第一组）。
- `pooled_density_<g>` = 组内全部 anchor 的 `Σn_hits_win / (Σexposure_win/1000)`。
- 统计检验与 BH 见「TSS metagene 引擎与统计设计」。

## 结果解读

### called BAM 与 QC 报告图

- **called BAM**：记录原 read 并附加 `MA`（分子坐标注释组：`nuc`/`msp`/`tf`）与 `AQ`
  质量字节；`@PG` 记录全部有效参数与 FiberHMM 版本。下游 fibertools (`ft` ≥0.13) 与
  FIRE/FiberBrowser 可直接读 `MA`。
- **QC 报告图**（`fiberhmm.qc.{png,pdf}`）：一页式 scorecard，自上而下为总评
  （PASS/WARN/FAIL + 分数）、signal rate、核小体周期性（NRL/AC 与参考 phasogram 对照）、
  in-MSP/outside-MSP 状态率、footprint 尺寸分布与重复分子信息；图数据在
  `.qc.curves.json`，可重绘。QC 采用有界随机窗口抽样（默认 2000 条 read），
  `whole_bam_scanned=false`，不是全 BAM 统计。

### tracks

四类 BED12 可作 UCSC 浏览器轨道或送下游区间统计；`nucleosome` = 核小体保护区间、
`msp` = 可及段、`tf` = TF/Pol II 尺寸足迹、`m6a` = m6A 位点。

### `tss_metagene.{fmt}` 图（图像结构与元件含义）

该图比较两组 sample 的 TSS 尺寸分群 metagene（`fiberhmm_metagene_result` 产出；
文件名为 `metagene_compare/tss_metagene.<fmt>`，无 `figN_` 前缀）。

**布局按数据中的 class 数动态生成**（`compare_metagene.py::_plot`）：`classes` =
`metagene_compare.tsv` 中实际出现的 class（按 `CLASS_ORDER` 排序）；**panel 数 =
`len(classes)` 个曲线 panel + 1 个 bar panel**，固定 4 列栅格、行数
`nrows = ceil((len(classes)+1)/4)`（图宽 16 in、高 `3.2×nrows + 0.8` in），多出的槽位
关闭（`axis("off")`）。当前 `tss_metagene.py` 对 8 个 class 都会写入行（无 hit 也是 0），
所以常见情形是 8 个曲线 panel + 1 个 bar panel = 9 个 panel、3 行×4 列（最后一行只有
bar）；若上游/数据里某类不存在，则没有该类的 panel（panel 数随之减少），不会固定为
「7 个」也不做截断。总标题 `FiberHMM footprint size classes around TSS (<g2> vs <g1>)`。

- **曲线 panel：每个存在的 class 一个**（按 `CLASS_ORDER` 顺序填充前 `len(classes)` 个
  槽位，`CLASS_ORDER` = tf_1_10 → tf_11_20 → tf_21_30 → tf_31_50 → tf_51_90 → tf_gt90 →
  nuc_85_250 → long_gt250；8 类齐全时 8 个曲线 panel 全部出现，`long_gt250` 也有自己的
  曲线 panel）。每个 panel：
  - 标题 = `class` 名；x = 相对 TSS 的距离（bp，范围 `-window_up .. +window_down`，每
    `bin` bp 一点）；y = `fold vs genome-wide density`（y 轴标签只在第 1 个曲线 panel，
    刻度字号较小）。x 轴标签只标在曲线区最后一行（`distance from TSS (bp)`）。
  - 两条折线：**第一组（control）为深色 `#2c3e50` 虚线（lw 1.1）**，**第二组
    （experimental）为红色 `#c0392b` 实线（lw 1.3）**；图例只出现在第 1 个曲线 panel
    （`frameon=False`，标签为组名）。两条参考线（灰色点线）：竖线 = TSS（x=0），
    横线 = fold=1（全基因组背景）。
  - 曲线 y 值来自 `metagene_compare.tsv` 的 `fold_<g>` 列（见「metagene 比较输出字段」）。
- **最后一个 panel（索引 `len(classes)`）：TSS 近端类的 pooled 密度相对变化横向 bar 图**。
  - y 轴 = 各 class（顺序同 `proximal_class_tests.tsv`，只含通过 `min_exposure` 过滤
    且 `n_anchors ≥ 10` 的类）；x 轴 = 两组 pooled 每 kb 密度的相对变化百分比
    $(p_2 - p_1) / p_1 \times 100\%$，标签
    `pooled density change <g2> vs <g1> (%) / TSS +/- proximal window, per kb exposure`；
    x 轴范围对称（至少 ±30，按最大绝对变化 1.4 倍放宽）。
  - bar 颜色：正变化红、负变化深色 `#2c3e50`，alpha 0.8；每条 bar 右侧（负值在左侧）
    标注 `+x.x%` 与星号：`***` q_pooled < 1e-10、`**` < 1e-4、`*` < 0.05、`ns` 否则
    （q 为 pooled 检验的 BH FDR，按 class 校正，见「TSS metagene 引擎与统计设计」）。
  - 只画 `proximal_class_tests.tsv` 中的 class（某类 anchor 对 < 10 则不画）；若没有
    任何类通过过滤，该 panel 关闭坐标轴并显示 `no testable classes` 提示文字。
- **表与图的对应**：曲线图的曲线值来自 `metagene_compare.tsv`（bin 级、全基因组密度
  归一后的 fold），bar 图的百分比/星号来自 `proximal_class_tests.tsv` 的
  `pooled_density_<g>` 与 `q_pooled`；逐 anchor 中位数与 Wilcoxon 结果同表（未画进图）。

**看图要点**：
- 先看每条曲线在 TSS 附近的形状是否和文献基准一致：Tullius 2024 Fig 1b 的 metagene
  口径下，TSS 近端应有 TF 尺寸足迹富集峰（小尺寸类 `tf_11_20` 等）与 +1 核小体峰
  （`nuc_85_250` 在 TSS 下游出现峰，上游为 NFR 谷）；`fold > 1` 说明该位置该类块比
  全基因组背景更密，`< 1` 更稀。起伏的峰位/峰高对应该类在 TSS 附近的组织模式。
- 两组曲线大体重合时，差异要看放大后的 bar 图（pooled 变化百分比 + q 星号）；bar 的
  变化方向是第二组相对第一组，负值 = 第二组更低。`ns` 表示 pooled 检验不过 BH 阈，
  不要当差异讲。
- 星号只针对 pooled（bp 级合并）检验，**不代表逐 anchor 配对检验也显著**——两者
  p/q 都在 `proximal_class_tests.tsv` 里（`q_pooled`/`q_wilcoxon`），报告时同时说明。
- 曲线 panel 覆盖全部存在的 class（含 `long_gt250`）；bar panel 只有通过检验过滤的
  class，因此两张 panel 组的类数可以不同（例如 `long_gt250` 在曲线里但不在 bar 里）。
- 每组只有 **n = 1 只个体**时，p/q 只反映纤维/碱基层面的一致性，不能表述成个体间
  差异或群体推断（见「统计假设与限制」）。

### 读图/读表要点

`overall_status` 的 `FAIL` 多由背景标记率高或周期性弱驱动（见 `qc.json` 的
`efficiency`/`background`/`periodicity` 分项），属库质量提示，不否定单分子 footprint
调用本身；样本间比较应使用同一 FiberHMM 版本与模型的输出。
`metagene_compare.tsv` 的 `fold_<g>` 是各样本用各自全基因组密度归一后的值，若两组
全基因组基线不同（例如 `msp_bp_frac` 或 `tf_bp_frac` 差异），fold 比值仍会受基线影响；
需要严格背景校正时应再看 `proximal_class_tests.tsv` 的 pooled 密度差异或逐 anchor 差。

## 算法原理与统计设计

### 生物学背景与交付目标

Fiber-seq 的原始观测是单分子上的二元事件：Hia5 化学只甲基化未被蛋白占据的腺嘌呤
（m6A）。因此“未标记”既可能是蛋白保护（核小体、TF、Pol II 等），也可能只是该碱基
周围的 7-mer 序列本来就甲基化偏好低；直接把“未标记”当保护会把序列偏好误判成足迹。
本章各算法步骤都围绕这个背景问题展开，并逐一落到模块交付物上：

| 背景问题 | 算法手段 | 对应交付物 |
|---|---|---|
| 单分子上“未标记 ≠ 保护”：序列偏好会制造假保护 | ±3 bp 7-mer 上下文 emission + 两状态 HMM/Viterbi（见「推断过程」） | called BAM 的 `MA`/`AQ`（逐段 protected/accessible 注释） |
| 蛋白占据存在尺寸差异（TF 约 10–30 bp、核小体约 147 bp） | 尺寸阈值（`--nuc-min-size` 85、`--unify-threshold` 90）、核小体召回、TF LLR 召回 | `nucleosome`、`tf` 两类 BED12 轨道 |
| 保护足迹之间是何种可及结构 | 核小体足迹之间的 accessible 段 = MSP | `msp` 轨道；`m6a` 轨道保留原始标记位点 |
| 单个样本的调用是否可信 | 有界抽样 QC scorecard 与曲线数据 | `qc.{tsv,json,curves.json,png,pdf}` |
| 两组样本启动子附近的染色质组织是否不同 | 尺寸分群 TSS metagene + 两组检验（见「TSS metagene 引擎与统计设计」） | `{sample}/metagene/*.tsv`、`metagene_compare/` 表与 `tss_metagene.{fmt}` 图 |

下面依次说明引擎的输入、推断过程、交付物形态与使用边界。

### FiberHMM 上游引擎（`fiberhmm-call` / `fiberhmm-extract`）

#### 输入数据

- 一个已按坐标排序并建索引的 Fiber-seq 比对 BAM：每条 read 有比对坐标/CIGAR/MAPQ/序列，
  并带 `MM`/`ML` 标签记录每个目标碱基的 m6A 概率（Hia5 化学只甲基化可及 DNA；PacBio 上
  对应 read 正链 A 与反链 T 通道；SPRQ 在机标注或 `ft predict-m6a` 预测均可）。
- **不需要任何先验标注**：没有核小体/TF 位置列表、没有 motif 文件。FiberHMM 是单分子
  从头推断——对每个目标碱基，输入的本质只是「二元观测（标记/未标记）+ 该碱基左右的
  局部序列」。
- `fiberhmm_extract` 消费 `fiberhmm_call` 的 called BAM（不重新比对）；metagene 另需
  `genes_tss.bed`（见「输入」）。

#### 推断过程

1. **观测二值化与上下文 emission**：按 ML 阈值把每个目标碱基判为标记/未标记
   （`--prob-threshold` null 时用化学预设：hia5/pacbio = 128；`fiberhmm-extract`
   null 用工具默认 125）。取 read 自身序列左右各 $k=3$ 个碱基组成 7-mer（$4^6=4096$
   个上下文码），每个上下文对应两个观测符号的 emission 概率由对照数据估计：可及对照 =
   去染色质化 gDNA 的甲基化频率（去染色质化后原本不可及处也被甲基化），不可及对照 =
   no-Hia5 数据；随附的 `hia5`/`pacbio` 模型即由这两套对照表构建（`--model` 可替换）。
2. **两状态 HMM**：上下文相关 emission + 学习的转移/初始概率，Viterbi 解码得到整条
   read 的 protected / accessible 状态序列。「上下文感知」的含义是：同样“未标记”，
   在序列高偏好位置与在真实蛋白保护位置的似然不同，7-mer emission 把两者分开。
   `--edge-trim`（默认 10 bp）屏蔽 read 两端不可靠区；读长 < `--min-read-length`、
   MAPQ < `--min-mapq` 或无可观测碱基的 read 原样透传（不写 call 标签，保留原记录）。
3. **footprint 注释**：protected 状态的连续 run 即 footprint。
   - 长度 ≥ `--nuc-min-size`（85 bp）记为核小体；核小体召回（默认开）会查找其内部
     可及段，用以拆分 HMM 过度合并的核小体并细化边界；
   - 更短的进入 TF 召回：在可及段内用 LLR 框架召回 TF 尺寸足迹，质量字节
     $tq = \min(255, \mathrm{round}(\mathrm{LLR} \times 10))$，extract 默认
     `--min-tq 50`（≈ LLR ≥ 5 nats）过滤；
   - `--unify-threshold`（默认 90 bp）会把部分 `nl < 90` 的 v2 核小体降级为 `tf+`；
   - 相邻核小体足迹之间的 accessible 连续段即 MSP（methylase-sensitive patch）；
   - `--hmm-only` 可整体关闭召回（本模块未暴露）。
4. **运行特性**：`--region-parallel` + `--region-size` 按基因组区间分 worker 并行后
   按坐标合并并建索引；中断后 `--resume` 续跑（本模块未暴露，规则失败后 snakemake
   重跑会从头开始）。

#### 交付物

- **called BAM**：同一批 read 原样保留，附加 `MA` 标签（按 read 分子坐标记录每段注释的
  类型与区间：`nuc`/`msp`/`tf`）、`AQ` 质量字节与 `@PG`（全部参数与 FiberHMM 版本）。
  下游 fibertools (`ft` ≥0.13) 与 FIRE/FiberBrowser 可直接读 `MA`。
- **QC 报告**（`fiberhmm.qc.{tsv,json,curves.json,png,pdf}`）：有界抽样 scorecard
  （默认 2000 条 read，`whole_bam_scanned=false`）。
- **四类 BED12 轨道**（`fiberhmm-extract --bed-only` 从 called BAM 抽取；一行一 read
  一类型，`blockSizes/blockStarts` 给特征区间；块长度就是 metagene 尺寸分群的来源）：
  - `nucleosome`：核小体尺寸的 protected 块（≥85 bp）；
  - `tf`：TF/Pol II 尺寸的短足迹（带 `tq`，`--min-tq 50` 过滤）；
  - `msp`：核小体足迹之间的可及段；
  - `m6a`：read 上的 m6A 位点（1 bp 块；metagene 中其 read 跨度用作 exposure）。
  注意：这四类轨道是 FiberHMM 口径；公共 `common/4_elements/` 下 fibertools 产出的
  同名 `m6a`/`msp`/`nuc` 轨道来自另一条链（`ft predict-m6a`/`ft add-nucleosomes`/
  `ft fire`），与 `ft` 同名文件不可混用。
- **metagene 派生输出**（本模块额外阶段）：把 `tf`/`nucleosome` 块按长度分箱（见「TSS metagene 口径」）、
  块中心按链方向投影到每个 TSS 窗口的 bin，得到 `{sample}.fiberhmm_metagene.tsv`
  （class×bin 密度/fold）、`{sample}.fiberhmm_tss_proximal.tsv`（逐 anchor 近端密度）
  及两组比较表/检验表/图（见「TSS metagene 引擎与统计设计」）。

**一条 read 走完整个链条的数值示例**：某条 20 kb 已比对 read 有约 1,000 个目标碱基，
其中 300 个 ML ≥ 128（标记）、700 个未标记。上下文感知 HMM 给出约 30 段 protected
run：8 段 ≥85 bp（中位 ≈147 bp）→ `nucleosome`；22 段 <85 bp 中 LLR 达阈值（`tq` ≥50）
者 → `tf`（尺寸如 12 bp）；相邻核小体块之间的 accessible 段（≈9 段）→ `msp`；300 个
标记位点 → `m6a` 的 1-bp 块。它们同时写入该 read 的 `MA`/`AQ` 标签；`fiberhmm-extract`
把它们落成 BED12 四件套；metagene 只取 `nucleosome`/`tf` 块的长度与中心、`m6a` 的
read span 作为 exposure。

#### 使用边界（它不做的）

不做 motif 扫描/不给因子名称（`tf_11_20` 只是长度分箱，见「尺寸分箱的依据与局限」）；不做两组统计或
可视化（由本模块 `compare_metagene.py` 等承担，不属 FiberHMM 引擎）；不改 read 的
序列与比对坐标（called BAM 仅附加标签，fiberhmm-extract 的坐标按 called BAM 分子
坐标输出）。

与论文（Tullius 2024 STAR Methods）的对应：论文自建 hmmlearn v0.2.5 的 FiberHMM 两状态
HMM + ±3 bp 上下文 emission，本模块即该方法的现行上游实现（emission 表与召回流程随
3.x 版本更新，模型与版本由 `@PG` 记录）。

### TSS metagene 引擎与统计设计（本模块 bin 脚本）

**背景与交付物**：这一阶段回答的是“在 TSS 附近，不同尺寸的 protected 块（候选 TF 尺寸
足迹、大复合物、核小体尺寸块）的相对空间分布是否在两组样本间改变”。它消费上游引擎的
交付物（`tf`/`nucleosome` 轨道中块的尺寸与中心、`m6a` 轨道的 read 跨度）再加
`genes_tss.bed`，交付：逐样本 `class×bin` 密度表（`{sample}.fiberhmm_metagene.tsv`）、
逐 anchor 近端密度表（`{sample}.fiberhmm_tss_proximal.tsv`）、两组比较表/检验表与
`tss_metagene.{fmt}` 图；本节同时给出图中每个统计量的检验设计与边界。

#### 计算流程（`bin/tss_metagene.py`，单样本流式两遍）

1. **读入 anchor**：解析 `genes_tss.bed`（按 chrom 分组，anchor 的 TSS 坐标升序排序，
   记录 strand 与 name）。
2. **pass 1（m6a 轨道）**：逐行读 `{sample}.fiberhmm_m6a.bed.gz`（一行一 read span，用
   第 2/3 列 chromStart/chromEnd 当 read 覆盖区间）。每个 span 累加到全局
   `total_exposure_bp`，并把与 anchor 窗口 `[-window_up, +window_down)` 重叠的 bp
   按链方向写入该 anchor 各 bin 的 exposure 矩阵（`bin_span_add`）。用按 TSS 排序的
   坐标 `np.searchsorted` 只取可能重叠的 anchor（查询半径 = `max(window_up, window_down)`）。
3. **pass 2（tf 与 nucleosome 轨道）**：逐行读 BED12，用 blockCount/blockSizes/
   blockStarts 还原每个 footprint 块的 `[start, start+size)`，块中心
   `ctr = start + size // 2`；同时累加全基因组该类块数（不依赖 anchor）。对每个与之
   重叠的 anchor，按「TSS metagene 口径」把 `ctr` 映射成相对偏移并落入 bin，按 class 累加到该
   anchor 的 hits 矩阵；越界偏移丢弃。
4. **写出**：`{sample}.fiberhmm_metagene.tsv` 将各染色体的 hits/exposure 矩阵按 bin 求和（pooled
   全 anchor），计算 `density_per_kb` 与 `fold_vs_genome`（分母为 pass 1/2 得到的
   全基因组密度）；`{sample}.fiberhmm_tss_proximal.tsv` 从同一矩阵截取 `TSS ± proximal`（默认
   `[−100, +100)` 对应 20 个 bin）按 anchor 求和写出（`exposure_win=0` 写 NA）。

#### 两组比较（`bin/compare_metagene.py`）

1. 读两组逐样本 metagene/proximal 表；`metagene_compare.tsv` 把每个 class×bin 的
   hits/exposure/density/fold 并排，末尾 `log2_fold_ratio` = log2(fold₂/fold₁)。
2. 逐 class 取两组共同 anchor（键 = chrom/tss/name/strand），过滤两侧
   `exposure_win ≥ min_exposure`（默认 100 bp；~ 10 个 10-bp bin 的覆盖量，防极低
   覆盖 anchor 的噪声密度）；`n_anchors ≥ 10` 才检验。
3. **pooled 检验**：把两组全部 anchor 的 hits 与 exposure 合并（$\Sigma$ hits /
   $\Sigma$ exposure bp），得到每 bp 率 $p_1, p_2$ 与合并率
   $\bar p = (h_1+h_2)/(e_1+e_2)$，用两比例 z 检验
   $$z=\frac{p_2-p_1}{\sqrt{\bar p(1-\bar p)(1/e_1+1/e_2)}}$$
   （$e$ 以 bp 计），双侧正态 p = `p_pooled`。该检验把全部 bp 当独立观测，
   对极大量 bp 的检验功效很高；数值上反映的是纤维/碱基层面 pooled 率差异。
4. **逐 anchor 配对检验**：对同一 anchor 的密度差 $d_2-d_1$ 做双侧 Wilcoxon 符号秩
   检验（`scipy.stats.wilcoxon(v2, v1)`），`wilcoxon_stat` 为统计量；零差值比例过高或
   非零差值 ≤ 10 时 `p_wilcoxon` 回落为 1.0（无法检验）。`median_diff`/`mean_diff`
   仅作描述。
5. **多重检验**：`q_pooled`、`q_wilcoxon` 分别在所有被检验的 class 间做 Benjamini–
   Hochberg FDR（class 数 ≤ 8，校正幅度有限）；图中的星号用 `q_pooled` 分档
   （`***`<1e-10、`**`<1e-4、`*`<0.05）。
6. **效应方向**：一律 `<g2> − <g1>`（experimental − control），per-class 差、pooled
   差值、百分比、`log2_fold_ratio` 同向。
7. **绘图布局**：按实际存在的 class 数动态排列（每类一个曲线 panel + 末尾一个 bar
   panel，4 列栅格，见「`tss_metagene.{fmt}` 图」），不固定 panel 数、不截断 class。

**统计假设与限制**：
- p/q 的独立单位被当作 bp 或 anchor（而非个体）；同一 TSS 窗口的多个 anchor 可能重叠，
  anchor 间也不完全独立，因此 q 值偏乐观，只用于排序/描述，不能当作个体水平推断。
- 每组 n = 1 只个体时，两组差异同时混有技术/个体因素，只能表述为「两样本在纤维/碱基
  层面上的一致性差异」，不能表述为组间（年龄）效应。
- `fold_vs_genome` 的分母是**本样本自身**的全基因组密度，若两个样本全局可及性/标记率
  不同，fold 的组间差包含全局基线差；需要比较相对背景的差异时优先看 pooled 密度
  差及逐 anchor 检验（及其 q）。
- `tf_gt90` / `long_gt250` 块稀疏，`n_anchors` 可能不足 10（该类不进入检验/bar）；
  `tf_1_10` 等短类受上游召回尺寸下限影响。分箱边界来源、边界效应与「长度分箱≠生物学
  身份」的完整说明见「尺寸分箱的依据与局限」。
- 窗口边缘（`-window_up`/`+window_down` 端 bin）只收半个 footprint 中心，峰形解读以
  TSS ± 内区为主。

生物学意义：Fiber-seq 以 m6A 标记可及 DNA，蛋白占据（核小体、转录因子、Pol II）处
标记缺失形成 protected 片段。上下文感知 HMM 把"序列偏好导致的低标记"与"真实蛋白保护"
区分开，使 TF 尺寸（约 10–30 bp）的足迹可被单分子检出；输出 per-read 足迹与 MSP 可
支撑单分子水平的蛋白占据、启动子可及性与染色质组织分析。TSS 尺寸分群 metagene 进一步
把「不同尺寸的 protected 块」在启动子附近的相对空间分布刻画出来：小尺寸类在 TSS 附近
的富集对应 TF/复合物在启动子的占据，核小体类在下游的 +1 峰对应定相核小体，两者的
样本间差异给出启动子染色质组织差异的直接读数（方法参照 Tullius 2024 Fig 1b 的
metagene 设计）。

## 参考文献

1. Tullius TW, Isaac RS, Dubocanin D, et al. RNA polymerases reshape chromatin
   architecture and couple transcription on individual fibers. Molecular Cell
   84(17):3209–3222.e5, 2024. DOI: 10.1016/j.molcel.2024.08.013（FiberHMM
   原始实现，Zenodo 10.5281/zenodo.13259799；Fig 1b 为 footprint 尺寸分群 TSS
   metagene 口径出处）
2. FiberHMM（上游软件，v3.3.2）：https://github.com/fiberseq/FiberHMM ；
   文档 https://fiberseq.github.io/FiberHMM
3. Fiberseq 子工作流接线：见 `subworkflow/Fiberseq.smk` 与 `modules/fiberseq/README.md`
