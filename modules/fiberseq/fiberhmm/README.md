# fiberseq/fiberhmm — FiberHMM 单分子足迹调用子模块

C 形态子模块（规则 `fiberhmm_call`（单样本）、`fiberhmm_extract`（单样本）、
`fiberhmm_result`（聚合））。封装 FiberHMM 3.3.2（Tullius et al., Mol Cell
2024 论文方法的上游实现，PyPI `fiberhmm`），在已比对的 Fiber-seq BAM 上做
per-read 足迹调用（两状态 HMM + 核小体/TF 召回），写出带 `MA`/`AQ` 标签的
called BAM、bounded QC 报告与四类 BED12 轨道。已接入 Fiberseq.smk
（`Fiberseq_fiberhmm_call`/`Fiberseq_fiberhmm_extract`/`Fiberseq_fiberhmm_result`）：
输入 BAM 由 subworkflow 从 `common/3_align_bam/{sample}/{sample}.fiberseq.fire.sorted.bam`
注入（`inputs.fiberhmm.bam`），用户配置键为 `Params.fiberhmm`；**默认关闭**
（`Params.fiberhmm.enabled=false`，需显式置 true 启用），node.py 与
subworkflow 用同一谓词：未启用时既不注册输出、也不注册
`Fiberseq_fiberhmm_*` 规则（缺 `Params.fiberhmm` 键的旧配置同样默认关闭）。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `inputs.fiberhmm.bam` | 逐样本字典 `{sample_id: path}`；已坐标排序并索引的 Fiber-seq 比对 BAM，须带 `MM`/`ML` m6A 标签（PacBio `A+a` 与 `T-a` 通道；SPRQ 在机标注或 `ft predict-m6a` 产出均可）。`fiberhmm_extract` 的输入是 `fiberhmm_call` 的 called BAM，不需额外输入 |

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.fiberhmm.bam                  # MA/AQ 标注的 called BAM
{outdir}/{sample_id}/{sample_id}.fiberhmm.bam.bai
{outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.tsv            # 一行 scorecard
{outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.json           # 完整 QC 指标
{outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.curves.json    # 图上曲线数据
{outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.png
{outdir}/{sample_id}/qc/{sample_id}.fiberhmm.qc.pdf
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_nucleosome.bed.gz
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_msp.bed.gz
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_tf.bed.gz
{outdir}/{sample_id}/tracks/{sample_id}.fiberhmm_m6a.bed.gz
```

BED 轨道为 BED12、一行一 read 一特征类型（`fiberhmm-extract --bed-only` 后由
`bgzip` 压缩）；某类型无特征时写空 bgzf，保证声明输出始终存在。日志：
`{logdir}/{sample_id}/fiberhmm_call.log`、`fiberhmm_extract.log`；命令回执双写
（`log/cmd/` 带时间戳副本 + outdir 下无时间戳副本）。容器为只读 SIF，回执脚本
把 `NUMBA_CACHE_DIR`/`MPLCONFIGDIR` 指向 `${TMPDIR:-/tmp}/fiberhmm_*` 并先创建
目录（否则 numba 默认缓存落在只读 site-packages 旁会报错）。

### 1.3 参数（用户侧 `Params.fiberhmm.*`，模块内映射 `Params.fiberseq_fiberhmm`）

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

直接调用示例（等价引擎命令）：

```bash
fiberhmm-call -i aligned.bam -o S1.fiberhmm.bam --enzyme hia5 --seq pacbio \
  -c 16 --min-read-length 1000 --min-mapq 0 --region-parallel --region-size 10000000
fiberhmm-extract -i S1.fiberhmm.bam -o tracks -c 4 --bed-only \
  --nucleosome --msp --tf --m6a --min-tq 50 --min-mapq 0
```

## 2. 核心口径

- **footprint**：两状态 HMM（protected / accessible）Viterbi 解码后，protected
  状态的每个连续 run 即一个 footprint。
- **nucleosome / msp**：长度 ≥ `--nuc-min-size`（默认 85 bp）的 footprint 为
  核小体尺寸，之间 accessible 的连续段为 MSP（methylase-sensitive patch）。
- **tf**：短于 `--unify-threshold`（90 bp）的 footprint 进入 TF 召回，以
  likelihood-ratio 判定；质量字节 $tq = \min(255, \mathrm{round}(\mathrm{LLR} \times 10))$，
  `--min-tq 50` 对应 LLR ≥ 5 nats。
- **QC 指标**（`qc.tsv`/`qc.json`）：`median_signal_rate`（每 read 标记率中位数）、
  `nrl_bp`/`periodicity_ac`（标记间距自相关核小体重复长与峰强）、
  `median_msp_rate`（in-MSP 标记率 = 效率）、`median_outside_msp_rate`
  （outside-MSP 标记率 = 背景）、`msp_to_outside_ratio`、
  `n_nucleosomes`/`median_nucleosome_bp`/`n_tf_footprints` 等。整体判读
  `overall_status` 由 in-MSP 效率、outside-MSP 背景与周期性合成（`verdict_basis`）。
- **BED12 行**：一行一 read 一类型；`name` = read 名、`strand` = 比对链、
  `score` = 该 read 该类型特征质量字节的均值（tf 为 `tq` 均值）；块结构即
  该 read 上该类型的各个特征区间。

## 3. 结果解读

- **called BAM**：记录原 read 并附加 `MA`（分子坐标注释组：`nuc`/`msp`/`tf`）
  与 `AQ` 质量字节；`@PG` 记录全部有效参数与 FiberHMM 版本。下游 fibertools
  (`ft` ≥0.13) 与 FIRE/FiberBrowser 可直接读 `MA`。
- **QC 报告图**（`fiberhmm.qc.{png,pdf}`）：一页式 scorecard，自上而下为
  总评（PASS/WARN/FAIL + 分数）、signal rate、核小体周期性（NRL/AC 与参考
  phasogram 对照）、in-MSP/outside-MSP 状态率、footprint 尺寸分布与重复分子
  信息；图数据在 `.qc.curves.json`，可重绘。QC 采用有界随机窗口抽样（默认
  2000 条 read），`whole_bam_scanned=false`，不是全 BAM 统计。
- **tracks**：四类 BED12 可作 UCSC 浏览器轨道或送下游区间统计；`nucleosome`
  = 核小体保护区间、`msp` = 可及段、`tf` = TF/Pol II 尺寸足迹、`m6a` = m6A
  位点。
- 读图/读表要点：`overall_status` 的 `FAIL` 多由背景标记率高或周期性弱驱动
  （见 `qc.json` 的 `efficiency`/`background`/`periodicity` 分项），属库质量
  提示，不否定单分子 footprint 调用本身；样本间比较应使用同一 FiberHMM 版本
  与模型的输出。

## 4. 算法原理与生物学意义

1. **序列上下文 emission**：对每个目标碱基（PacBio 为 read 正链 A 与反链
   T），取 read 自身序列左右各 $k=3$ 个碱基组成 7-mer（共 $4^6=4096$ 个上下文
   码），每个上下文各有两个观测符号（标记/未标记）；emission 概率由对照数据
   估计（可及对照 = 去染色质化 gDNA 的甲基化频率，不可及对照 = no-Hia5 数据），
   随附 `hia5`/`pacbio` 模型即论文所用对照表。
2. **两状态 HMM**：上下文相关 emission + 学习的转移/初始概率，Viterbi 解码
   得 protected/accessible 状态路径；`--edge-trim 10` 屏蔽 read 两端不可靠区；
   读长 < `--min-read-length`、MAPQ < `--min-mapq` 或无可观测碱基的 read 原样
   透传（不写 call 标签），输出保留全部输入记录。
3. **核小体召回**（默认开）与 **TF 召回**：对长度 ≥85 bp 的 footprint 查找
   内部可及段以拆分过度合并的核小体并细化边界；对短区间用 LLR 框架在可及段
   内召回 TF 尺寸足迹。可用 `fiberhmm-call --hmm-only` 关闭召回（本模块未暴露）。
4. **区域并行**：按 `--region-size` 切分基因组，每个区间一个 worker，结果按
   坐标合并并索引；中断后可用 `--resume` 续跑（本模块未暴露，规则失败后
   snakemake 重跑会从头开始）。

与论文（Tullius 2024 STAR Methods）的对应：论文自建 hmmlearn v0.2.5 的
FiberHMM 两状态 HMM + ±3 bp 上下文 emission，本模块即该方法的现行上游实现
（emission 表与召回流程随 3.x 版本更新，模型与版本由 `@PG` 记录）。

生物学意义：Fiber-seq 以 m6A 标记可及 DNA，蛋白占据（核小体、转录因子、Pol II）
处标记缺失形成 protected 片段。上下文感知 HMM 把"序列偏好导致的低标记"与
"真实蛋白保护"区分开，使 TF 尺寸（约 10–30 bp）的足迹可被单分子检出；输出
的 per-read 足迹与 MSP 可支撑单分子水平的蛋白占据、启动子可及性与染色质
组织分析，以及样本间的占据格局比较。

## 5. 参考文献

1. Tullius TW, Isaac RS, Dubocanin D, et al. RNA polymerases reshape chromatin
   architecture and couple transcription on individual fibers. Molecular Cell
   84(17):3209–3222.e5, 2024. DOI: 10.1016/j.molcel.2024.08.013（FiberHMM
   原始实现，Zenodo 10.5281/zenodo.13259799）
2. FiberHMM（上游软件，v3.3.2）：https://github.com/fiberseq/FiberHMM ；
   文档 https://fiberseq.github.io/FiberHMM
3. 家族输入契约与输出布局：见 `modules/fiberseq/README.md`
