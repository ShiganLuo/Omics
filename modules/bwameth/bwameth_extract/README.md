# bwameth_extract 子模块说明

对 bwa-meth 比对 BAM 做甲基化提取（`MethylDackel extract`），产出 Bismark 6 列 coverage 格式（`--mergeContext` 每条 CpG/CHG/CHH 一行）的 `.bismark.cov.gz` 文件与按上下文的胞嘧啶汇总表。逐样本规则 `bwameth_extract` + 聚合规则 `bwameth_extract_result`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 | 形态 |
|---|---|---|
| 比对 BAM | `bam_dir` + `bam_suffix` | `{bam_dir}/{sample_id}/{sample_id}{bam_suffix}.bam`；`bam_dir` 缺省回落 `indir`，`bam_suffix` 缺省为空（可消费 raw 或 dedup-marked BAM；MethylDackel 默认忽略 duplicate flag） |
| 参考基因组 FASTA | `genome.fasta` | 原始（未转换）参考 FASTA，作为 `-f` 参数用于确定胞嘧啶上下文与正链坐标 |

### 1.2 输出

以下 `<basename>` = `{sample_id}{bam_suffix}`：

| 输出 | 说明 |
|---|---|
| `{outdir}/{sample_id}/{basename}.bismark.cov.gz` | CpG coverage，Bismark 6 列格式：chrom、start(0-based)、end、甲基化百分比(0–100 整数)、甲基化计数、未甲基化计数；已剔除 `track` 表头行并 gzip 压缩 |
| `{outdir}/{sample_id}/{basename}.{ctx}.bismark.cov.gz` | 非 CpG 上下文 coverage（`ctx` ∈ `Params.bwameth_extract.contexts` 中非 CpG 项，如 `CHG`、`CHH`），格式同上 |
| `{outdir}/{sample_id}/{basename}.cytosine_context_summary.txt` | 逐上下文汇总：表头 `#source context total methylated unmethylated percent_methylated`，每上下文一行（`source=bwameth`） |

路径契约（供 subworkflow 接线）：extract 输出 = `results/methylation_call` outdir，逐样本 cpG coverage `{sample_id}{bam_suffix}.bismark.cov.gz`（下游 methyl_qc / dmr 按 `cov_dir`+`cov_suffix` 读取），逐样本上下文汇总 `{sample_id}{bam_suffix}.cytosine_context_summary.txt`（Bisulfite_report 读取）。

### 1.3 参数

| config 字段 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `Procedure.methyldackel` | `MethylDackel` | `MethylDackel` | 可执行路径 |
| `bam_dir` | — | `indir` | 上游 BAM 目录 |
| `bam_suffix` | — | `""` | BAM 名中缀（如 `.dedup`） |
| `Params.bwameth_extract.contexts` | `--CHG` / `--CHH` | `["CpG"]` | 要提取的上下文（CpG 始终包含；列表含 CHG/CHH 时追加对应旗标并声明输出） |
| `Params.bwameth_extract.ignore` | `--nOT/--nOB/--nCTOT/--nCTOB N,N,N,N` | `0` | 两端各忽略 N bp；0 时省略旗标（RRBS 由 node.py 自动设为 2） |
| `Params.bwameth_extract.extra_args` | 追加到命令 | `null` | 额外 CLI 参数（空格分隔字符串） |

固定旗标：`extract --mergeContext -@ <threads> -o <outdir>/<sample_id>/<basename> <genome.fasta> <bam>`（位置参数顺序：参考 FASTA 在前、sorted BAM 在后）。

直接调用示例：

```bash
MethylDackel extract --mergeContext --CHG --CHH -@ 4 \
    -o outdir/sample1/sample1.dedup /path/to/genome.fa \
    aligned/sample1/sample1.dedup.bam
# 产出 <prefix>_CpG.bedGraph / _CHG.bedGraph / _CHH.bedGraph（首行 track 表头），
# run 块随后 sed 去表头并 gzip 为 .bismark.cov.gz，并生成 cytosine_context_summary.txt
```

## 2. 结果解读

- `{basename}.bismark.cov.gz`：每行一个 CpG（`--mergeContext` 把 CpG 正负链的两个 C 合并为一行，start/end 跨 2 bp），第 4 列为甲基化百分比（`100*meth/(meth+unmeth)` 取整），第 5/6 列为甲基化/未甲基化计数。总覆盖度 = 5+6 列之和。4 列名/口径与 Bismark coverage 文件一致，下游 methyl_qc（≥10x CpG 占比、覆盖度分位、平均甲基化）与 dmr（DSS/methylKit 的 bismarkCoverage 口径）直接读取。
- `{basename}.CHG.bismark.cov.gz` / `.CHH.bismark.cov.gz`：非 CpG 上下文的 per-CpG/CHG 合并行，用于 CHG/CHH 甲基化评估（哺乳动物胚胎/全能性体系常用于非 CpG 甲基化比较）。
- `{basename}.cytosine_context_summary.txt`：各上下文的 methylated/unmethylated 总计数与百分比，供 Bisulfite_report 的甲基化调用汇总表使用。

## 3. 算法原理与生物学意义

参考基因组为未转换序列。对每个比对坐标上的胞嘧啶，MethylDackel 根据参考碱基所在上下文（CpG/CHG/CHH）判断该位点在正链或负链上是 C；然后取该位置所有合格读段的碱基：读段此处为 C（或负链的 G）计为甲基化证据，为 T（或负链的 A）计为未甲基化证据。它与 Bismark 的 XM 串口径等价：二者都利用「亚硫酸氢盐处理下 C 保留、T 来自未甲基化 C」这一事实，只是 MethylDackel 直接读 BAM 的原始序列与参考碱基，而不是预写入 XM 标签。

实现细节（见 MethylDackel 文档）：
- **默认过滤**：MAPQ < 10 的读段、secondary (256)、QC fail (512)、duplicate (1024)、supplementary (2048) 的比对默认忽略；`-q`/`-p` 可调 MAPQ 与碱基质量下限。
- **双端重叠去重**：同一对的 mate 1/mate 2 重叠覆盖同一个胞嘧啶时只计一次（按碱基质量合并，等同于 samtools mpileup 的规则），避免双端重复计数。
- **`--mergeContext`**：把 CpG（或 CHG）两端两个 C 的计数合并为一行、坐标跨 2 bp，得到 per-CpG 指标；否则输出 per-Cytosine。
- **`--nOT/--nOB/--nCTOT/--nCTOB N,N,N,N`**：按每条比对的实际长度从两端各剔除 N bp（`--nOT` 作用于 original top 链等四条链），RRBS 的末端补平偏差用此去除，对应 Bismark 的 `--ignore`。
- **输出格式**：默认即为 Bismark coverage 同款 6 列（chrom、0-based start、end、甲基化百分比、甲基化计数、未甲基化计数），首行 `track type=bedGraph ...` 表头。

**生物学意义**：该模块把比对 BAM 转化为逐 CpG/CHG/CHH 的甲基化定量，是 WGBS/RRBS 甲基化组分析的核心读数。CpG 甲基化水平反映启动子/基因体/增强子调控状态；哺乳动物着床后、种属特异与部分细胞类型（如生殖细胞、全能性转换体系）中 CHG/CHH 非 CpG 甲基化具有独立调控意义。逐样本的分上下文汇总与样本间对比用于观察差异甲基化区域（DMR）与甲基化模式变化。

## 4. 参考文献

- Pedersen BS, Eyring K, De S, Yang IV, Schwartz DA. Fast and accurate alignment of long bisulfite-seq reads. arXiv:1401.1129 (2014). DOI: 10.48550/arXiv.1401.1129
- MethylDackel 源码与文档：https://github.com/dpryan79/MethylDackel
- bwa-meth 文档（推荐搭档）：https://github.com/brentp/bwa-meth
