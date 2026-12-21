# bwameth 模块说明

bwa-meth 亚硫酸氢盐测序（bisulfite sequencing, BS-Seq）比对模块：用 bwa mem 在 C→T 转换参考基因组上比对读段，产出坐标排序的 BAM（保留原始未转换读段序列/质量，含 fixmate 的 ms/mc 标签）。父模块含两条规则：`bwameth_index`（一次性构建 C→T 转换参考及其 bwa 索引）与 `bwameth_align`（逐样本比对 + name-sort → fixmate → coordinate-sort）。去重与甲基化提取为子模块 `bwameth_dedup/`、`bwameth_extract/`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 | 形态 |
|---|---|---|
| 参考基因组 FASTA | `genome.fasta` | `.fa`/`.fasta`；其 C→T 转换版 `<fasta>.bwameth.c2t` 及 bwa 索引建在其所在目录 |
| 转换参考索引 | `bwameth_index` 产物 | `<fasta>.bwameth.c2t` + `.amb/.ann/.bwt/.pac/.sa` |
| 双端读段 | `paired_samples` 列表 | `{indir}/{sample_id}/{sample_id}_1.fq.gz` + `_2.fq.gz` |
| 单端读段 | `single_samples` 列表 | `{indir}/{sample_id}/{sample_id}.single.fq.gz` |

**既有索引跳过**：`bwameth_index` 的产物与输入 FASTA 同目录；索引已在盘上（mtime 晚于 FASTA）时该规则被 mtime 触发器跳过，`bwameth_align` 直接使用既有 `<fasta>.bwameth.c2t`。

### 1.2 输出

| 规则 | 输出 | 说明 |
|---|---|---|
| `bwameth_index` | `{outdir}/bwameth_index.done` + `{fasta}.bwameth.c2t` + `.amb/.ann/.bwt/.pac/.sa` | 完成标记 + 转换参考 + bwa 索引文件（全部声明为输出，使 snakemake 结束时统一 touch，满足 bwameth.py 的 `.amb/.sa` 不早于 `.c2t` 时间检查） |
| `bwameth_align` | `{outdir}/{sample_id}/{sample_id}.bam` | 坐标排序 BAM（含 ms/mc 标签） |
| | `{outdir}/{sample_id}/{sample_id}.bam.bai` | BAM 索引（samtools index） |
| | `{outdir}/{sample_id}/{sample_id}_alignment_report.txt` | 比对统计（首行 `Sample: <id>`，其后为 `samtools flagstat` 输出） |

对齐管线：`bwameth.py → samtools view -b → samtools sort -n → samtools fixmate -m → samtools sort -o`（全部经命名管道，不落中间 SAM）。

路径契约（供 subworkflow 接线）：align 输出 = `common/4_bam` outdir，逐样本 `sample_id.bam`。

### 1.3 参数

| config 字段 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `Procedure.bwameth` | `bwameth` | `bwameth.py` | 比对可执行路径（bioconda 包 `bwameth` 提供的入口） |
| `Procedure.samtools` | `samtools` | `samtools` | 排序/索引/统计可执行路径 |
| `Params.bwameth.bwameth_align.extra_args` | 追加到 `bwameth.py` | `null` | 额外 CLI 参数（空格分隔字符串） |

固定参数：`--threads <threads> --reference <genome.fasta>`。

直接调用示例：

```bash
bwameth.py index /path/to/genome.fa
bwameth.py --threads 8 --reference /path/to/genome.fa sample1_1.fq.gz sample1_2.fq.gz \
  | samtools view -b -@ 8 - \
  | samtools sort -n -@ 8 - \
  | samtools fixmate -m -@ 8 - - \
  | samtools sort -@ 8 -o outdir/sample1/sample1.bam -
samtools index outdir/sample1/sample1.bam
```

## 2. 结果解读

- `{sample_id}.bam`：坐标排序 BAM，QNAME 保留原始读段名；bwa-meth 只在对齐流的输入端做转换，输出 BAM 中的读段序列/质量已还原为原始（未转换）序列，mate 方向与配对关系已校正为 FR。含 `ms`/`mc` 标签（来自 fixmate，供 `samtools markdup` 使用）；不写甲基化调用串标签（不同于 bismark 的 XM），甲基化判定由 `bwameth_extract` 直接比较读段碱基与参考碱基完成。供 `bwameth_dedup`、`bwameth_extract`、`sexcheck` 消费。
- `{sample_id}_alignment_report.txt`：`samtools flagstat` 的读段总数、比对率（primary mapped %）、proper pair 比例等；首行 `Sample: <sample_id>` 标明样本。

## 3. 算法原理与生物学意义

亚硫酸氢盐处理使未甲基化的 C 脱氨为 U（PCR 后读作 T），甲基化的 C 保持不变。为在存在 C→T 转换的情况下把读段唯一地定位回基因组，bwa-meth 先把参考基因组所有 C 替换为 T（C→T 转换参考，即 `<fasta>.bwameth.c2t`），同时把读段流式做同样的 C→T 转换后送入 bwa mem（paired-end directional 文库：两条 mate 都按 C→T 转换、比对到同一转换参考）。比对完成后，bwa-meth 依据 bwa 的 `XA`/`XP` 信息把比对坐标还原到正链并把读段的原始序列/质量写回 SAM（read 序列未被转换替换，因此下游工具可以对原始 C/T 差异做甲基化判定）。bwa mem 的软截断与 indel 由 bwa-meth 的 `-L 25 -pCM` 参数组合正确处理。

与 4-way（CT/GA 双端分别转换）策略相比，单参考 C→T 转换配合读段转换把索引规模与比对子任务数减半（一次 bwa mem 调用代替 2~4 个 bowtie2 实例），这是 bwa-meth 速度快、内存占用可控的来源；代价是对非 directional 协议需额外参数（本模块按 directional 协议编写，与 RRBS/WGBS 常规建库一致）。

**生物学意义**：该模块把 BS-Seq 读段还原为基因组坐标上的原始序列与配对信息，是 WGBS/RRBS 甲基化组分析的第一步。比对率与 proper-pair 比例反映文库质量与转化效率；BAM 中的原始序列是下游 MethylDackel 判定每个胞嘧啶甲基化状态（C 保留=甲基化，T=未甲基化）的直接依据。

## 4. 参考文献

- Pedersen BS, Eyring K, De S, Yang IV, Schwartz DA. Fast and accurate alignment of long bisulfite-seq reads. arXiv:1401.1129 (2014). DOI: 10.48550/arXiv.1401.1129
- bwa-meth 源码与文档：https://github.com/brentp/bwa-meth
- Li H, Durbin R. Fast and accurate short read alignment with Burrows-Wheeler transform. *Bioinformatics* 2009;25(14):1754–1760. DOI: 10.1093/bioinformatics/btp324
