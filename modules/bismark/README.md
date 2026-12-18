# bismark 模块说明

Bismark 亚硫酸氢盐测序（bisulfite sequencing, BS-Seq）比对模块：把经亚硫酸氢盐转化的读段比对到参考基因组，并产出带甲基化调用串（XM tag）的 BAM。父模块含两条规则：`bismark_genome_preparation`（一次性构建转化基因组索引）与 `bismark_align`（逐样本比对）。去重与甲基化提取为子模块 `bismark_dedup/`、`bismark_extract/`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 | 形态 |
|---|---|---|
| 参考基因组 FASTA | `genome.fasta` | 单条或多条 `.fa`/`.fasta`；`Bisulfite_Genome/` 建在其所在目录 |
| 转化基因组索引 | `bismark_genome_preparation` 产物，或 `genome.references.bisulfite_index` 指向的既有索引目录 | `Bisulfite_Genome/CT_conversion/BS_CT.1.bt2` 等 |
| 双端读段 | `paired_samples` 列表 | `{indir}/{sample_id}/{sample_id}_1.fq.gz` + `_2.fq.gz` |
| 单端读段 | `single_samples` 列表 | `{indir}/{sample_id}/{sample_id}.single.fq.gz` |

**既有索引跳过机制**：当 `genome.references.bisulfite_index` 指向一个已含 `Bisulfite_Genome/` 的目录时，subworkflow 不注册 `bismark_genome_preparation` 的输出（该规则不进 DAG），`bismark_align` 直接以该目录为 `--genome`。未配置时，`bismark_align` 依赖 `bismark_genome_preparation` 的产物。

### 1.2 输出

| 规则 | 输出 | 说明 |
|---|---|---|
| `bismark_genome_preparation` | `{outdir}/bisulfite_index.done` + `{fasta所在目录}/Bisulfite_Genome/CT_conversion/BS_CT.1.bt2` | 完成标记 + 真实索引文件（禁用 `directory()`） |
| `bismark_align` | `{outdir}/{sample_id}/{sample_id}.bam` | 比对 BAM（含 XM 甲基化调用串） |
| | `{outdir}/{sample_id}/{sample_id}.bam.bai` | BAM 索引（samtools index） |
| | `{outdir}/{sample_id}/{sample_id}_bismark_report.txt` | 比对报告（SE/PE 报告统一改名为此规范名） |

路径契约（供 subworkflow 接线）：align 输出 = `common/4_bam` outdir，逐样本 `sample_id.bam`。

### 1.3 参数

| config 字段 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `Procedure.bismark_genome_preparation` | `bismark_genome_preparation` | `bismark_genome_preparation` | 基因组准备可执行路径（镜像内为下划线命名） |
| `Procedure.bismark` | `bismark` | `bismark` | 比对可执行路径 |
| `Procedure.samtools` | `samtools` | `samtools` | 索引可执行路径 |
| `Params.bismark.bismark_align.extra_args` | 追加到 `bismark` | `null` | 额外 CLI 参数（空格分隔字符串） |

直接调用示例：

```bash
bismark_genome_preparation --bowtie2 /path/to/genome_dir
bismark --bowtie2 --genome /path/to/genome_dir --multicore 8 \
    --output_dir outdir/sample1 --basename sample1 -1 sample1_1.fq.gz -2 sample1_2.fq.gz
```

## 2. 结果解读

- `{sample_id}.bam`：比对结果，每条读段带 `XM:Z:` 甲基化调用串（大写 = 甲基化 C，小写 = 未甲基化 C；`Z`/`z` = CpG，`X`/`x` = CHG，`H`/`h` = CHH）。供 `bismark_dedup`、`bismark_extract` 消费。
- `{sample_id}_bismark_report.txt`：比对率、链特异性、甲基化调用统计。SE 与 PE 报告统一改名为此规范名，便于下游按固定文件名读取。

## 3. 算法原理与生物学意义

亚硫酸氢盐处理使未甲基化的 C 脱氨为 U（PCR 后读作 T），甲基化的 C 保持不变。普通比对器无法处理这种 C→T 转换，Bismark 采用 4-way 转化基因组策略：把参考基因组分别做 C→T（CT 链）与 G→A（GA 链）转化，再把读段做同样的转化，用 Bowtie2 在转化后的索引上比对，从而把读段定位回原始基因组坐标。比对完成后，Bismark 依据原始读段序列与参考序列的对应关系，在每条读段上生成 XM 甲基化调用串。

**生物学意义**：该模块把 BS-Seq 读段转化为逐胞嘧啶的甲基化状态记录，是 WGBS/RRBS 甲基化组分析的第一步。样本间比对率与链特异性反映文库质量与转化效率；XM 串是后续去重、甲基化提取与差异甲基化分析的基础读数。

## 4. 参考文献

- Krueger F, Andrews SR. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics* 2011;27(11):1571–1572. DOI: 10.1093/bioinformatics/btr167
- Bismark 文档：https://felixkrueger.github.io/Bismark/
