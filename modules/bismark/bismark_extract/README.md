# bismark_extract 子模块说明

对 Bismark BAM 做甲基化提取（`bismark methylation_extractor`），产出逐上下文甲基化报告、bedGraph、coverage 与全基因组胞嘧啶报告。逐样本规则 `bismark_extract` + 聚合规则 `bismark_extract_result`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 | 形态 |
|---|---|---|
| 比对 BAM | `bam_dir` + `bam_suffix` | `{bam_dir}/{sample_id}/{sample_id}{bam_suffix}.bam`；`bam_dir` 缺省回落 `indir`，`bam_suffix` 缺省为空（可消费 raw 或 dedup BAM） |
| 参考基因组 FASTA | `genome.fasta` | 其所在目录作为 `--genome_folder`（`--cytosine_report` 必需） |

### 1.2 输出

以下文件名以 Bismark 文档（options/methylation-extraction.md，OUTPUT 节）为准，`<basename>` = `{sample_id}{bam_suffix}`：

| 输出 | 说明 |
|---|---|
| `{outdir}/{sample_id}/{ctx}_context_{basename}.txt.gz` | 逐上下文甲基化报告（`--comprehensive` 模式；`ctx` ∈ `Params.bismark_extract.contexts`，默认 `CpG`） |
| `{outdir}/{sample_id}/{basename}.bedGraph.gz` | bedGraph（0-based 起始，甲基化百分比） |
| `{outdir}/{sample_id}/{basename}.bismark.cov.gz` | coverage（1-based，含甲基化/未甲基化计数） |
| `{outdir}/{sample_id}/{basename}.CpG_report.txt.gz` | 全基因组 CpG 胞嘧啶报告（1-based，含链、上下文、三核苷酸上下文） |
| `{outdir}/{sample_id}/{basename}.cytosine_context_summary.txt` | 上下文特异性甲基化汇总 |

路径契约（供 subworkflow 接线）：extract 输出 = `results/methylation_call` outdir，逐样本上下文报告文件。

### 1.3 参数

| config 字段 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `Procedure.bismark` | `bismark` | `bismark` | 可执行路径 |
| `bam_dir` | — | `indir` | 上游 BAM 目录 |
| `bam_suffix` | — | `""` | BAM 名中缀（如 `.dedup`） |
| `Params.bismark_extract.ignore` | `--ignore N` | `0` | 忽略 Read 1/单端前 N bp；0 时省略旗标 |
| `Params.bismark_extract.ignore_3prime` | `--ignore_3prime N` | `0` | 忽略 Read 1/单端末 N bp；0 时省略旗标 |
| `Params.bismark_extract.contexts` | — | `["CpG"]` | 声明为输出的上下文报告列表 |
| `Params.bismark_extract.extra_args` | 追加到命令 | `null` | 额外 CLI 参数（空格分隔字符串） |

固定旗标：`--gzip --bedGraph --cytosine_report --comprehensive --multicore <threads> --genome_folder <fasta所在目录> --output_dir <outdir>/<sample_id>`。

直接调用示例：

```bash
bismark methylation_extractor --gzip --bedGraph --cytosine_report --comprehensive \
    --multicore 4 --genome_folder /path/to/genome_dir --output_dir outdir/sample1 \
    outdir/sample1/sample1.dedup.bam
```

## 2. 结果解读

- `{ctx}_context_{basename}.txt.gz`：每行一条胞嘧啶调用（seq-ID、甲基化状态、染色体、位置、甲基化调用字符）。`+` = 甲基化，`-` = 未甲基化。
- `{basename}.bedGraph.gz`：基因组浏览器可直接加载的甲基化百分比轨道。
- `{basename}.bismark.cov.gz`：含甲基化/未甲基化计数，供下游差异甲基化分析。
- `{basename}.CpG_report.txt.gz`：全基因组每个 CpG 的报告（含未覆盖位点，计数为 0）。
- `{basename}.cytosine_context_summary.txt`：按上游 1 bp + 下游 2 bp 上下文汇总的甲基化统计。

## 3. 算法原理与生物学意义

甲基化提取读取 BAM 中每条读段的 XM 甲基化调用串，把每个胞嘧啶的甲基化状态按上下文（CpG/CHG/CHH）分类输出。`--comprehensive` 把四条链的信息合并为按上下文的报告；`--bedGraph` 把调用聚合并按坐标排序为百分比轨道；`--cytosine_report` 结合参考基因组，对基因组上每个 CpG（含未覆盖位点）给出甲基化/未甲基化计数。

**生物学意义**：该模块把比对结果转化为逐胞嘧啶的甲基化定量，是 WGBS/RRBS 甲基化组分析的核心读数。CpG 甲基化水平反映启动子/基因体调控状态；CHG/CHH 甲基化在植物与特定哺乳动物细胞类型中具有独立调控意义。样本间对比可观察差异甲基化区域（DMR）与甲基化模式变化。

## 4. 参考文献

- Krueger F, Andrews SR. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics* 2011;27(11):1571–1572. DOI: 10.1093/bioinformatics/btr167
- Bismark 文档：https://felixkrueger.github.io/Bismark/
