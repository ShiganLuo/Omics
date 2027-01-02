# isoquant — 长读长转录组异构体发现与定量（IsoQuant）

以参考基因组 + 参考注释为骨架，对长读长 RNA（ONT cDNA / direct RNA、PacBio CCS）
做**基于基因组的转录本发现与定量**：外显子/剪接连接/内含子保留计数、多聚腺苷酸位点
预测、已知与**新异构体**（novel isoform）建模，并输出多样本基因/转录本计数与 TPM 矩阵。
作为 LRtranscriptome 流程在 StringTie 之外的第二套定量/发现引擎，弥补 StringTie
`-L` 只做组装/定量、缺少异构体分类与新位点信息的问题。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `upstream_indir` / `indir` (config) | 长读长比对 BAM 目录（上游 minimap2 输出）：`{dir}/{sample_id}/{sample_id}.sorted.bam` 及 `.bai` |
| `samples` (config) | 样本 ID 列表（同时作为 `--labels`） |
| `genome.fasta` (config) | 参考基因组 FASTA（必填） |
| `genome.gtf` (config) | 参考注释 GTF（必填，用于定量与已知/新转录本对比） |
| `outdir` / `logdir` (config) | 输出/日志目录；输出落 `{outdir}/{prefix}/` |

### 1.2 输出（`outdir={workflow outdir}/isoquant`，`prefix=isoquant`）

```
{outdir}/{prefix}/{prefix}.transcript_models.gtf                 # 发现转录本（含新异构体）GTF
{outdir}/{prefix}/{prefix}.extended_annotation.gtf               # 参考注释 + 新转录本合并注释
{outdir}/{prefix}/{prefix}.gene_grouped_file_name_counts.tsv     # 基因计数矩阵（列为样本）
{outdir}/{prefix}/{prefix}.transcript_grouped_file_name_counts.tsv
{outdir}/{prefix}/{prefix}.gene_grouped_file_name_tpm.tsv        # 基因 TPM 矩阵
{outdir}/{prefix}/{prefix}.transcript_grouped_file_name_tpm.tsv
{outdir}/{prefix}/{prefix}.summary_stats.json                    # 运行 QC 统计（比对率/分配/发现数）
```

附带产物（未在 rule 输出声明）：`{prefix}.summary.html`、`{prefix}.read_info.tsv.gz`、
`{prefix}.polyA_prediction.tsv`、按样本的 `splice_junction_counts.tsv` /
`intron_retention_counts.tsv` / `exon_counts.tsv`（需 `exon_quantification`）、
`isoquant.log` 与 gffutils `.db`。

回执：`{outdir}/isoquant_run.sh`；日志 `{logdir}/isoquant_run.log`。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.isoquant.enabled` | — | true | 是否接入本模块（由 subworkflow/node.py 控制） |
| `Params.isoquant.prefix` | `--prefix` | `isoquant` | 输出前缀与子目录名 |
| `Params.isoquant.data_type` | `--data_type` | `nanopore` | `nanopore` / `pacbio_ccs` / `assembly` |
| `Params.isoquant.stranded` | `--stranded` | `none` | `none` / `forward` / `reverse` |
| `Params.isoquant.analysis` | `--analysis` | `quantification transcript_discovery exon_quantification` | 运行的分析项（空格分隔） |
| `Params.isoquant.complete_genedb` | `--complete_genedb` | true | 官方注释（含 gene/transcript feature）时加速 db 构建 |
| `Params.isoquant.fl_data` | `--fl_data` | false | 输入为全长转录本时启用（同时预测 TSS） |
| `Params.isoquant.polya_trimmed` | `--polya_trimmed` | `none` | 读段 polyA 修剪状态（`none`/`stranded`/`all`/`tag:XX`） |
| `Params.isoquant.extra` | 追加 | `""` | 额外 CLI 参数 |
| threads | `--threads` | 16 | `rule_res("isoquant_run")` 可覆盖 |
| mem_mb | — | 32000 | 资源声明（可按输入 BAM 大小缩放） |

直接调用示例（规则回执等价命令）：

```bash
export HOME=/path/.isoquant_home XDG_CONFIG_HOME=/path/.isoquant_home/.config \
       NUMBA_CACHE_DIR=/path/.numba_cache
isoquant --reference genome.fa --genedb annotation.gtf \
    --bam s1.sorted.bam s2.sorted.bam --labels s1 s2 \
    --data_type nanopore --stranded none \
    --analysis quantification transcript_discovery exon_quantification \
    -o output/isoquant --prefix isoquant --threads 16 --complete_genedb
```

## 2. 算法原理与生物学意义

IsoQuant 对每条长读段做剪接感知比对（或直接消费已比对 BAM），将读段的外显子链与
参考注释比较，归入已知转录本或组装成新转录本模型（考虑 polyA 尾、TSS、剪接位点），
再做读段分配、基因/转录本计数与 TPM。`--analysis` 各分项职责：

- `quantification`：基于参考注释的基因/转录本定量（计数与 TPM）；
- `transcript_discovery`：发现已知/新转录本模型，输出 `transcript_models.gtf`；
- `exon_quantification`：外显子、剪接连接（含/跳过）、内含子保留的读段计数；
- 注释存在时同时预测 polyA 位点（`polyA_prediction.tsv`）。

与 StringTie2 `-L` 相比，IsoQuant 直接消费剪接 BAM、明确建模 polyA/TSS 与内含子保留、
输出标准的基因/转录本计数矩阵与 QC 摘要，且支持多样本联合建库（一次运行产生统一
注释 + 每个样本的计数列），因此更适合作为后续转录本水平差异分析（如 DESeq2/SUPPA2）
的输入。

## 3. 参考文献

1. Prjibelski AD, Mikheenko A, Joglekar A, et al.
   *Accurate isoform discovery with IsoQuant using long reads*.
   Nature Biotechnology 41:915-918, 2023. DOI: 10.1038/s41587-022-01565-y.
2. Kovaka S, Zimin AV, Pertea GM, Razavi R, Salzberg SL, Pertea M.
   *Transcriptome assembly from long-read RNA-seq alignments with StringTie2*.
   Genome Biology 20:275, 2019. DOI: 10.1186/s13059-019-1910-9.
