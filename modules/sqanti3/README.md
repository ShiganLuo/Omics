# sqanti3 — 长读长转录组异构体分类与质控（SQANTI3 QC）

对长读长转录本模型 GTF（IsoQuant/`transcript_models.gtf` 或 StringTie 合并 GTF）
做 SQANTI3 质量控制和结构分类：与参考注释比对，将每个转录本归类为
**FSM**（full splice match）、**ISM**（incomplete splice match）、
**NIC**（novel in catalog）、**NNC**（novel not in catalog）等类别，并计算
剪接位点（canonical/non-canonical）、polyA 信号、TTS、ORF 等 QC 指标，
输出分类表、修正 GTF/FASTA 与 junction 表（可选 HTML/PDF 报告）。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `transcripts_gtf` (config) | 待分类的转录本 GTF（如 IsoQuant `isoquant.transcript_models.gtf`） |
| `genome.gtf` (config) | 参考注释 GTF（必填） |
| `genome.fasta` (config) | 参考基因组 FASTA（必填） |

### 1.2 输出（`{outdir}/{prefix}_*`）

```
{outdir}/{prefix}_classification.txt   # 每个转录本的分类与 QC 指标表
{outdir}/{prefix}_corrected.gtf        # 修正后的转录本 GT F
{outdir}/{prefix}_corrected.fasta      # 转录本基因组序列 FASTA
{outdir}/{prefix}_junctions.txt        # 剪接连接与覆盖明细
```

附带产物：`{prefix}_report.html`（或 pdf，`--report` 控制）；回执
`{outdir}/sqanti3_qc.sh`，日志 `{logdir}/sqanti3_qc.log`。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.sqanti3.enabled` | — | true | 是否接入本模块 |
| `Params.sqanti3.prefix` | `-o` | `sqanti3` | 输出前缀 |
| `Params.sqanti3.report` | `--report` | `html` | `html`/`pdf`/`both`/`skip` |
| `Params.sqanti3.include_ORF` | `--include_ORF` | false | 是否做 TransDecoder2 ORF 预测 |
| `Params.sqanti3.lenient` | `--lenient` | false | lenient 模式（减少报错） |
| `Params.sqanti3.extra` | 追加 | `""` | 额外 CLI 参数（如 `--CAGE_peak`、`--polyA_motif_list`） |
| `Params.sqanti3.transcripts_gtf` | `--isoforms` | IsoQuant 输出 | 可覆盖输入 GTF 路径 |
| threads | `-t/--cpus` | 8 | 线程数 |
| mem_mb | — | 32000 | 资源声明 |

直接调用示例（规则回执等价命令）：

```bash
sqanti3_qc.py --isoforms isoquant.transcript_models.gtf \
    --refGTF gencode.gtf --refFasta genome.fa \
    -o sqanti3 -d output/sqanti3 -t 8 --report html
```

## 2. 算法原理与生物学意义

SQANTI3 将长读长转录本的外显子链与参考注释的已知剪接位点匹配，定义结构类别：
- **FSM**：所有剪接位点与已知转录本一致（可区分 known/novel 组合）；
- **ISM**：剪接位点是已知的但转录本不完整（缺少 5'/3' 端外显子）；
- **NIC**：已知剪接位点的新组合（novel in catalog）；
- **NNC**：包含至少一个新剪接位点（novel not in catalog）；
此外还报告内含子保留、非经典剪接、低覆盖等亚类。QC 指标（junctions 的 canonical
比例、polyA 信号/TTS、ORF 长度与 p-Sauron 评分）用于过滤低质量新异构体，
`_corrected.gtf` 可作为下游定量/差异异构体分析的过滤后注释。

## 3. 参考文献

1. Pardo-Palacios FJ, Arzalluz-Luque A, Kondratova L, et al.
   *SQANTI3: curation of long-read transcriptomes for accurate identification of
   known and novel isoforms*. Nature Methods 21:793-797, 2024.
   DOI: 10.1038/s41592-024-02229-2.
2. Tardaguila M, et al. *SQANTI: extensive characterization of long-read
   transcript sequences for quality control in full-length transcriptome
   identification and quantification*. Genome Research 28:396-411, 2018.
