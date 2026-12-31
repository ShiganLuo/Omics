# ATACseq_report — ATAC-seq 质控总结报告模块

把 ATAC-seq 流程各环节产物(FRiP、TSS 富集、片段大小分布、性别检查、
QC 汇总、峰调用、HOMER 注释)汇总为一份 PPT 报告 + 一个 Excel 全量数据簿。
单规则模块(`generate_report`),引擎为模块私有脚本 `bin/generate_report.py`,
环境为 SIF(`env.ATACseq_report` → report.sif)或本地
`ATACseq_report.yaml`。

## 1. 模块输入输出与参数

### 1.1 输入

全部按目录键拼接(形态 A,目录键可由 subworkflow 覆写以适配不同布局)。
所有输入均为可选:缺失的输入在引擎侧优雅跳过,不会导致规则崩溃。

| 输入 | 路径模式 | 可选 |
|---|---|---|
| FRiP QC | `{qc_dir}/{sample}/{sample}.FRiP.txt` | 是 |
| TSS 富集 | `{tssenrich_dir}/TSSenrichment.tsv` | 是 |
| 片段大小 | `{fragment_dir}/fragment/FragmentSize.txt` + 同目录 `FragmentSize.<fmt>` 图(存在时嵌入) | 是 |
| 性别检查 | `{sexcheck_dir}/sexcheck.tsv` | 是 |
| QC 汇总 | `{qc_summary_dir}/qc_summary.tsv` | 是 |
| 峰调用 | `{peaks_dir}/{sample}/{sample}_peaks.narrowPeak` | 是 |
| HOMER 注释 | `{annotation_dir}/{sample}/{sample}_peaks.annotatePeaks.txt` | 是 |

默认目录:`qc_dir={outdir}/QC/3_frip_score`、
`tssenrich_dir={outdir}/QC/tssenrich`、
`fragment_dir={outdir}/QC/fragment_size`、
`sexcheck_dir={outdir}/QC/sexcheck`、
`qc_summary_dir={outdir}/QC/qc_summary`、
`peaks_dir={outdir}/results/peaks`、
`annotation_dir={outdir}/results/annotation`。

DAG 锚定:规则通过 `outfiles`(工作流注册输出清单)锚定到上述目录下的
已注册产物,从而在完整流程中排在上游生产者之后、并在其重跑时失效;
独立运行(`outfiles` 为空)时不声明任何文件输入,缺失输入不会触发
MissingInputException。

### 1.2 输出

```
{outdir}/ATACseq_report.pptx    # PPT 报告(QC 汇总表、片段大小图、注释汇总)
{outdir}/ATACseq_report.xlsx    # Excel 全量结果数据簿
{outdir}/figures/<name>.<fmt>   # 报告插图独立交付(fragment_size、annotation、tss_distance)
{outdir}/figures/manifest.tsv   # 插图文件清单(name<TAB>filename)
```

日志:`{logdir}/ATACseq_report/generate_report.log`。

Excel 全量写入、不截断:单 sheet 超过 Excel 行上限(1,048,576 行)时按行
拆续页 `<name>_p2`…;各 sheet 估算体积合计超过单工作簿上限 200 MB 时按序拆
额外工作簿 `<name>_part2.xlsx`…(第一册沿用输出路径)。`SheetIndex`
sheet(sheet / source / workbook)记录每张 sheet 的来源与所在工作簿;`--log`
传日志文件路径(规则传入 log)。

### 1.3 参数

| 参数 | CLI(generate_report.py) | 默认 | 说明 |
|---|---|---|---|
| `samples` | `--samples`(可重复) | `[]` | 样本名;为空时从 `peaks_dir`/`qc_dir` 子目录自动发现 |
| `qc_dir` | `--qc-dir` | 见上 | FRiP 目录 |
| `tssenrich_dir` | `--tssenrich-dir` | 见上 | TSS 富集目录 |
| `fragment_dir` | `--fragment-dir` | 见上 | 片段大小目录 |
| `sexcheck_dir` | `--sexcheck-dir` | 见上 | 性别检查目录 |
| `qc_summary_dir` | `--qc-summary-dir` | 见上 | QC 汇总目录 |
| `peaks_dir` | `--peaks-dir` | 见上 | 峰调用目录 |
| `annotation_dir` | `--annotation-dir` | 见上 | HOMER 注释目录 |
| `Params.report.generate_report.title` | `--title` | `ATAC-seq QC Report` | 报告标题 |
| `Params.report.generate_report.subtitle` | `--subtitle` | `""` | 副标题 |
| `Params.report.generate_report.pipeline` | `--pipeline` | `""` | 流程说明 |
| `Params.report.generate_report.genome` | `--genome` | `""` | 基因组名 |
| `Params.report.generate_report.date` | `--date` | `""` | 日期 |
| `Params.report.generate_report.top_n` | `--top-n` | `5`(json 示例 `20`) | Top 靶基因取前 N |
| `Params.report.generate_report.formats` | `--format`(可重复) | `["png"]` | 图片格式(多种同时输出);合法值: png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba |
| `ROOT_DIR` | — | — | 拼 `modules/ATACseq_report/bin/generate_report.py` |

脚本另支持 `--img-dir`(插图独立交付目录,smk 传 `{outdir}/figures`)、
`--excel-output`、`--lang {zh,en}`(默认 `zh`;smk 不传 `--lang`,用默认中文)。
PPT 嵌图始终用 png 副本(`formats` 不含 png 时用临时栅格副本)。环境:
`ATACseq_report.yaml` / SIF `report.sif`。

直接调用示例(脱离流程):

```bash
python3 modules/ATACseq_report/bin/generate_report.py \
  --samples s1 --samples s2 \
  --qc-dir QC/3_frip_score --tssenrich-dir QC/tssenrich \
  --fragment-dir QC/fragment_size --sexcheck-dir QC/sexcheck \
  --qc-summary-dir QC/qc_summary \
  --peaks-dir results/peaks --annotation-dir results/annotation \
  --output ATACseq_report.pptx --excel-output ATACseq_report.xlsx \
  --title "ATAC-seq QC Report" --top-n 20
```

## 2. 报告怎么读

PPTX 共 6 页:

| 页 | 内容 | 数据源 |
|---|---|---|
| 1 | 标题页(标题、副标题、流程、日期) | 元信息 |
| 2 | QC 汇总表(FRiP、TSSe + ENCODE 阈值带、Sex call、Peak 数) | FRiP、TSSenrichment、sexcheck、peaks |
| 3 | 片段大小分布(嵌入上游 FragmentSize 图;缺失时由 FragmentSize.txt 现画)+ 每样本中位/均值表 | fragment_size |
| 4 | Peak 注释 — 基因组区域分布(柱状图 + 区域计数表) | HOMER annotatePeaks |
| 5 | 总结与 QC 评估(每样本状态表) | 汇总 |
| 6 | 结论(样本数、总 Peaks、平均 FRiP 卡片 + 迷你表) | 汇总 |

XLSX 逐产物多 sheet:Overview、QC Summary、FRiP、TSSe、Sexcheck、
Fragment Size、Peak Counts、Annotation Region Distribution、Top Genes、
TSS Distance;多样本合并表首列带 sample_id。

## 3. 算法原理与生物学意义

纯工具封装(报告生成):脚本从各模块产物中解析质控与结果指标——
FRiP(峰内读段占比,ATAC 富集核心 QC)、TSSe(TSS 富集分数,ENCODE
mm10 Refseq 阈值带:<10 concerning、10-15 acceptable、>15 ideal)、
性别检查(X/Y 覆盖比)、片段大小分布(核小体周期性)、峰数、HOMER 峰注释
(启动子/外显子/内含子/基因间分布)——生成 PPT 叙述性报告与 Excel 全量
数据。结果怎么读:PPT 面向汇报(每模块一页小结);Excel 面向复核
(逐样本逐表全量);FRiP 低(<20% 量级)或 TSSe 落入 concerning 带
提示文库质量问题,片段大小分布应呈现无核小体区(NFR)与单核小体峰。

**生物学意义:** ATAC-seq 通过 Tn5 转座酶开放染色质切割,片段大小分布
直接反映核小体占位——无核小体区(NFR,<100 bp)对应转录因子结合位点,
单核小体峰(~200 bp)对应核小体保护的 DNA;TSSe 衡量信号在转录起始位点
的富集程度,是文库质量与染色质可及性信噪比的综合指标;FRiP 衡量读段
在峰区域的富集比例,低 FRiP 提示背景噪声高或峰调用过松。三者结合可
在进入下游差异可及性分析前,快速判断文库是否达到 ENCODE 推荐标准。

## 4. 参考文献

1. ENCODE ATAC-seq 标准(TSSe 阈值带:mm10 Refseq,<10 concerning、
   10-15 acceptable、>15 ideal)—— https://www.encodeproject.org/atac-seq/
2. HOMER(annotatePeaks)—— http://homer.ucsd.edu/homer/
3. modules/modules.md「报告模块(_report)」(目录结构、两规则、subworkflow 集成规范)
4. modules/PeakCalling_report(报告房式 pptx 助手与数据收集器蓝本)
