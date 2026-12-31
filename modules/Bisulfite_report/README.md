# Bisulfite_report — Bisulfite-seq 甲基化总结报告模块

把 Bisulfite-seq 流程各环节产物（甲基化/覆盖度 QC、性别检查、QC 汇总、
差异甲基化区域 DMR、甲基化提取报告）汇总为一份 PPT 报告 + 一个 Excel
全量数据簿。单规则模块（`generate_report`），引擎为模块私有脚本
`bin/generate_report.py`，环境为 SIF（`env.Bisulfite_report` → report.sif）
或本地 `Bisulfite_report.yaml`。

## 1. 模块输入输出与参数

### 1.1 输入

全部按目录键拼接（形态 A，目录键可由 subworkflow 覆写以适配不同布局）。
**每个输入目录均为可选**：目录不存在时该输入被跳过，引擎对缺失文件
优雅降级（不报错、不中断），报告只汇总实际存在的产物。

| 输入 | 路径模式 | 缺失时行为 |
|---|---|---|
| 甲基化/覆盖度 QC | `{methyl_qc_dir}/methyl_qc.tsv` + 同目录 `methyl_qc.<fmt>` 图 | 跳过甲基化 QC 页/表 |
| 性别检查 | `{sexcheck_dir}/sexcheck.tsv` | 跳过性别检查表 |
| QC 汇总 | `{qc_summary_dir}/qc_summary.tsv` | 跳过 QC 汇总表 |
| 差异甲基化 | `{dmr_dir}/{contrast}/dmc.tsv` + `{dmr_dir}/{contrast}/dmr.tsv`（遍历 dmr 目录下所有对比子目录） | 跳过 DMR 页/表 |
| 甲基化提取报告 | `{methylation_call_dir}/{sample}/*.cytosine_context_summary.txt`（逐样本 MethylDackel 上下文汇总） | 跳过提取报告表 |

默认目录：`methyl_qc_dir={outdir}/QC/methyl_qc`、`sexcheck_dir={outdir}/QC/sexcheck`、
`qc_summary_dir={outdir}/QC/qc_summary`、`dmr_dir={outdir}/results/dmr`、
`methylation_call_dir={outdir}/results/methylation_call`。

### 1.2 输出

```
{outdir}/Bisulfite_report.pptx    # PPT 报告（甲基化 QC、DMR 计数、转化代理说明）
{outdir}/Bisulfite_report.xlsx    # Excel 全量结果数据簿
{outdir}/figures/<name>.<fmt>     # 报告插图独立交付（methyl_qc、dmr_counts、chh_proxy）
{outdir}/figures/manifest.tsv     # 插图文件清单（name<TAB>filename）
```

日志：`{logdir}/Bisulfite_report.log`。

Excel 全量写入、不截断:单 sheet 超过 Excel 行上限(1,048,576 行)时按行
拆续页 `<name>_p2`…;各 sheet 估算体积合计超过单工作簿上限 200 MB 时按序拆
额外工作簿 `<name>_part2.xlsx`…(第一册沿用输出路径)。`SheetIndex`
sheet(sheet / source / workbook)记录每张 sheet 的来源与所在工作簿;`--log`
传日志文件路径(规则传入 log)。

### 1.3 参数

| 参数 | CLI（generate_report.py） | 默认 | 说明 |
|---|---|---|---|
| `samples` | `--samples`（可重复） | `[]` | 样本名（用于流程页样本列表） |
| `methyl_qc_dir` | `--methyl-qc-dir` | 见上 | 甲基化 QC 目录 |
| `sexcheck_dir` | `--sexcheck-dir` | 见上 | 性别检查目录 |
| `qc_summary_dir` | `--qc-summary-dir` | 见上 | QC 汇总目录 |
| `dmr_dir` | `--dmr-dir` | 见上 | DMR 对比目录 |
| `methylation_call_dir` | `--methylation-call-dir` | 见上 | 甲基化提取报告目录 |
| `Params.report.title` | `--title` | `Bisulfite-seq Methylation Report` | 报告标题 |
| `Params.report.subtitle` | `--subtitle` | `""` | 副标题 |
| `Params.report.pipeline` | `--pipeline` | `""` | 流程说明 |
| `Params.report.genome` | `--genome` | `""` | 基因组名 |
| `Params.report.date` | `--date` | `""` | 日期 |
| `Params.report.top_n` | `--top-n` | `5`（json 示例 `20`） | 保留参数（模板兼容） |
| `Params.report.padj_cut` | `--padj-cut` | `0.05` | DMR/DMC 显著性阈值（padj < 阈值计为显著） |
| `Params.report.formats` | `--format`（可重复） | `["png"]` | 图片格式（多种同时输出）；合法值: png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba |
| `ROOT_DIR` | — | — | 拼 `modules/Bisulfite_report/bin/generate_report.py` |

脚本另支持 `--img-dir`（插图独立交付目录，smk 传 `{outdir}/figures`）、
`--excel-output`、`--lang {zh,en}`（默认 `zh`；smk 不传 `--lang`，用默认中文）。
PPT 嵌图始终用 png 副本（`formats` 不含 png 时用临时栅格副本）。环境：
`Bisulfite_report.yaml` / SIF `report.sif`。

直接调用示例（脱离流程）：

```bash
python3 modules/Bisulfite_report/bin/generate_report.py \
  --samples s1 --samples s2 \
  --methyl-qc-dir QC/methyl_qc --sexcheck-dir QC/sexcheck \
  --qc-summary-dir QC/qc_summary --dmr-dir results/dmr \
  --methylation-call-dir results/methylation_call \
  --output Bisulfite_report.pptx --excel-output Bisulfite_report.xlsx \
  --title "Bisulfite-seq Methylation Report" --padj-cut 0.05
```

## 2. 算法原理与生物学意义

纯工具封装（报告生成）：脚本从各模块产物中解析质控与结果指标——
甲基化/覆盖度 QC（逐样本 CpG 总数、平均甲基化、覆盖度分位、≥10x CpG
占比、CHH 甲基化率）、性别检查（X/Y 覆盖度比）、QC 汇总（宽表）、
差异甲基化区域（逐对比 dmc.tsv + dmr.tsv，仅统计显著行）、甲基化提取
报告（逐样本 bismark 上下文汇总）——生成 PPT 叙述性报告与 Excel 全量
数据。结果怎么读：PPT 面向汇报（每模块一页小结）；Excel 面向复核
（逐样本逐表全量）；≥10x CpG 占比低提示覆盖度不足，可能影响 DMR 检出。

**转化效率代理指标（CHH 甲基化率）**：CHH 甲基化率作为亚硫酸氢盐转化
效率的代理指标——CHH 甲基化率越低，提示转化越完全。**局限**：CHH 甲基化
并非转化效率的直接测量，它同时反映不完全转化与真实的非 CpG 甲基化
（在植物、胚胎干细胞、神经元等中 CHH 甲基化是真实的生物学信号）。因此
高 CHH 率可能来自转化不完全，也可能来自真实的非 CpG 甲基化，需结合
spike-in 对照或其他 QC 指标综合判断，不能单独作为转化效率的定量依据。

**生物学意义**：该模块把 Bisulfite-seq 流程的分散产物整合为一份可汇报、
可复核的总结报告。CpG 甲基化水平反映启动子/基因体调控状态；差异甲基化
区域（DMR）刻画样本间甲基化模式变化，是表观遗传调控差异的核心读数；
CHH 甲基化率在哺乳动物中通常很低，其升高既可能提示转化不完全（技术
假象），也可能反映真实的非 CpG 甲基化（生物学信号），报告显式标注该
局限以避免误读。

## 3. 参考文献

1. Krueger F, Andrews SR. Bismark: a flexible aligner and methylation caller
   for Bisulfite-Seq applications. *Bioinformatics* 2011;27(11):1571–1572.
   DOI: 10.1093/bioinformatics/btr167
2. Feng H, Conneely KN, Wu H. A Bayesian hierarchical model to detect
   differentially methylated loci from single nucleotide resolution
   bisulfite sequencing data. *Nucleic Acids Research* 2014;42(8):e69.
   DOI: 10.1093/nar/gku154
3. Akalin A et al. methylKit: a comprehensive R package for the analysis of
   genome-wide DNA methylation profiles. *Genome Biology* 2012;13:R87.
   DOI: 10.1186/gb-2012-13-10-r87
