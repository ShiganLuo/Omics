# methyl_qc — 甲基化测序质控模块(自研脚本)

汇总每样本 Bismark methylation extractor 覆盖度文件(CpG + 可选 CHH),
计算甲基化测序质控指标(总检测 CpG 数、平均 CpG 甲基化比例、覆盖度
分布四分位数、≥10x CpG 占比、CHH 甲基化率作为亚硫酸氢盐转化效率代理),
输出 TSV 汇总表 + 多格式质控图(覆盖度直方图 + 每样本甲基化柱状图)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `cov_dir` (config,顶层) | 每样本 Bismark 覆盖度文件目录,形态 A 布局:`{cov_dir}/{sample_id}/{sample_id}{cov_suffix}` |
| `cov_suffix` (config,顶层) | CpG 覆盖度文件后缀段(如 `.bismark.cov.gz`) |
| `chh_suffix` (config,顶层,可选) | CHH 覆盖度文件后缀段;空字符串 = 不提供 CHH 文件,输出 CHH 列为 NA |
| `samples` (config) | 样本 ID 列表 |
| `ROOT_DIR` (config) | 项目根目录,定位 `modules/methyl_qc/bin/` 脚本 |
| `outdir` / `logdir` (config) | 输出/日志(多样本规则日志走 `logdir + "/methyl_qc/methyl_qc.log"`) |

Bismark 覆盖度文件格式(6 列,制表符分隔,无表头):
`chr  start(0-based)  end(1-based)  methylation%  count_methylated  count_unmethylated`

### 1.2 输出

```
{outdir}/methyl_qc.tsv              # 每样本质控指标汇总表(TSV)
{outdir}/methyl_qc.<fmt>            # 质控图(<fmt> 取自 formats,默认 png)
```

回执:`{outdir}/methyl_qc.sh`。`methyl_qc_result` 为聚合规则。

TSV 列含义:

| 列 | 含义 |
|---|---|
| `sample_id` | 样本 ID |
| `total_cpgs` | 总检测 CpG 数(覆盖度文件行数) |
| `mean_methylation` | 平均 CpG 甲基化比例(%) |
| `cov_q25` / `cov_q50` / `cov_q75` | 覆盖度 25%/50%/75% 分位数 |
| `pct_cpgs_ge10x` | 覆盖度 ≥10x 的 CpG 占比(%) |
| `chh_methylation_rate` | CHH 甲基化率(%);未提供 CHH 文件时 NA |

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `cov_dir` | — | 必填 | 见输入 |
| `cov_suffix` | — | 必填 | 见输入 |
| `chh_suffix` | — | `""` | 见输入 |
| `Params.methyl_qc.formats` | `--format`(可重复) | `["png"]` | 图片格式(多种同时输出);合法值: png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba(matplotlib 全集) |
| `Params.methyl_qc.dpi` | `--dpi` | 300 | 位图格式分辨率(矢量格式忽略) |
| (threads) | — | 1 | `rule_res("methyl_qc")` 可覆盖 |
| (mem_mb) | — | 8000 | `rule_res("methyl_qc")` 可覆盖 |

自研脚本参数(`methyl_qc.py`):

| 参数 | 默认 | 说明 |
|---|---|---|
| `--samples`(必填) | — | 样本 ID 列表(与 `--cov-files` 平行) |
| `--cov-files`(必填) | — | 每样本 CpG 覆盖度文件路径 |
| `--chh-files`(可选) | None | 每样本 CHH 覆盖度文件路径;缺省时 CHH 列为 NA |
| `--outdir`(必填) | — | 输出目录 |
| `--format`(可重复) | png | 输出格式 |
| `--dpi` | 300 | 位图分辨率 |

直接调用示例(引擎命令,与规则生成的回执一致):

```bash
python modules/methyl_qc/bin/methyl_qc.py \
    --samples s1 s2 \
    --cov-files cov/s1/s1.bismark.cov.gz cov/s2/s2.bismark.cov.gz \
    --chh-files cov/s1/s1.CHH.bismark.cov.gz cov/s2/s2.CHH.bismark.cov.gz \
    --outdir out/ --format png --format pdf --dpi 300
```

## 2. 结果解读

### 图像结构与元件含义

质控图为 1×2 双面板布局:

**左面板 — 覆盖度直方图**
- x 轴:log10(覆盖度),y 轴:CpG 计数
- 每样本一条半透明直方图,颜色按 tab10 调色板循环
- 多样本时右上角显示图例(样本 ID)
- 看图要点:峰位偏左(低覆盖)提示测序深度不足;峰位偏右且窄提示覆盖度均一;多样本曲线叠画便于横向比较批次差异

**右面板 — 每样本平均甲基化柱状图**
- x 轴:样本 ID(45° 旋转),y 轴:平均 CpG 甲基化比例(%)
- 每样本一根柱,颜色与左面板一致
- 柱顶标注数值(保留 1 位小数)
- 看图要点:全基因组平均甲基化比例因物种/组织而异(哺乳动物通常 60–80%);样本间差异过大提示批次效应或样本混淆

## 3. 算法原理与生物学意义

- **总检测 CpG 数**:覆盖度文件行数,反映测序深度与基因组 CpG 密度
- **平均 CpG 甲基化比例**:覆盖度文件第 4 列(methylation%)的算术均值
- **覆盖度四分位数**:覆盖度(count_methylated + count_unmethylated)的 25%/50%/75% 分位数
- **≥10x CpG 占比**:覆盖度 ≥10 的 CpG 占总 CpG 数的百分比,反映有效检测深度
- **CHH 甲基化率**:CHH 覆盖度文件第 4 列的算术均值;CHH 甲基化在哺乳动物中通常极低(<1%),可作为亚硫酸氢盐转化效率的代理指标——转化不完全时 CHH 甲基化率偏高

生物学意义:甲基化测序质控是下游差异甲基化分析(DMR calling)的前提。
覆盖度分布决定哪些 CpG 位点有足够统计功效进入差异检验;平均甲基化
比例反映全基因组甲基化水平,样本间异常偏移提示批次效应或样本混淆;
CHH 甲基化率是亚硫酸氢盐转化效率的直接读数——转化不完全会系统性
高估 CpG 甲基化水平,导致假阳性 DMR。多样本横向比较可识别需要剔除
的低质量样本,保证下游 DMR 分析的可靠性。

## 4. 参考文献

1. methyl_qc.py 为本仓库自研脚本;
   Bismark — https://github.com/FelixKrueger/Bismark
   (Krueger F, Andrews SR. *Bismark: a flexible aligner and methylation
   caller for Bisulfite-Seq applications*. Bioinformatics 27(11):1571-1572,
   2011. DOI: 10.1093/bioinformatics/btr167.)
