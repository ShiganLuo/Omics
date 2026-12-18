# dmr — 甲基化差异位点(DMC)与差异区域(DMR)调用

对一组 Bismark coverage 文件按对比(contrast)调用 DMC 与 DMR,提供两种引擎:
DSS(默认)与 methylKit。对比方向固定为 对照组 vs 实验组。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `cov_dir` + `cov_suffix` | `{cov_dir}/{sample_id}/{sample_id}{cov_suffix}`:Bismark `methylation_extractor` 的 coverage 文件(`.bismark.cov.gz`) |
| `comparisons` | dict:对比名 → `{control_group_name, experimental_group_name, control_samples, experimental_samples}`(由 node.py `runBisulfite` 从 design/group pairs 生成) |
| `samples` | 参与本流程的全部样本 ID |

### 1.2 输出

```
{outdir}/{contrast}/dmc.tsv                        # 每行一个 CpG:chr, pos, frac_ctrl, frac_exp, diff, pvalue, padj
{outdir}/{contrast}/dmr.tsv                        # 显著 DMR 区域表
{outdir}/{contrast}/{contrast}.volcano.<fmt>       # 火山图(仅显著 DMC)
{outdir}/{contrast}/{contrast}.dmr_summary.<fmt>   # DMR 方向计数条形图(仅显著 DMR)
{outdir}/{contrast}/dmr_<contrast>.sh              # 命令回执
```

`diff = frac_ctrl - frac_exp`:正值 = 实验组低甲基化(hypomethylation)。

### 1.3 参数表(Params.dmr)

| config 键 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `engine` | `--engine` | `dss` | 引擎:`dss`(beta-binomial + 经验贝叶斯)或 `methylkit`(logistic 回归/费舍尔精确) |
| `min_cov` | `--min-cov` | 10 | CpG 最小覆盖度,低于该值丢弃 |
| `padj_cut` | `--padj-cut` | 0.05 | 显著性阈值(DSS:fdr; methylKit:qvalue) |
| `dss.minlen` | `--dss-minlen` | 100 | DMR 最小长度(bp) |
| `dss.mincpg` | `--dss-mincpg` | 3 | DMR 最小 CpG 数 |
| `dss.pct_sig` | `--dss-pct-sig` | 0.8 | DMR 内显著 CpG 比例 |
| `methylkit.correction` | `--methylkit-correction` | SLIM | 多重校正方法(SLIM 或 BH) |
| `methylkit.tiling` | `--methylkit-tiling` | false | 是否用 tiling 窗口(1000bp/步长1000)做区域级检验 |
| `formats` | `--formats` | png | 输出图格式(逗号分隔;png/pdf/svg/ps/tiff/bmp/jpeg) |
| `dpi` | `--dpi` | 300 | 位图分辨率 |

引擎 CLI 旗标以引擎实际 argparse/帮助为准;上表与 `dmr.smk` run 块传参一一对应。

## 2. 结果解读

- **dmc.tsv**:`frac_ctrl/frac_exp` 为两组在覆盖度过滤后的合并甲基化比例(所有样本计数合并后计算);`diff` 正值表示实验组相对对照组低甲基化。显著行 = `padj < padj_cut`。
- **dmr.tsv**:引擎的显著区域判定输出。DSS 引擎列:chr/start/end/nCG/areaStat/diff;methylKit 引擎列:chr/start/end/pvalue/qvalue/meth.diff(meth.diff 单位为百分点,正=实验组低甲基化)。
- **火山图**:x 轴 diff,y 轴 -log10(pvalue),仅绘制通过 `padj_cut` 的 DMC;红=实验组低甲基化,蓝=实验组高甲基化。
- **DMR 汇总图**:显著 DMR 按方向计数。
- **零显著行时**:表格仍完整写出(含表头);图输出的是明确的"no significant results"占位面板(规则 output 声明要求文件存在),不会画任何无数据支撑的图形。
- 图上的 pvalue 在 DSS 引擎下是逐 CpG Wald 检验;在 methylKit 下是回归/费舍尔精确检验。

## 3. 算法原理与生物学意义

- **DSS(默认)**:beta-binomial 分层模型,组内过度离散经对数正态先验做经验贝叶斯收缩;逐 CpG Wald 检验。DMR 判定:连续区间满足 `minlen`、`mincpg` 且 `pct_sig` 比例 CpG 显著。覆盖度与生物学重复一起进入模型,重复数少时收缩更保守。DSS 需要**每组 ≥2 个重复**;任一组无重复时本模块自动回退 methylKit(1v1 费舍尔精确检验)并在日志中说明——新版 DSS 已移除 DSS.single 接口。
- **methylKit**:`methRead`(pipeline=bismarkCoverage)读取 cov 文件 → `filterByCoverage` → `unite` → `calculateDiffMeth`(每组 ≥2 样本走 logistic 回归,1v1 走 fast.fisher)→ `getMethylDiff(qvalue, difference=25)`。显著 DMC 要求甲基化差 ≥25 个百分点且 qvalue < 阈值(tiling 模式在 1000bp 窗口聚合)。多重校正默认 SLIM。
- 组平均甲基化比例与 DMC 表由本模块直接从 cov 计数计算(引擎无关),保证两引擎输出同构。
- **生物学意义**:DMC/DMR 读数连接到顺式调控区的甲基化重编程——启动子/增强子区域的低甲基化常伴随染色质开放与转录上调,高甲基化伴随沉默;样本间对比可定位培养条件或干预引起的表观遗传漂移。本模块只报告甲基化分率差异及其统计显著性,不对靶基因表达或染色质状态作因果结论。

## 4. 参考文献

1. Feng H, Zhou X, Wu H, et al. DSS: Dispersion shrinkage for differential methylation analysis. Nucleic Acids Res. 2014. DOI: 10.1093/nar/gku154
2. Wu H, Wang C, Wu Z, et al. DSS-single: accurate and efficient quantification of WGBS data without replicates. Nucleic Acids Res. 2015. DOI: 10.1093/nar/gkv715
3. Akalin A, Kormaksson M, Li S, et al. methylKit: a comprehensive R package for the analysis of DNA methylation profiles. Genome Biology. 2012. DOI: 10.1186/gb-2012-13-10-r87
