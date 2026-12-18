# sccoda — 细胞类型差异丰度（scCODA）

对两个条件间的细胞类型丰度做贝叶斯 Dirichlet-Multinomial 组成分析
（Büttner et al. 2021, Nat Comm;
https://www.sc-best-practices.org/conditions/compositional/）。每个模块
对应一个原子分析步骤：本模块封装 `bin/sccoda.py`（pertpy scCODA），
由 scRNAseq 子工作流消费。

## 输入

每个 tissue × counter 一份带注释的 h5ad，要求 `obs['sample_id']` 和
`obs['cell_type']` —— 即 `scanpy_auto` 的输出：

```
<outdir>/common/5_combine_h5ad/{tissue}/{tissue}_{counter}_auto.h5ad
```

当该 tissue 配置了聚类注释覆盖（`Params.scanpy.<counter>.auto.cluster_annotations`）时，
本规则还会依赖 `*.auto.h5ad.reannotated` 标记文件，确保绝不会读到
覆盖前的标签集。

## 配置（工作流 config，`Params.sccoda.<counter>`）

| key | 默认 | 含义 |
|---|---|---|
| `enabled` | `false` | 开关；仅当启用时 node.py 才注册报告目标 |
| `compare` | `{}` | JSON 设计 `{tissue: {contrast: entry}}`。`entry` = DESeq2 `group_pairs` 的键（`control_group_name`、`experimental_group_name`、`control_samples`、`experimental_samples`），或 `sample_params.design` 的对比条目（按 `coding` 语义展开；`common.smk::comparison_design(view="native")`）。**多组条目**：显式 `coding: "vs_ref"` 时作为单模型原样交给 scCODA（有序 `groups: [{name, samples}]` 列表，第一组 = scCODA 基准水平，其后每组与基准比较；堆叠图每组画一根连续的柱，该组样本累加进柱中；对比键即输出文件名）；`coding` 为 `consecutive` / `all_pairs` / `helmert`（含缺省 `consecutive`）时按 coding 展开为两两 run，输出键为 `<对比名>.<参照>_vs_检验>`（与 pairwise 视图派生规则一致，前者为参照）。**为空 = 共享 `Params.scanpy.<counter>.scanpy_pseudobulk.compare`**（裸样本名字符串条目，转成单样本 group_pairs）；手填设计优先 |
| `ref_celltype` | `automatic` | scCODA 参考细胞类型 |
| `formula` | `condition` | 设计公式（必须含 `condition`） |
| `credible_threshold` | `0.9` | `is_credible` 的后验阈值 |
| `num_samples` | `2000` | NUTS 后验采样数 |
| `num_warmup` | `500` | NUTS 预热采样数 |
| `formats` | `["png"]` | 同时写出的图片格式（matplotlib savefig 支持集：png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba）；每张图按格式写为 `da/{prefix}_<name>.<fmt>`。CLI `--format`（可重复；`-f` 被 `--formula` 占用） |

仅当 counter 块启用、且至少一个 compare 条目带该 tissue 前缀时，
才注册该 tissue 的报告目标。

## 输出

```
<outdir>/diff/abundance/{tissue}/{counter}/
  compare_design.json                        本次运行消费的设计切片
  sccoda_report.html                         汇总报告（声明产物）
  da/da_sccoda_{contrast}_da.csv              每细胞类型的 log2FC + final_prob
  da/da_sccoda_{contrast}_effects_barplot.png
  da/da_sccoda_{contrast}_stacked_barplot.png
```

`{contrast}` 即设计中的 contrast 键。效应为 log2FC = log2(group / control)；
CSV 的 covariate 列用 `[T.]` 标记非基准组。

`final_prob`（报告里写作 prob）= scCODA 的 Inclusion probability（纳入概率）：NUTS 后验样本中该细胞类型效应非零（占比确实发生变化）的后验概率，由 `get_effect_df()` 的 `Inclusion probability` 列重命名而来（bin/sccoda.py）。`final_prob` 只度量"变没变"的置信度，方向看 `log2FC` 的符号。

判定有两套口径，引用结果时须注明用哪条：

1. **0.9 概率线（本工作流口径）**：`is_credible = final_prob >= credible_threshold`（默认 0.9），低于阈值只算趋势。只看 `final_prob`，不看 FDR。
2. **5% FDR 线（scCODA 内置口径）**：`Final Parameter` 是经贝叶斯 FDR ≤ 5% 选择（Newton et al. 2004 后验概率法）的效应，未过所选阈值的置 0；找不到满足 5% FDR 的阈值时阈值取 1.0、全部置零。`log2FC` 由 `Final Parameter` 向量归一化后取 log2(组/对照)：全置零时全 0，effects barplot 面板显示 "all effects are zero (nothing selected)"；同对比存在非零效应时，被置零的行也可能得到非零 `log2FC`（归一化所致，不代表该行被选中）。

两套口径会分叉：如 ovariectomy_effect 的 Stromal fibroblast `final_prob=0.923` 过 0.9 线（CSV 判 credible），但它是唯一候选、估计 FDR = 7.7% > 5%，`Final Parameter` 被置 0 —— effects barplot 不显示它。堆叠图 ↑/↓ 箭头取 `is_credible and log2FC != 0`（bin/sccoda.py），方向取 `log2FC` 符号，故同样不画箭头。

图表约定：

- **堆叠图（stacked barplot）** —— 无标题；每组一根柱（组内样本累加），
  x 轴刻度标组名。DA 状态：`↑`/`↓` 箭头紧跟在每个细胞类型图例名之后
  （居中于名字所在行，每个箭头无歧义地属于其细胞类型），
  每次比较一个字形，用该次比较的颜色（如蓝色 `↓` = youth vs aged ——
  靠颜色而非位置区分比较，多组对比保持无歧义）。下方 DA 图例把每种颜色
  映射到含义：每次比较一行，用该色的 `↑↓` 字形对作图例句柄（最左，
  与细胞类型色块左对齐），标签为含义（`ctrl vs exp`；↑ = 实验组中更高，
  ↓ = 实验组中更低）。
- **效应图（effects barplot）** —— 无标题；按组顺序每个被比较组一个面板，
  面板内按 log2FC 排序。x 轴标签写明方向（`log2-fold change (youth vs aged)`，
  对照在前）；轴两端标注都相对实验组（`← lower in aged` / `higher in aged →`）。
  不画每细胞类型箭头标记 —— 柱子所在的侧已表明方向。效应全为零的面板
  用显式灰色注记（"all effects are zero (nothing selected)"）代替留白。

报告在所有代码路径上都会写出，包括零 credible 效应的运行。

## CLI（独立运行）

```bash
python modules/sccoda/bin/sccoda.py \
  --h5ad ovaries=/data/16T/luosg/output/luanchao_mulatta/scRNAseq/common/5_combine_h5ad/ovaries/ovaries_scTE_auto.h5ad \
  --compare-json /data/16T/luosg/output/luanchao_mulatta/scRNAseq/diff/abundance/ovaries/scTE/compare_design.json \
  --out-dir /data/16T/luosg/output/luanchao_mulatta/scRNAseq/diff/abundance/ovaries/scTE \
  --ref-celltype automatic --formula condition \
  --credible-threshold 0.9 --num-samples 2000 --num-warmup 500
```

`compare_design.json`（两两对比与多组对比放在同一个设计里）：

```json
{
  "ovaries": {
    "youth_vs_aged": {
      "control_group_name": "youth",
      "experimental_group_name": "aged",
      "control_samples": ["luanchao-21310-10XSC3"],
      "experimental_samples": ["luanchao-11238-10XSC3"]
    },
    "aging_series": {
      "groups": [
        {"name": "youth", "samples": ["s1", "s2"]},
        {"name": "aged", "samples": ["s3", "s4"]}
      ]
    }
  }
}
```

在模块环境内运行：`apptainer exec --bind /data/16T:/data/16T
/data/16T/Database/env/sccoda/sccoda.sif python .../sccoda.py ...`。

## 环境

`sccoda.yaml`（python 3.11、scanpy、pertpy、jax、numpyro）—— 一次性构建为
`/data/16T/Database/env/sccoda/sccoda.sif`，并在工作流 config 的 `env` 映射中
注册为 `"sccoda"`。scanpy 的 SIF 不含 pertpy，因此本模块需要独立镜像。
