# fiberseq/epi_drift — 单纤维 CpG 修饰（5mC/5hmC）表观漂移检验（fig9）

在随机窗口上比较两组样本的"每纤维 CpG 修饰比例"方差（表观漂移），
输出窗口级 TSV、汇总 JSON 与 fig9 风格双面板图（无标题版）。
修饰由 `Params.epi_drift.mod` 列表选择，每个条目各出一套结果：
`"5mC"`（默认）、`"5hmC"`、`"5mC+5hmC"`（两者合并，与 telocen_norm
的 C+m/C+h、G-m/G-h 口径一致）。

来源：`output/luanchao_mulatta/Fiberseq/conclusion_figures/`
的 `plot_fig9_drift.py`（数据部分）+ `plot_fig9_replot.py`（绘图部分）
（已参数化，无硬编码路径/样本）。

## 算法原理

**检验对象**：表观漂移（epigenetic drift）指两组之间"每条 DNA 纤维
修饰水平"离散程度的差异——即第二组方差 / 第一组方差，而非均值差异
（均值差异仅作右面板对照展示，用于区分"方差变大"与"整体修饰水平
位移"两种变化）。

**1. 每纤维修饰比例（per-fiber fraction）**：一条比对上的读（纤维）
在窗口 [s, e) 内 `fraction = marks / cov`。`cov` = 读比对块与窗口
交集的碱基数（`get_blocks`）；覆盖不足窗口长 50% 的纤维剔除——
部分跨越窗口的纤维其比例估计方差极大，会把噪声误判为漂移。
`marks` = MM 标签中 `C+<代码>` / `G-<代码>` 条目解析出的位置落在
窗口内的个数（代码由 `mod` 选择：5mC→m、5hmC→h、合并→mh）。

**2. 窗口抽样**：在通过 `chrom_prefix` + `min_chrom_len` 过滤的
染色体上均匀随机抽 `n_windows` 个 `win` 长窗口，起点距染色体两端
>1 Mb（避开亚端粒区），用 `seed` 的全局 RNG。

**3. 每组统计与抽样控制**：组内多样本纤维先池化；每组纤维数均
≥ `min_fibers` 才保留该窗口（方差估计需要足够样本量）；随后两组
各抽 `subsample` 条再计算——测序深度不均时两组可用纤维数不同，
直接比较会让纤维多的一方方差估计更稳定，固定抽样数消除该偏倚。
每窗口子抽样用 `Random("{seed}:{chrom}:{start}")` 键控，与迭代顺序
无关（原一次性脚本用全局 shuffle，结果依赖顺序）。

**4. 漂移统计量**：每组取纤维比例的样本方差（无偏估计，
`statistics.variance`）；方差比 = `(var_B + 1e-12) / (var_A + 1e-12)`
（加 ε 防零除），图上以 log2 展示，0 = 无漂移；两组方差同时为零的
窗口（无信息）剔除。

**5. 显著性检验（sign test，符号检验）**：`signs` = `var_B > var_A`
的窗口数；H0 = 两方向各占一半（无漂移）。两侧精确二项检验：
`p = 2 · Σ_{i=0..k} C(n,i) / 2^n`，`k = min(signs, n − signs)`，
截断上限 1。效应量 = `median_var_ratio`（全部通过过滤窗口的方差比
中位数，对离群窗口稳健）。检验对象即图上所画的集合本身（通过过滤
的全部窗口），不以其它集合/通路的显著性替代。

**6. 图面板**：左 = log2 方差比直方图，叠加无漂移参考线（x=0 黑线）
与中位线（红虚线，标注中位方差比）；右 = 每窗口 `mean_B − mean_A`
（x 轴）vs log2 方差比（y 轴）散点——方差升高而均值不变 ≈ 纯漂移；
均值同向位移则提示整体修饰水平变化混入。

## 规则

| rule | 输出 |
|---|---|
| `epi_drift` | 每个 mod 条目一套：`epigenetic_drift{tag}_windows.tsv`（chrom/start/end、两组 mean/var）、`epigenetic_drift{tag}.json`（groups、n、signs、sign_test_p、median_var_ratio、params 含 mod）、`epigenetic_drift{tag}.<fmt>`（左：log2 方差比直方图 + 中位线；右：drift vs mean shift 散点）。tag 始终标注修饰类型：`_5mC` / `_5hmC` / `_5mC_5hmC` |
| `epi_drift_result` | 收尾聚合（无产物，登记主要输出供 node.py/DAG 聚合） |

## 输入配置

```json
"inputs": {"epi_drift": {"bam": {"<sample>": "<aligned .fiberseq.fire.sorted.bam>"}}},
"Params": {"epi_drift": {
    "groups": {"youth": ["S1"], "aged": ["S2"]},
    "mod": ["5mC", "5hmC"],
    "chrom_prefix": ""}},
"genome": {"fai_index": "/path/genome.fa.fai"}
```

- `groups` 必须恰好 2 组（键=组标签，值=样本列表；第二组是"被比较"组，
  方差比 = 第二组 / 第一组）。多样本组的纤维合并后再抽样。留空时由
  node.py 从 meta 设计（ctr_/exp_）自动推导，对照在前、实验在后；手工
  配置覆盖推导值。
- 修饰选择：`mod`（list，每条目一套结果；`"5mC"` 默认、`"5hmC"`、
  `"5mC+5hmC"` 合并；CLI 单值 `--mod 5mC`，smk 逐条目调用脚本）。
  只统计 MM 标签里 C+<代码> / G-<代码> 条目（5mC→m、5hmC→h、合并→mh）。
  输出文件基名始终带修饰标注：`_5mC` / `_5hmC` / `_5mC_5hmC` 后缀，
  同目录共存互不覆盖；mod 计入缓存指纹与 summary JSON 的 params。
- 窗口参数：`win`(5000)、`n_windows`(600)、`min_fibers`(20)、
  `subsample`(20)、`seed`(42)、`min_chrom_len`(30Mb)、
  `chrom_prefix`（染色体名前缀过滤，默认 `""` = 不按前缀筛、只按
  `min_chrom_len` 筛；需要按登录号区分时按参考填，如 RefSeq `NC_`、
  GenBank T2T 组装 `CM_`）。
- 出图参数：`formats`（list，默认 `["png"]`，`--format` 可重复、多种同时
  输出）、`dpi`(300，仅位图格式生效)。
- 缓存开关：`force_rerun`(false)。
- 每纤维 CpG 修饰比例 = 窗口内所选 mod 的 marks / 覆盖碱基数；覆盖
  <50% 窗口长的纤维剔除；两组均 ≥min_fibers 才保留，之后各抽 subsample 条。

## RNG 语义

窗口抽样用 `--seed` 的全局 RNG；每窗口的纤维子抽样用
`Random(f"{seed}:{chrom}:{start}")`，与迭代顺序无关（原一次性脚本用全局
RNG shuffle，结果依赖顺序）。同 seed 可复现。

## 计算缓存

窗口计算（大 BAM 逐窗口 fetch）较慢：脚本把「输入文件 path/size/mtime +
计算参数」的指纹和窗口表本身写入输出目录的 `.epi_drift{tag}_stamp.json`
（tag 随 mod：_5mC/_5hmC/_5mC_5hmC，各修饰缓存互不覆盖），指纹命中时从缓存
重放 windows.tsv + summary.json、只重绘图（Snakemake 重跑前会清掉
声明输出，所以缓存自带数据、不依赖产物存在）；`force_rerun`（CLI
`-F/--force-rerun`）强制重算。出图参数（formats/dpi）不参与指纹，改图
不触发重算。

## Pitfalls

- 方差比方向：signs 计数的是"第二组方差 > 第一组方差"的窗口数；
  图 x 轴标签自动携带组名，勿再手写 aged/youth。
- 历史语义修正：早期版本把 MM 标签里所有 C 类条目（含 C+h 等）都计入
  "m5CpG"；现在按 `mod` 过滤（默认仅 C+m / G-m）。mod 已计入缓存指纹，
  旧 stamp 不会误命中，自动重算。纯 5mC 数据结果不变。
- 大 BAM 逐窗口 fetch 较慢（600 窗口串行）；属 IO 密集，threads 参数预留。
