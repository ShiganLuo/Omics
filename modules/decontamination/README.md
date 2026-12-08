# decontamination — 单细胞共捕获 / 环境 RNA 去污染模块

对 scRNA-seq 计数矩阵逐细胞估计"来自其它标签细胞群的转录本比例"(共捕获黏附复合体、
环境 RNA 等),并扣减期望污染计数,输出校正矩阵、逐细胞污染比例表与前后验证图。
方法为多项混合模型的简化自建版(DecontX 邻近),推导与局限见 §3。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入(config 键)

| config 键 | 形态 | 说明 |
|---|---|---|
| `tissues` | list | 组织轴;每个 tissue 一个 `decontamination_run` 任务 |
| `counts_h5ad` | dict `{tissue: 路径}` | **必需**:全基因整数 counts h5ad(scanpy merged h5ad;`layers["counts"]` 优先于 X)。既是计数底座也是输出结构模板 |
| `h5ad` | dict `{tissue: 路径}` | **可选**:标注 h5ad(scanpy auto h5ad),提供 obs 标签列;省略则进入**无标注模式**(引擎内 Leiden 聚类作源类别) |
| `Params.decontamination.panels` | dict `{panel: [基因]}` 或 JSON 文件路径 | 验证面板;dict 直传引擎,文件路径则声明为 DAG 输入 |
| `env` | dict | 需含 `"decontamination": <SIF 路径>`(复用 scanpy.sif 时指向 `/data/16T/Database/env/scanpy/scanpy.sif`) |

标注文件只需覆盖 counts 的全部细胞(标签按条码对齐到 counts 行序);样本列优先取
counts 模板的 `sample_key` 列,缺失时回退到标注文件。

### 1.2 输出(`{outdir}/{tissue}/` 下)

| 文件 | 内容 |
|---|---|
| `decontaminated.h5ad` | **与输入 merged h5ad 同构的校正版**(obs/var 原样复制,X = `layers["counts"]` = 校正计数,float32,无 obsm/uns/额外层),可直接顶替 merged 供 scanpy 消费 |
| `table/contamination_per_cell.tsv` | 逐细胞 ρ、同标签 β 和、最大跨标签源(污染信息) |
| `table/contamination_per_cluster.tsv` | 按标签聚合的 ρ 四分位数与主导外部源 |
| `table/panel_stats.tsv` | 标签 × 面板 × 阶段(before/after)的检出率与面板 UMI 统计 |
| `table/umap_coords.tsv` | 逐细胞校正前后 UMAP 坐标 |
| `figure/fig1_contamination_rho.{fmt}` | 各标签 ρ 分布小提琴图 |
| `figure/fig2_umap_before_after.{fmt}` | 校正前后成对 UMAP |
| `figure/fig3_panel_before_after.{fmt}` | 各面板 p50 面板 UMI 前后对比条形图 |
| `run_summary.json` | 参数、输入指纹、EM 收敛、ρ 汇总 |
| `.decontamination_stamp.json` | 缓存戳(输入与参数不变时跳过重算) |

### 1.3 参数表(config ↔ 引擎 CLI ↔ 默认值)

| config 键(`Params.decontamination.*`) | CLI | 默认值 | 说明 |
|---|---|---|---|
| `label_key` | `-k/--label-key` | `cell_type` | 定义标签与源类别的 obs 列(无标注模式忽略,标签为 Leiden cluster) |
| `sample_key` | `-s/--sample-key` | `sample_id` | 样本列(`--per-sample` 与 Harmony 需要) |
| `cluster_resolution` | `-q/--cluster-resolution` | `1.0` | 无标注模式的 Leiden 分辨率 |
| `est_gene_min_umis` | `-g/--est-gene-min-umis` | **必填,无默认** | 基因进入估计集的总 UMI 下限(分析口径值) |
| `min_rho` | `-m/--min-rho` | **必填,无默认** | ρ 低于此值的细胞不校正(分析口径值) |
| `rounding` | `-r/--rounding` | **必填,无默认** | 校正计数定稿方式:`floor`/`round`/`none`(分析口径值) |
| `panels` | `-p/--panels` | **必填,无默认** | 验证面板:`{panel: [基因]}` 内联 JSON 或 JSON 文件 |
| `batch_key` | `-b/--batch-key` | `""`(不整合) | 嵌入阶段 Harmony 批次列 |
| `per_sample` | `-P/--per-sample` | 关(开关) | 源谱按 样本×标签 估计(样本制备层污染建议开启) |
| `min_source_cells` | `-M/--min-source-cells` | `20` | 小于此细胞数的源不建模,其细胞保持不校正 |
| `refit_rounds` | `-R/--refit-rounds` | `2` | 源谱迭代 refit 轮数 |
| `batch_size` | `-B/--batch-size` | `1024` | EM/扣减的批大小(细胞) |
| `max_iter` | `-i/--max-iter` | `200` | EM 迭代上限 |
| `tol` | `-T/--tol` | `1e-6` | EM 收敛阈值(β 最大变化) |
| `n_top_genes` | `-n/--n-top-genes` | `3000` | 嵌入阶段 HVG 数 |
| `n_pcs` | `-C/--n-pcs` | `50` | 嵌入阶段主成分数 |
| `n_neighbors` | `-N/--n-neighbors` | `50` | 嵌入阶段 kNN 邻居数 |
| `min_dist` | `-d/--min-dist` | `0.1` | UMAP min_dist |
| `spread` | `-S/--spread` | `0.8` | UMAP spread |
| `seed` | `-e/--seed` | `0` | 嵌入随机种子(前后两次共用,保证成对可比) |
| `formats` | `-f/--format`(可重复) | `["png"]` | 出图格式,多格式同时输出 |
| `dpi` | `-D/--dpi` | `300` | 位图 dpi |
| — | `-x/--skip-embedding` | 关 | 跳过 UMAP 阶段(仅表) |
| — | `-X/--skip-figures` | 关 | 跳过出图 |
| — | `-F/--force-rerun` | 关 | 忽略缓存戳强制重算 |
| — | `-l/--log` | `""`(仅 stdout) | 日志文件 |

直接调用引擎(scanpy.sif;`est_gene_min_umis/min_rho/rounding/panels` 为分析口径值,示例即 Intestine 试跑取值):

```bash
apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \
  python modules/decontamination/bin/decontamination.py \
  -a <tissue>_scTE_auto.h5ad -c <tissue>_scTE_merged.h5ad \
  -o <outdir>/<tissue> -g 500 -m 0.05 -r floor \
  -p validation_panels.json --per-sample -b sample_id -M 20 \
  -l <outdir>/<tissue>/decontamination.log
```

无标注模式(直接校正原始 merged h5ad):去掉 `-a` 即可,源类别来自引擎内 Leiden
聚类(`-q` 控制分辨率),其余不变:

```bash
apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \
  python modules/decontamination/bin/decontamination.py \
  -c <tissue>_scTE_merged.h5ad \
  -o <outdir>/<tissue> -g 500 -m 0.05 -r floor \
  -p validation_panels.json --per-sample -b sample_id -M 20 -q 1.0 \
  -l <outdir>/<tissue>/decontamination.log
```

经模块运行(run_module,回执双写 + 测试模式):

```bash
run_module.py -m decontamination --config <cfg>.json \
  --target <outdir>/<tissue>/decontaminated.h5ad
run_module.py --test shell -m decontamination --config <cfg>.json
```

## 2. 结果解读(怎么读)

### 2.1 表格列含义

`contamination_per_cell.tsv`(每行一个细胞):

| 列 | 含义 |
|---|---|
| `barcode` / `sample_id` / `label` | 细胞条码与分组 |
| `source_id` | 该细胞所属源类(`label` 或 `sample|label`) |
| `n_umis_total` / `n_umis_est` | 全基因 UMI 总数 / 估计基因集内 UMI 数 |
| `rho` | 第 1 轮估计的污染比例:该细胞转录本中来自**不同标签**源的占比(0–1) |
| `rho_residual` | 末轮 refit 的残余污染比例(校正后仍可扣的量) |
| `beta_same_label` | 混合权重中同标签源之和(= 1 − rho) |
| `top_external_source` / `top_external_frac` | 最大跨标签来源及其权重 |

`contamination_per_cluster.tsv`:按 `label` 聚合的 `rho` 四分位数(q1/median/q3)、
`median_n_umis`、`dominant_external_source`(该标签细胞最常指向的外部源)与
`frac_dominant_median`(指向该源的细胞权重中位数)。**看 ρ 先看本表**:某标签
`rho_median` 明显高于其它标签,才提示该群体受污染重。

`panel_stats.tsv`(标签 × 面板 × 阶段):

| 列 | 含义 |
|---|---|
| `pct_detected` | 面板基因合计 UMI > 0 的细胞百分比 |
| `mean_umi_per_cell` | 逐细胞面板基因合计 UMI 的均值 |
| `p50_panel_umi_per_cell` | 逐细胞面板基因合计 UMI 的中位数("每液滴面板计数 p50") |

`stage=before` 为输入计数,`stage=after` 为校正计数;**before/after 同行对比是
验证口径的核心读法**(见 §2.3)。

### 2.2 图像结构与元件含义

**fig1_contamination_rho**:每标签一个小提琴,按 ρ 中位数降序排;蓝灰色提琴内白色短横线为中位数。
y 轴为污染比例 ρ(0–1)。看图要点:预期"清白"群体的提琴应压在 0 附近;高提琴 = 该
标签液滴携带大量外部转录本。

**fig2_umap_before_after**:左右两面板(左 before、右 after),同一配色(标签名字典序取
tab20)、同一坐标配方与随机种子。点为细胞,颜色为标签;坐标轴 UMAP1/UMAP2 带刻度、
无网格。看图要点:关注被污染群体在 after 面板是否从"宿主"区域移回自己的地盘;
两面板的位移只应发生在被污染群体上,清白群体的布局应保持稳定。

**fig3_panel_before_after**:每个验证面板一个子图;x 轴为标签,蓝(before)/橙(after)
成对条形,纵轴为 p50 面板 UMI/细胞。看图要点:污染面板(如 T 细胞面板)在"宿主"
标签上的橙条应显著低于蓝条;身份面板(如上皮/defensin 面板)在本主标签上的橙条
不应明显塌陷(守护过度扣减)。

### 2.3 验证口径(交付判据)

1. 上皮类标签的 T 面板 `p50_panel_umi_per_cell` 从高位回落到接近 0;
2. T 类标签的 defensin 面板检出率与 p50 回落;
3. fig2 中被污染群体移出宿主区域;
4. 身份面板(本主标签自身 marker)前后基本保留(过度扣减防护)。

### 2.4 h5ad 读法

`decontaminated.h5ad` 与输入 merged h5ad 完全同构:`X` = `layers["counts"]` = 校正
计数(float32),obs/var 原样复制,无 obsm/uns——可直接顶替 merged 供 scanpy
(pseudobulk、auto 注释等 merged 计数契约的下游)消费。污染信息在 `table/` 各表;
校正前/后嵌入坐标在 `table/umap_coords.tsv`。

## 3. 算法原理(怎么算)

### 3.1 源谱(source profile)

源类别 = `label_key` 列(或 `--per-sample` 时的 `sample×label` 组合)。**无标注模式**
(省略 `-a`)下源类别为引擎内对计数矩阵的 Leiden 聚类(normalize → log1p → HVG →
scale → PCA → Harmony → kNN → Leiden,DecontX 无标签时的同款回退),标签列名固定
为 `cluster`。对源 c 的基因比例(多项分布 MLE):

    p_cg = S_cg / N_c,   S_cg = Σ_{i∈c} y_ig,   N_c = Σ_g S_cg

源内细胞数 < `min_source_cells` 的源不建模,其细胞保持不校正(ρ=0)。

**污染的口径是"跨标签"**:同标签兄弟源(如不同样本的同一细胞类型)之间的混合权重
不计为污染——同标签源谱几乎相同,β 在这些不可辨识方向上的劈分是任意的,计入会把
ρ 虚高到 0.5 量级(合成数据实测)。因此

    rho_i = 1 − Σ_{c: label(c) = label(i)} β_ic

### 3.2 逐细胞混合模型与 EM

对细胞 i(计数 y_i,估计基因集 G_est = {g: Σ_i y_ig ≥ est_gene_min_umis}):

    y_i ~ Multinomial(n_i, Σ_c β_ic p_c),  β_i 在单纯形上

E 步(逐基因后验责任):

    r_icg = β_ic p_cg / Σ_d β_id p_dg

M 步:

    β_ic ← β_ic · (Σ_g y_ig p^(i)_cg / d_ig) / n_i,   d_ig = Σ_d β_id p_dg

其中 p^(i) 对细胞 i 的**自身源**取留一(leave-one-out)谱
p^(i)_{c_i g} = (S_{c_i g} − y_ig)/(N_{c_i} − n_i),其余源用全谱——防止细胞
自身的污染计入自身谱而压低 ρ。β 初始化均匀,迭代至 max|Δβ| < tol 或 `max_iter`。
实现为按 `batch_size` 分批的矩阵乘(BLAS 向量化)。

### 3.3 扣减

对全基因计数,细胞 i 的期望污染计数:

    e_ig = n_i · Σ_{c: label(c) ≠ label(i)} β_ic p_cg
    y'_ig = clip(y_ig − e_ig, 0),   rho_i < min_rho 的细胞原样保留

`rounding` 定稿:`floor` 取整、`round` 四舍五入、`none` 保留浮点。
clip 后残余负值截断为 0(截断量记录于 rho_residual 的语义边界,见局限)。

### 3.4 迭代 refit(`refit_rounds`)

源谱本身可能被污染(如 γδ T 源谱带 ambient defensin、Paneth 源谱带 T 块),一轮
扣减后在**校正后计数**上重估源谱与 β,再扣残余,共 `refit_rounds` 轮。每轮只扣
当轮 EM 拟合出的量,不会跨轮重复扣减。报告的 `rho` 为第 1 轮估计(输入数据的污染
比例),`rho_residual` 为末轮残余。

### 3.5 成对嵌入

before/after 各跑一次同一配方(normalize_total 1e4 → log1p → HVG(`n_top_genes`)
→ scale(max_value=10) → PCA(`n_pcs`)→ Harmony(`batch_key`)→ kNN(`n_neighbors`)
→ UMAP(`min_dist`,`spread`)),随机种子同为 `seed`,保证对比受控。Harmony 走
harmonypy 直调(sif 内 scanpy 包装器的 Z_corr 方向缺陷,见 scanpy#3940)。

### 3.6 统计量定义

- `pct_detected`:面板基因合计 UMI > 0 的细胞占比(整数计数口径)。
- `p50_panel_umi_per_cell`:逐细胞"面板基因合计 UMI"取中位数,即每液滴面板计数 p50。
- ρ 四分位数:逐细胞 ρ 的经验分位数(每标签)。

### 3.7 阈值与判定

| 阈值 | 作用 | 判定 |
|---|---|---|
| `est_gene_min_umis` | 估计基因集准入 | 过滤低计数噪声基因;不影响扣减基因集(扣减在全基因上) |
| `min_rho` | 校正准入 | 低于阈值不动,避免在清白细胞上反复扣减引入伪影 |
| `min_source_cells` | 源准入 | 小源谱噪声大,不建模 |
| `tol`/`max_iter` | EM 收敛 | 同标签不可辨识方向上 β 会轻微游走,不影响跨标签 ρ 与扣减 |

### 3.8 局限(方法学引用时应如实注明)

1. **ρ 系统性低估**(合成数据验证:真值 0.25 的细胞估计约 0.1–0.15):源谱含其
   自身细胞的污染,留一只能去掉单细胞贡献;refit 轮次可部分补偿。低估方向安全
   (欠校正优于过校正)。
2. **共表达基因可能被扣减**:若两个细胞类型真实共享某基因,跨标签扣减会削去部分
   真实信号——由验证口径 4(身份面板保留)守护,建议每次运行都核对面板表。
3. clip 截断使重度污染细胞的低表达基因可能整体归零,属模型的非负截断近似。
4. 无空液滴矩阵时无法用 SoupX/CellBender 金标准校准(本项目 cellranger
   raw_feature_bc_matrix 已清理);示踪基因 ρ 交叉验证法见
   `modules/scanpy/ambient_rna_estimation.md`。
5. 模型假定污染为"其它标签细胞的完整转录组块"或其混合;游离 soup 与共捕获复合体
   在矩阵上不可区分,处理方式相同。

## 4. 参考文献

1. Yang S, et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biology. 2020;21(1):57. doi:10.1186/s13059-020-1950-6. (本模块混合模型的参照方法)
2. Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. GigaScience. 2020;9(12):giaa151. doi:10.1093/gigascience/giaa151.
3. Fleming SJ, et al. Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. Nature Methods. 2023. doi:10.1038/s41592-023-01943-7.
4. Lun ATL, et al. EmptyDrops: distinguishing cells from empty droplets in droplet-based single-cell RNA sequencing data. Genome Biology. 2019. doi:10.1186/s13059-019-1662-y.
5. Cargnelli CB, Nielsen JV, Madsen JGS. Benchmarking computational decontamination of ambient RNA. Frontiers in Bioinformatics. 2026;6:1844838. doi:10.3389/fbinf.2026.1844838.
6. Wolf FA, et al. SCANPY: large-scale single-cell gene expression data analysis. Genome Biology. 2018;19(1):15. doi:10.1186/s13059-018-1395-0. (嵌入配方)
7. Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nature Methods. 2019;16(12):1289–1296. doi:10.1038/s41592-019-0619-0. (批次整合)

运行环境:scanpy.sif(`/data/16T/Database/env/scanpy/scanpy.sif`,经 `env` 显式映射复用;
依赖探针:numpy/scipy/pandas/matplotlib/anndata/scanpy/harmonypy 全部可导入,bin 脚本冒烟通过)。
