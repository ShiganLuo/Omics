# RenewalBaseline — 更新区室占比与对照基线增殖负荷图

直接从 scRNAseq 工作流的 auto 注释 h5ad 对象（`{outdir}/common/5_combine_h5ad/<Tissue>/<Tissue>_<counter>_auto.h5ad`）出发，回答两个描述性问题:
(1) 每个组织、每个样本中，落在更新区室细胞类型里的细胞占比是多少（面板 A）；
(2) 在指定的对照组内，各细胞类型的基线增殖负荷（一个增殖基因集的
mean log2(CPM + 1)）分布如何，哪些细胞类型属于更新区室（面板 B）。
模块产出一张双面板图与两张逐值源表，论文 3.3 节图 17
（`fig19_renewal_and_baseline.png`）即由本模块引擎的口径产出。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入(config 键) | 形态与要求 |
|---|---|
| `indir`(顶层键) | combine h5ad 根目录（subworkflow 传上游 `{outdir}/common/5_combine_h5ad`）。引擎按 `<indir>/<tissue>/<tissue>_<counter>_auto.h5ad` 读每组织的 auto 注释 h5ad；`obs` 需含 `sample_id`、`cell_type`、`total_counts`，`raw.X` 为 log1p(normalize_total(target_sum=1e4)) 归一化矩阵，`raw.var` 含 `gene_barcode`（基因名）与 `gene_type`（TE 行标记 `TE`） |
| `tissues`(顶层键) | 组织名列表，顺序 = 面板 x 轴顺序；同时是 `<indir>` 下的子目录名与文件名前缀 |
| `sample_groups`(顶层键) | `group -> [sample id]` 字典（即 `sample_params.sample_groups`，node.py 由 meta 的 `group` 列派生）。样本名与 h5ad `obs.sample_id` 一致；一个样本只能属于一个组 |
| `Params.RenewalBaseline.counter` | h5ad 文件名中的计数工具名（`<tissue>_<counter>_auto.h5ad`，默认 `scTE`） |
| `Params.RenewalBaseline.geneset_gmt` | 含增殖基因集的 GMT（如 `replication_stress_mouse.gmt`，含 `Proliferation load (E2F/G2M, Hallmark)`） |
| `Params.RenewalBaseline.proliferation_set` | 面板 B 使用的基因集名，须在 GMT 中 |
| `Params.RenewalBaseline.baseline_group` | 面板 B 的参照组名，须在 `sample_groups` 中 |
| `Params.RenewalBaseline.renewing_cell_types` | 更新区室定义 `{tissue: [cell type, ...]}`；细胞类型名须与该组织 h5ad `obs.cell_type` 完全一致，缺组织键或空列表 = 该组织无更新区室（图上占比全为 0、标注 `none`） |

规则 `input:` 声明的文件为每组织的 `{tissue}_{counter}_auto.h5ad`
（scanpy_auto 的已声明产物，作上游顺序依赖）与 GMT 文件；缺文件在建 DAG
期即报错，不会跑到一半失败。

**数据要求**：`obs` 必须有 `sample_id`、`cell_type`、`total_counts`；
`raw.X` 必须存在且为 `normalize_total(target_sum=1e4) + log1p` 归一化
（engine 用它还原整数基因计数）；`raw.var.gene_type` 用于把 TE 行从 CPM
分母中排除；`sample_groups` 必须覆盖 h5ad 出现的全部样本（缺样本引擎报错
并点名）；`renewing_cell_types` 列出的细胞类型必须在对应 h5ad 的 obs 里
找到（否则报错并列出可选集合）。

### 1.2 输出

```
{outdir}/{basename}.{fmt}             双面板图，formats 每项一个文件
{outdir}/renewing_compartment_fraction.tsv  面板 A 逐样本源表
{outdir}/baseline_proliferation.tsv   面板 B 逐细胞类型源表
{outdir}/renewal_baseline_figure.sh   回执（无时间戳，每次覆盖）
```

- `renewing_compartment_fraction.tsv` 列：`tissue`、`sample`、`group`、
  `n_total`、`n_renewing`、`pct_renewing`、`renewing_compartment`。
- `baseline_proliferation.tsv` 列：`tissue`、`cell_type`、`sample`、
  `mean_log2cpm`、`n_genes`、`renewing`。
- 日志 `{logdir}/RenewalBaseline/renewal_baseline_figure.log`（本模块为
  多样本规则，subworkflow 把 `logdir` 指到 group 分段）；时间戳回执按
  「命令回执双写」落到 `{OUTDIR_ROOT}/log/cmd/`。

### 1.3 参数

config 位于 `Params.RenewalBaseline`，与引擎 CLI 一一对应：

| config 键 | 引擎 CLI | 模板默认 | 说明 |
|---|---|---|---|
| `indir`(顶层) | `-i/--indir` | `path/to/5_combine_h5ad` | 必填,combine h5ad 根目录 |
| `tissues`(顶层) | `-t/--tissues` | `["TissueA"]` | 必填,组织名及 x 轴顺序 |
| `sample_groups`(顶层) | `-G/--group-samples`(JSON) | `{}` | 必填(流程接线由 `sample_params.sample_groups` 传入),`group -> [samples]` 原生字典形态经 JSON 传入 |
| `counter` | `-c/--counter` | `scTE` | h5ad 文件名中的计数工具名(`<tissue>_<counter>_auto.h5ad`) |
| `geneset_gmt` | `-g/--geneset-gmt` | `path/to/.../replication_stress_mouse.gmt` | 必填,GMT 路径 |
| `proliferation_set` | `-s/--proliferation-set` | `Proliferation load (E2F/G2M, Hallmark)` | 面板 B 基因集名 |
| `renewing_cell_types` | `-r/--renewing-cell-types`(JSON) | `{}` | 更新区室 `{tissue: [cell type]}` |
| `group_order` | `-O/--group-order` | `[]` | 组显示顺序;`[]` 时用 `sample_groups` 键序;非空的组集合必须与 `sample_groups` 完全一致 |
| `group_labels` | `-L/--group-labels`(JSON) | `{}` | 组名下显示标签(如 `WT -> control`);缺项用组名本身 |
| `group_colors` | `-C/--group-colors`(JSON) | `{}` | 组名 -> 颜色;缺项用内置调色板 |
| `baseline_group` | `-b/--baseline-group` | `ctrl` | 必填,面板 B 的参照组 |
| `min_genes` | `-m/--min-genes` | `10` | 该组织 h5ad 的基因集可用基因数下限,低于此数跳过该组织面板 B |
| `seed` | `-e/--seed` | `20261223` | 面板 B 抖动 RNG 种子 |
| `dpi` | `-d/--dpi` | `300` | 位图分辨率 |
| `formats` | `-f/--formats` | `["png"]` | 图件格式列表,多种同时输出 |
| `basename` | `-B/--basename` | `renewal_baseline` | 图文件名前缀 |
| （独立调用可用） | `-l/--log` | — | 日志文件路径(可选);规则调用时不传,由 run 块把 stdout 重定向进规则日志 |

### 1.4 直接调用引擎示例

```
python modules/RenewalBaseline/bin/renewal_baseline.py \
    -i RESULT/common/5_combine_h5ad -c scTE -t Intestine Lung Muscle \
    -g /data/16T/Database/Reference/geneset/replication_stress_mouse.gmt \
    -r '{"Intestine": ["Lgr5 stem cell", "Transit amplifying cell", "Revival stem cell"], "Lung": ["Proliferating cell"], "Muscle": []}' \
    -G '{"WT": ["WT_Intestine", "WT_Lung", "WT_Muscle"], "CKO": ["CKO_Intestine", "CKO_Lung", "CKO_Muscle"]}' \
    -O WT CKO -L '{"WT": "control", "CKO": "ovariectomy"}' \
    -b WT -o RESULT/stability
```

## 2. 核心口径

### 2.1 更新区室占比（面板 A，`pct_renewing`）

更新区室的定义是**转录组代理**（细胞类型标签层面），不是功能性更新速率
测定。给定 `renewing_cell_types[tissue]` 集合 $R_t$：

$$n_{\text{total}}(s) = \sum_{c \in C_t} n_{\text{cells}}(s, c), \qquad
n_{\text{renewing}}(s) = \sum_{c \in R_t} n_{\text{cells}}(s, c)$$

$$\text{pct\_renewing}(s) = \mathrm{round}\left(100 \times
\frac{n_{\text{renewing}}(s)}{n_{\text{total}}(s)},\ 2\right)$$

其中 $s$ 为 h5ad `obs.sample_id`、$C_t$ 为该组织 h5ad 出现的全部细胞类型、
$n_{\text{cells}}(s,c)$ 是 h5ad obs 里该样本该细胞类型的细胞数（逐细胞计数，
不做任何共表达/counts 过滤）。分母是该样本在该组织的**全部细胞**，分子
只在配置的更新区室细胞类型内计数。数值示例：Intestine、WT 样本中
693 / 5,927 = 11.69%（`Lgr5 stem cell + Transit amplifying cell + Revival
stem cell` 三类之和）。该口径与 pseudobulk 表口径的差异见 §4.6。

### 2.2 基线增殖负荷（面板 B，`mean_log2cpm`）

对参照组中每个 (组织, 样本, 细胞类型) 的细胞，从 auto h5ad 的 `raw.X`
逐细胞还原整数基因计数（§4.4），把同组细胞求和后做 CPM 归一化并取 log2：

$$\mathrm{CPM}_g = 10^6 \times \frac{k_g}{N}, \qquad
x_g = \log_2(\mathrm{CPM}_g + 1)$$

其中 $k_g$ 为基因 $g$ 在该 (样本, 细胞类型) 的计数之和（细胞级还原后逐细
胞求和），$N$ 为同单元非 TE 基因计数之和（`gene_type != "TE"`，即 pseudobulk
gene 模式的 CPM 分母口径，见 §4.4）。增殖负荷为基因集 $G$ 内可用基因的算
术平均：

$$\text{load} = \frac{1}{|G_{\text{present}}|}\sum_{g \in G_{\text{present}}} x_g$$

$G_{\text{present}}$ 是 G 与计数表基因列的交集，`n_genes` 即其大小，低于
`min_genes` 的细胞类型被跳过。数值示例：Intestine / B cell 的 198 个基因
均值为 5.07（log2(CPM+1) 单位）。注意该口径与 3.2 节的 z-score 口径不同，
两者不并列比较。

## 3. 结果解读（图像结构与元件含义）

图整体为左右两个面板（默认 10.6 × 4.7 in），左上角加粗 A/B 为面板字母。

- **面板 A（更新区室占比）**：x 轴 = 组织（按 `tissues` 顺序），y 轴 =
  `renewing compartment (% of cells)`。每个样本一个点，位置按组在组织刻度
  上横向偏移（组序由 `group_order` 定，偏移量在 ±0.24 内等距），同组内多
  个样本再在小范围内分开；颜色区分组，图例位于右上角无边框。该面板只看
  占比高低与组间格局，不画连线、不做显著性标注。
- **面板 B（对照基线增殖负荷）**：x 轴 = 组织，y 轴 = `<proliferation_set>
  mean log2(CPM + 1), <baseline_group 的显示标签>`。每个 (组织, 细胞类型)
  一个点：实心 = 该细胞类型属于更新区室（`renewing_cell_types`），空心 =
  其他细胞类型；点按细胞类型字母序在组织刻度附近做固定种子的抖动
  （`seed`），避免重叠。图例位于右上角，区分实心/空心两种含义。
- 看图要点：面板 B 的点集只来自 `baseline_group`；如果参照组只含每组织
  一个样本，每个细胞类型即为一个点。面板 A 的百分比只反映细胞数量占比，
  与面板 B 的转录负荷是两个不同层级（组成层 vs 表达层），不能互相替代。

## 4. 算法原理

### 4.1 输入发现与校验

- `h5ad_path(indir, counter, tissue)`：拼出
  `<indir>/<tissue>/<tissue>_<counter>_auto.h5ad`；文件缺失直接
  `FileNotFoundError` 点名组织与路径。
- `load_tissue_meta()`：打开 h5ad，校验 `obs` 含 `sample_id`、`cell_type`、
  `total_counts` 且 `raw/X` 存在；用 `read_h5_column()` 统一读取三类
  h5ad 列编码（categorical `categories`+`codes`、nullable string
  `mask`+`values`、普通 dataset），读出 obs 三列与 `raw/var/gene_barcode`、
  `raw/var/gene_type`。obs 数组常驻内存（31k–37k 细胞，每组织仅数百 KB），
  不加载完整表达矩阵。
- `observed_cell_types()`：由 `obs.cell_type` 去重得到该组织可选细胞类型集
  合；`resolve_renewing()` 用它校验 `renewing_cell_types` 的每个名字（未知
  名报错并列出可选集合），并去重。
- `sample_to_group()`：把 `{group: [samples]}` 反转为 `{sample: group}`，同名
  样本出现在两个组直接报错；`resolve_groups()` 要求 `group_order` 的每个组
  都在 `sample_groups` 中，数据里出现但未在 `group_order` 的组会在读到数据
  后报错，`baseline_group` 必须在 `sample_groups` 中。

### 4.2 更新区室占比（`compute_renewal_table`）

对每个组织：按 `obs.sample_id` 枚举样本（升序），逐样本掩码
`sample_id == s` 计数 `n_total` / 命中 `renewing_cell_types[tissue]` 的细胞
数 `n_renewing`；百分比 `round(100*n_renewing/n_total, 2)`；
`renewing_compartment` 写成成员列表以 `; ` 连接（无成员为 `none`）。输出
按 `tissues` 顺序、`group_order` 顺序、样本名排序。

### 4.3 基线增殖负荷（`compute_baseline_table`）

- 可用基因：`G_present` = 基因集 ∩ h5ad `raw/var` 基因名（保持 GMT 顺序），
  数量 < `min_genes` 时记录日志并跳过该组织的面板 B。
- 样本筛选：只处理 `group_of[sample_id] == baseline_group` 的细胞行；按
  `(cell_type, sample)` 建组键，每组累计基因集计数向量 **acc** 与非 TE 基因
  计数总和 **N**。
- 组内聚合：对每组 `CPM_g = 10^6 * acc[g] / N`，`logcpm = log2(CPM + 1)`，
  `mean_log2cpm = mean_G(logcpm)`，`n_genes = |G_present|`；`renewing` 标记
  由 `cell_type ∉ renewing_cell_types[tissue]` 取反。输出按 `tissues` 顺序、
  `cell_type` 字母序、样本名排序。

### 4.4 从 auto h5ad 还原基因计数（`reconstruct_counts_row`）

auto h5ad 的 X/layers 只保留 3000 HVG 的整数计数，`layers["counts"]` 只覆盖
被选 HVG（基因集 199 个基因里仅 8–40 个在 HVG 内），无法直接取全基因集；
但 `raw.X` 保留了全基因的 log1p(normalize_total(target_sum=1e4)) 归一化
值。scanpy 流程固定 `sc.pp.normalize_total(adata, target_sum=1e4)` 后
`sc.pp.log1p` 再 `raw = adata.copy()`（`modules/scanpy/bin/scRNAseq.py`
695–698/3994–3996 行），因此对任一非零元素：

$$\text{norm}_{cg} = \exp(\text{raw.X}_{cg}) - 1, \qquad
\hat{k}_{cg} = \mathrm{round}\left(\text{norm}_{cg} \times
\frac{\text{total\_counts}_c}{10^4}\right)$$

其中 $\text{total\_counts}_c$ 是 `obs.total_counts`（该细胞原始 UMI 总
和）。测试验证 $\hat{k}_{cg}$ 与原始整数计数误差均值 $3\times 10^{-7}$、
全部元素 < 0.002；对基因集求和与 pseudobulk 表逐值相等（Intestine WT
B cell 的 198 基因计数完全一致，比值 1.0、最大相对差 0）。CPM 分母 $N$
用同一还原式对 `gene_type != "TE"` 的全部基因求和（与 pseudobulk gene 模式
的 `n_counts` 完全一致）。引擎逐 baseline 细胞只读其 CSR 行切片，按基因集
列查找表累加，避免加载整张 7.6k 万非零元的矩阵。

### 4.5 绘图实现与版面门

- `draw_panel_a`：组偏移 = `linspace(-0.24, 0.24, len(groups))`（单组为
  0）；同组同样本集多行时在 ±0.03 内再等距分开。y 轴上界 =
  `ceil(1.2 × max_pct × 2) / 2`（最大 0 时 1.0），下界 =
  `-round(0.055 × 上界, 1)`；`xlim` 为 `(-0.55, len(tissues)-1+0.55)`。
- `draw_panel_b`：按组织内 `cell_type` 字母序（同样本按 sample）排序后，用
  `np.random.default_rng(seed)` 依组织顺序依次生成
  `uniform(-0.20, 0.20)` 抖动；y 轴范围 = 数据范围向两侧各留 20% 余量（数据
  跨度 0 时 0.5）再按 0.1 向外取整。
- `probe_layout`：保存前对全图文本做两两图框相交检测与画布出界检测（图例
  框与图例文本豁免），有问题直接抛错不出图，保证交付图无文字重叠/截断。

### 4.6 统计口径、适用条件与局限

- 本模块不做假设检验，两张源表均为**描述性统计量**：面板 A 是逐样本计数
  占比（四舍五入 2 位小数），面板 B 是逐 (细胞类型, 样本) 均值，无 p 值/
  星号。组间差异的推断不在本模块范围内；无论文级显著性标注。
- 与 pseudobulk 表口径的差异（直读 auto h5ad 的必然结果）：面板 A 分母是
  h5ad 全部细胞，不经过 pseudobulk 的 `min_cells=30` / `min_counts=1000`
  过滤，因此某一细胞类型在某些样本里细胞很少时仍计入总量（本次实测
  Intestine CKO 8854 vs 旧 8852、E2 9056 vs 9020，Lung/Muscle 亦有差异）；
  面板 B 的 Lung 组织读取的是 auto h5ad 当前指向的 decontaminated 注释
  对象（`7_auto_annotation/Lung/Lung_scTE_decont_auto.h5ad` 符号链接），与
  早期 pseudobulk 表的 Lung 数值不一致（Intestine / Muscle 逐值一致）。
  两套数值不可混引。
- 还原计数的前提：raw.X 必须是 `log1p(normalize_total(target_sum=1e4))`
  且 `obs.total_counts` 为原始 UMI 总和；换流程或改 target_sum 会使还原式
  失效，模块不内置自动探测（`NORM_TARGET_SUM` 常量固定 1e4）。
- 面板 A 的更新区室由细胞类型标签定义，依赖注释口径与数据集的细胞类型命
  名；换数据集须在 config 的 `renewing_cell_types` 重新声明，引擎不内置任
  何数据集身份（样本名、组名、细胞类型列表全部来自配置）。
- 面板 B 的 `mean log2(CPM + 1)` 是基因集内基因的等权平均，基因集存在与否
  由 `geneset_gmt` 决定；n=1 下只反映对照基线的横向比较，不能解释为增殖活
  性或通路激活。

### 4.5 绘图实现与版面门

- `draw_panel_a`：组偏移 = `linspace(-0.24, 0.24, len(groups))`（单组为
  0）；同组同样本集多行时在 ±0.03 内再等距分开。y 轴上界 =
  `ceil(1.2 × max_pct × 2) / 2`（最大 0 时 1.0），下界 =
  `-round(0.055 × 上界, 1)`；`xlim` 为 `(-0.55, len(tissues)-1+0.55)`。
- `draw_panel_b`：按组织内 `cell_type` 字母序排序后，用
  `np.random.default_rng(seed)` 依组织顺序依次生成
  `uniform(-0.20, 0.20)` 抖动；y 轴范围 = 数据范围向两侧各留 20% 余量（数据
  跨度 0 时 0.5）再按 0.1 向外取整。
- `probe_layout`：保存前对全图文本做两两图框相交检测与画布出界检测（图例
  框与图例文本豁免），有问题直接抛错不出图，保证交付图无文字重叠/截断。

### 4.6 统计口径、适用条件与局限

- 本模块不做假设检验，两张源表均为**描述性统计量**：面板 A 是逐样本计数
  占比（四舍五入 2 位小数），面板 B 是逐 (细胞类型) 均值，无 p 值/星号。
  组间差异的推断不在本模块范围内；无论文级显著性标注。
- 每组每组织的生物学重复数通常为 n=1：伪重复合并回单个生物样本（§4.2）
  正是为了不把伪重复当独立重复（pseudoreplication 问题，见 Squair et al.
  2021；Zimmerman et al. 2021）；结论只在描述层面成立。
- 面板 A 的更新区室由细胞类型标签定义，依赖注释口径与数据集的细胞类型命
  名；换数据集须在 config 的 `renewing_cell_types` 重新声明，引擎不内置任
  何数据集身份（样本名、组名、细胞类型列表全部来自配置）。
- 面板 B 的 `mean log2(CPM + 1)` 是基因集内基因的等权平均，基因集存在与否
  由 `geneset_gmt` 决定；n=1 下只反映对照基线的横向比较，不能解释为增殖活
  性测定或通路激活。

### 生物学意义

面板 A 把"组织更新能力"操作化为处于已知更新/增殖细胞类型中的细胞占比：
在肠上皮中这些细胞类型对应 Lgr5+ 干细胞（Barker et al., 2007）、过路增殖
细胞与损伤后出现的 revival stem cell（Ayyaz et al., 2019），肺中对应增殖
细胞，肌肉无此类细胞类型（故占比为 0）。面板 B 用 E2F/G2M 靶基因的
Hallmark 基因集（Liberzon et al., 2015）的基线表达作为对照状态下细胞类型
增殖负荷的转录组读数，并以实心点标出更新区室成员，用于核对占比面板的定
义是否与转录层的增殖特征一致。两面板联合可描述"哪些细胞类型构成组织的
更新区室、其占比在各实验组如何变化、对照状态下这些细胞类型的增殖特征多
高"，只是转录组层面的关联描述，不推断细胞更新的因果机制或通路激活。

## 5. 参考文献

- Barker N, et al. Identification of stem cells in small intestine and colon
  by marker gene Lgr5. *Nature* 2007;449:1003-1007. doi:10.1038/nature06196
- Ayyaz A, et al. Single-cell transcriptomes of the regenerating intestine
  reveal a revival stem cell. *Nature* 2019;569:121-125.
  doi:10.1038/s41586-019-1154-y
- Liberzon A, et al. The Molecular Signatures Database Hallmark gene set
  collection. *Cell Systems* 2015;1:417-425.
  doi:10.1016/j.cels.2015.12.004
- Squair JW, et al. Confronting false discoveries in single-cell differential
  expression. *Nature Communications* 2021;12:5692.
  doi:10.1038/s41467-021-25960-2
- Zimmerman KD, et al. A practical solution to pseudoreplication bias in
  single-cell studies. *Nature Communications* 2021;12:738.
  doi:10.1038/s41467-021-21038-1
- 基因集文件：`/data/16T/Database/Reference/geneset/replication_stress_mouse.gmt`
  （7 模块小鼠 GMT，"Proliferation load (E2F/G2M, Hallmark)" 为其中一项）
