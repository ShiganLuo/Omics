# Deconvolution — bulk RNA-seq 表达解卷积模块

把 bulk RNA-seq 计数矩阵解卷积为「细胞状态比例」与「各状态表达谱」:输入状态签名
(数值矩阵或 marker 基因集)与计数矩阵,输出每样本状态比例、每个状态(纯极点)的
表达谱、状态间对比,以及比例/状态谱/marker 三张图。默认签名回答
「增殖细胞状态 vs 非增殖细胞状态」,换签名即可回答任意两状态(或多状态)问题。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入

| 文件 | config 键 | 形态要求 | 路径由谁给 |
|---|---|---|---|
| 基因计数矩阵 | `counts_matrix` | TSV:`#` 注释行跳过;featureCounts 布局(`Geneid Chr Start End Strand Length` + BAM 路径样本列)或普通矩阵(第一列基因 + 样本列)。样本列按「列 basename 去掉 `.bam` = 样本 ID」匹配 | 直接写绝对路径 |
| 状态签名(二选一) | `Params.Deconvolution.signature` | 数值 TSV:第一列基因,其余每列一个 state(非负数值) | 直接写绝对路径 |
| 状态签名(二选一) | `Params.Deconvolution.signature_gmt` | GMT:每行一个 state,行名 = state 名,第 2 列描述,其后为成员基因 | 直接写绝对路径 |
| 基因名映射 | `Params.Deconvolution.gene_names` | TSV 前两列 `gene_id gene_name`(可选;基因 ID 与签名基因名不同空间时必须给) | 直接写绝对路径 |

签名文件的**列序/行序即 state 顺序**(数据自带顺序,引擎不查表)。两个签名键只能
填一个;都不填或都填,建图期/引擎都会报错。本次交付的默认签名:

- `/data/16T/Database/Reference/geneset/proliferation_states_mouse.gmt`
  - `proliferative`(322 基因)= MSigDB Hallmark 小鼠 `E2F_TARGETS` ∪ `G2M_CHECKPOINT`
    (取自 `geneset/hallmark_mouse.gmt`,Liberzon 2015;去掉 MITOTIC_SPINDLE 以避免
    高表达骨架基因稀释特异性)
  - `non_proliferative`(20 基因)= 手工整理的静息/G0 marker(Coller 2006 静息诱导
    基因 + 经典 CDK 抑制因子):Cdkn1a, Cdkn1b, Cdkn2b, G0s2, Btg1, Btg2, Tsc22d1,
    Klf2, Klf4, Nupr1, Zfp36l1, Trib1, Socs2, Cish, Spry2, Mllt3, Gadd45a, Gadd45b,
    Rbl2, Ccng2。**此列表是可替换的分析口径**,换成你认可的静息签名后重跑即可。
- 基因名映射 `/data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.gene_id2name.tsv`
  (78,334 条),由 GTF(gencode.vM38.primary_assembly.basic.annotation.gtf)派生,
  与 DESeq2 模块 `gene_id2name.py` 的缓存一致。

### 1.2 输出(均在 `outdir` 下)

| 文件 | 内容 |
|---|---|
| `fractions.tsv` | 每样本状态比例 + 拟合统计(见 §2.1) |
| `state_expression.tsv` | 全局状态表达谱:每基因各 state 纯极点表达(线性 TPM/CPM) |
| `state_group_expression.tsv` | 每组 × 每 state 的状态表达谱(`{group}.{state}` 列) |
| `state_contrast.tsv` | 全局状态对比:log2FC + 拟合优度,按 log2FC 降序 |
| `state_group_contrast.tsv` | 各组内部的状态对比 log2FC(`log2fc_{s1}_vs_{s2}_{group}` 列) |
| `{basename}_fractions.<fmt>` | 每样本状态比例堆叠柱图 |
| `{basename}_state_heatmap.<fmt>` | 状态谱热图(组 × state 列) |
| `{basename}_markers.<fmt>` | 签名 marker 表达 QC 图 |

### 1.3 参数表

顶层键(模块 config 一等字段):

| config 键 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `counts_matrix` | `-c/--counts` | 必填 | 计数矩阵 TSV |
| `sample_groups` | `-s/--sample-groups` | 必填 | JSON `group -> [samples]`;键序 = 组/样本展示顺序 |
| `outdir` / `logdir` | `-o/--out-dir` | 必填 | 输出/日志目录 |

`Params.Deconvolution` 段:

| config 键 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `signature` | `-g/--signature` | null | 数值签名 TSV;与 `signature_gmt` 二选一 |
| `signature_gmt` | `-G/--signature-gmt` | null | marker 集签名 GMT;与 `signature` 二选一 |
| `gene_names` | `-N/--gene-names` | null | gene_id→gene_name 映射 TSV |
| `normalize` | `-q/--normalize` | 必填 | `cpm` \| `tpm`;tpm 需计数表含 `Length` 列 |
| `min_expression` | `-m/--min-expression` | 必填 | 基因进入分析的表达下限(CPM/TPM 单位) |
| `min_samples` | `-n/--min-samples` | 必填 | 达到下限的最少样本数 |
| `permutations` | `-p/--permutations` | 必填 | 比例 p 值置换次数(0 = 不算 p 值) |
| `seed` | `-x/--seed` | 必填 | 置换随机种子 |
| `top_genes` | `-k/--top-genes` | 25 | 热图每 state 展示基因数 |
| `min_fit_r2` | `-r/--min-fit-r2` | 0.5 | 展示门槛:热图行优先取 `fit_r2 >=` 该值的基因(见 §3.7) |
| `exclude` | `-e/--exclude` | [] | 剔除样本 ID;`[]`/空 = 全保留 |
| `group_colors` | `-C/--group-colors` | {} | `group -> #RRGGBB` 覆盖 |
| `state_colors` | `-S/--state-colors` | {} | `state -> #RRGGBB` 覆盖 |
| `basename` | `-b/--basename` | deconvolution | 图文件名前缀 |
| `formats` | `-f/--formats` | [png] | 图格式,合法值 `png pdf svg eps`,可多选 |
| `dpi` | `-d/--dpi` | 300 | 位图分辨率 |
| `font_size` | `-z/--font-size` | 15.0 | 基准字号(pt) |

分析口径值(normalize/过滤/置换)无内置默认,必须显式传入;呈现值(图格式/字号/
颜色/top_genes/min_fit_r2)有默认并可覆盖。`-l/--log` 可选,写引擎日志文件。

### 1.4 本次实测命令(可直接复现)

工作流一键跑(容器内执行,等价于模块 `deconvolution_run` 规则):

```bash
cd /home/luosg/.hermes/cache/scratch
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python /data/16T/luosg/workflow/Omics/run_module.py \
  -m Deconvolution --config /home/luosg/.hermes/cache/scratch/deconv_real_config.json \
  --sdm apptainer
```

展开后的引擎命令(即回执 `deconvolution_run.sh`,SIF 内 `python`):

```bash
python /data/16T/luosg/workflow/Omics/modules/Deconvolution/bin/expression_deconvolution.py \
  -c /data/16T/luosg/output/Totipotency/DR/RNA/counts/featureCounts/GRCm39/GRCm39_paired_featureCounts.tsv \
  -s '{"E14": ["E14-1", "E14-2"], "KSR": ["KSR-1", "KSR-2"], "TLSCS": ["TLSCS-1", "TLSCS-2"]}' \
  -q tpm -m 1.0 -n 3 -p 100 -x 20260101 -k 25 \
  -o /data/16T/luosg/output/Totipotency/DR/RNA/function/deconvolution \
  -b deconvolution -f png -d 300 -z 15.0 -e -r 0.5 \
  -G /data/16T/Database/Reference/geneset/proliferation_states_mouse.gmt \
  -N /data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.gene_id2name.tsv
```

本次使用的完整 config JSON(`deconv_real_config.json`,有效副本在
`outdir/Deconvolution.config.json`):

```json
{
  "indir": "/data/16T/luosg/output/Totipotency/DR/RNA",
  "outdir": "/data/16T/luosg/output/Totipotency/DR/RNA/function/deconvolution",
  "logdir": "/data/16T/luosg/output/Totipotency/DR/log",
  "OUTDIR_ROOT": "/data/16T/luosg/output/Totipotency/DR",
  "samples": ["E14-1", "E14-2", "KSR-1", "KSR-2", "TLSCS-1", "TLSCS-2"],
  "counts_matrix": "/data/16T/luosg/output/Totipotency/DR/RNA/counts/featureCounts/GRCm39/GRCm39_paired_featureCounts.tsv",
  "sample_groups": {
    "E14": ["E14-1", "E14-2"],
    "KSR": ["KSR-1", "KSR-2"],
    "TLSCS": ["TLSCS-1", "TLSCS-2"]
  },
  "ROOT_DIR": "/data/16T/luosg/workflow/Omics",
  "tmp_dir": "tmp",
  "resources": {"deconvolution_run": {"threads": 4, "mem_mb": 16000}},
  "env": {"env_dir": "/data/16T/Database/env",
          "Deconvolution": "/data/16T/Database/env/function/function.sif"},
  "Procedure": {"python": "python"},
  "genome": {},
  "Params": {"Deconvolution": {
    "signature": null,
    "signature_gmt": "/data/16T/Database/Reference/geneset/proliferation_states_mouse.gmt",
    "gene_names": "/data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.gene_id2name.tsv",
    "normalize": "tpm", "min_expression": 1.0, "min_samples": 3,
    "permutations": 100, "seed": 20260101, "top_genes": 25, "min_fit_r2": 0.5,
    "exclude": [], "group_colors": {}, "state_colors": {},
    "basename": "deconvolution", "formats": ["png"], "dpi": 300, "font_size": 15.0
  }}
}
```

输入文件清单(绝对路径):

| 文件 | 路径 |
|---|---|
| 计数矩阵(featureCounts,78,028 基因 × 6 样本) | `/data/16T/luosg/output/Totipotency/DR/RNA/counts/featureCounts/GRCm39/GRCm39_paired_featureCounts.tsv` |
| 默认签名 GMT | `/data/16T/Database/Reference/geneset/proliferation_states_mouse.gmt` |
| 基因名映射 | `/data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.gene_id2name.tsv` |
| 容器 | `/data/16T/Database/env/function/function.sif`(numpy/pandas/scipy/matplotlib) |

换签名/换数据集只需改 config:`signature_gmt` 指向你自己的 GMT(每行一个 state),
或 `signature` 指向数值 TSV;`counts_matrix` + `sample_groups` 换成任意 bulk 计数
矩阵与分组。输出目录由 `outdir` 决定,不依赖任何数据集身份硬编码。

## 2. 结果解读(怎么读)

### 2.1 表格列含义

`fractions.tsv`(行 = 样本,按 `sample_groups` 键序):

| 列 | 含义 |
|---|---|
| `sample` / `group` | 样本 ID / 所属分组 |
| `{state...}` | 该样本的相对状态比例,各行和为 1 |
| `r2_signature` | 签名基因上「观测 vs 拟合」的方差解释比例;GMT 二值签名下数值天然偏低(见 §3.8),判拟合请看 `r2_all` |
| `r2_all` | 全转录组(过滤后全部基因)混合模型的方差解释比例,越接近 1 越好 |
| `p_value` | 置换检验经验 p 值(签名基因随机重抽同等数量、重拟合;`permutations=0` 时为 NA) |

`state_expression.tsv`:每基因各 state 纯极点表达(线性 TPM/CPM),`fit_r2` =
该基因混合模型拟合优度(0~1,越高说明该基因的表达变化越能被状态比例解释)。

`state_group_expression.tsv`:列 `{group}.{state}` = 组内反演的极点表达(§3.5)。

`state_contrast.tsv`:`{state1}`、`{state2}` 极点表达,`mean_expr` 六样本均值,
`log2fc_{s1}_vs_{s2}` = log2(state1/state2)(任一极点为 0 时留空),`fit_r2`;
按 log2FC 降序,state1 富集在表头、state2 富集在表尾。

`state_group_contrast.tsv`:`log2fc_{s1}_vs_{s2}_{group}` = 组内状态对比,
看同一基因的状态差异如何随分组改变。

### 2.2 图像结构与元件含义

**`{basename}_fractions`**(每样本比例):自上而下为标题、图例(右上,state 配色)、
堆叠柱(每样本一根,底段第一 state、顶段第二 state,总高恒为 1)。x 轴两级标签:
斜排样本名,其下浅灰底带内居中显示组名。y 轴「estimated fraction」0~1。
看图要点:比较各柱分界线高度 = 比较状态比例;组带帮助先看组间差异再看组内重复。

**`{basename}_state_heatmap`**(状态谱):6 列 = 每组的 `proliferative` /
`non_proliferative` 极点(列标签 `{group}.{state}`),行 = 每 state 取 top
`top_genes` 个对比基因(按 |log2FC|,经过 `min_fit_r2` 展示门槛)。色标为行 z 分数
(红高蓝低),行内颜色反转 = 两状态相反的表达行为。看图要点:上半段基因在
proliferative 列红、non_proliferative 列蓝即为增殖极富集,反之为非增殖极富集;
三组同名列的颜色一致程度 = 状态谱跨组的稳定性。

**`{basename}_markers`**(签名 QC):每样本两根柱,分别为该 state marker 基因的
平均 log2(表达+1)。看图要点:确认签名在各样本确有信号、组间走势与 fractions 图
一致(本图是 fractions 的直接依据,两图矛盾时以本图排查签名)。

### 2.3 本次交付实测要点(DR 六样本)

- 比例:E14 ≈ 0.79–0.81、KSR ≈ 0.83–0.84、TLSCS ≈ 0.64 增殖极;TLSCS 非增殖极
  份额约为 E14/KSR 的两倍。
- 拟合:`r2_all` 0.96–0.99;签名对齐 317/322(proliferative)与 20/20
  (non_proliferative)。
- 极点归属抽查:Top2a/Mki67/Ccnb1/Cdk1 落增殖极(fit_r2 0.69–0.86),
  Cdkn1a/Klf2/Spry2/Btg2 落非增殖极(Cdkn1a fit_r2 0.99),签名极性符合预期。

## 3. 算法原理(怎么算)

### 3.1 输入解析与基因空间

样本列按「basename 去 `.bam` = 样本 ID」匹配(兼容 featureCounts 的 BAM 路径列头
与普通矩阵列头)。给了 `gene_names` 时,每行基因 ID 先映射到基因名(精确匹配,
再去版本号匹配;无映射保留原 ID),**同名行计数求和、Length 求和**聚合为基因名
空间;签名基因与表达矩阵按基因名**大小写不敏感**匹配,同名多行取逐列最大值去重。
某 state 匹配后不足 3 个基因直接报错(提示检查 ID 空间或签名)。

归一化(线性尺度,混合模型要求线性可加):

- CPM:`CPM_gs = counts_gs / lib_s × 10^6`,`lib_s` = 样本总计数;
- TPM:`rate_gs = counts_gs / L_g × 10^3`(L 为 bp),`TPM_gs = rate_gs / Σ_g rate_gs × 10^6`。

表达过滤:`(expr >= min_expression)` 的样本数 `>= min_samples` 的基因进入后续分析。

### 3.2 签名

- **TSV 模式**:基因 × state 非负数值矩阵(如纯化细胞/参考谱),与数据同尺度时
  即经典 signature matrix(Venet 2001 / CIBERSORT 设定)。
- **GMT 模式**:每行一个 state 的 marker 基因集 → 二值签名 `S[g,k] = 1(g ∈ M_k)`。
  此模式下解的语义是 marker 集打分归一化(dtangle 式相对丰度),不是绝对细胞比例。

### 3.3 状态比例估计(NNLS)

对每样本 s,在签名基因上解非负最小二乘:

    x_s = argmin_{x >= 0} ‖ S · x − y_s ‖²
    f_sk = x_sk / Σ_k x_sk        (比例归一化,和为 1)

S 为签名矩阵(genes × K states),y_s 为该样本签名基因的线性表达。NNLS 保证比例
非负;归一化后是相对比例。`r2_signature` = 签名基因上 1 − SS_res/SS_tot;对二值
签名,它等价于两组拆分的单因素 η²(组间方差/总方差),受基因基线差异主导,数值
天然偏低——这是 marker 模式的性质,不是拟合失败;判断整体混合拟合请看 `r2_all`
(§3.4)。

**置换 p 值**:每次置换把签名的每一行随机指派给过滤后表达矩阵中的一个基因(行间
不放回),重做上述拟合并计算同定义的 r2_signature,重复 `permutations` 次;
`p = (1 + #{null r2 >= obs r2}) / (1 + permutations)`,种子 `seed` 固定保证可复现。
它检验「这套签名基因对本样本表达的拆分优于同等数量随机基因」的相对证据;marker
模式下功效有限(见 §3.8),TSV 模式下即 CIBERSORT 式显著性。

### 3.4 状态表达谱反演(Shen-Orr 混合反演)

已知比例后,对每个基因 g 解其在各纯极点的表达 `e_g`(K 维,非负):

    y_gs = Σ_k f_sk · e_gk          (混合模型,无截距:Σ_k f_sk = 1)
    e_g  = argmin_{e >= 0} ‖ F^T · e − y_g ‖²

F 为 K × S 比例矩阵。解出的 `e_gk` 即「样本全部处于状态 k 时基因 g 的预期表达」
(纯极点外推),单位与输入归一化一致(TPM/CPM)。`fit_r2` 为该基因跨样本的
1 − SS_res/SS_tot:表达随比例协变得好的基因(如签名基因),极点估计可信;几乎不
随比例变化的基因极点差是数值噪声(fit_r2 接近 0),阅读对比表时务必结合该列。

### 3.5 组内状态谱

对每组样本子集用同一 F 子矩阵重解上式,得 `{group}.{state}` 列。每组 2 样本 × 2
状态时方程恰定(残差自由度 0),数值存在但不稳,仅作探索性对照;全局谱(6 样本,
自由度 4)是主结果。比例矩阵条件数随每次运行写入日志(本次 7.67,可辨识)。

### 3.6 对比表

`log2fc_{s1}_vs_{s2} = log2(e_gs1 / e_gs2)`,两极点都 > 0 才有值,否则留空(无伪
计数,不制造无穷大);`state_group_contrast` 同定义、逐组计算。

### 3.7 展示层(只影响图,不影响表)

热图数值 = `log2(state_group_expression + 1)` 的行 z 分数(显示变换;表中仍为
线性原值)。行选取:按 |log2FC| 每 state 取 `top_genes` 行,当 `fit_r2 >=
min_fit_r2` 的基因足够(≥ 2 × top_genes)时只在其中选取,避免不可辨识基因(fit_r2
≈ 0 但极点比值巨大)挤占图面;不足时自动回退全量排序。marker QC 图的值 =
每 state marker 基因(签名行最大值所在 state)在各样本的平均 log2(表达+1)。

### 3.8 已知限制

1. **marker 模式的统计量**:二值签名的 r2_signature / p 值功效有限(§3.3),
   比例本身仍是合理的相对打分;需要校准比例与经典显著性时提供数值签名 TSV。
2. **状态与分组部分纠缠**:当比例差异按分组系统性偏移时(本数据 TLSCS 非增殖极
   份额高),非增殖极谱会吸收 TLSCS 偏高的基因、增殖极谱偏向 E14/KSR——这正是
   `state_group_expression` / `state_group_contrast` 要并排阅读的原因。
3. **极点是外推**:所有样本都偏向同一极时(如全部高度增殖),少数派极点由模型
   外推,低表达基因的极点值噪声大,以 `fit_r2` 过滤。

## 4. 参考文献

1. Venet D, Dumont JE, Detours V. Separation of samples into their constituents
   using gene expression data. *Bioinformatics*. 2001;17 Suppl 1:S279-80.
   doi:10.1093/bioinformatics/17.suppl_1.S279(最小二乘解卷积,§3.3)
2. Lu P, Nakorchevsky A, Marcotte EM. Expression deconvolution: a
   reinterpretation of DNA microarray data reveals dynamic changes in cell
   populations. *PNAS*. 2003;100(18):10370-5. doi:10.1073/pnas.1832361100
   (混合模型反演,§3.4)
3. Shen-Orr SS, Tibshirani R, Khatri P, et al. Cell type-specific gene
   expression differences in complex tissues. *Nat Methods*. 2010;7(4):287-9.
   doi:10.1038/nmeth.1439(重复样本反演状态特异表达,§3.4-3.5)
4. Newman AM, Liu CL, Green MR, et al. Robust enumeration of cell subsets from
   tissue expression profiles. *Nat Methods*. 2015;12(5):453-7.
   doi:10.1038/nmeth.3337(CIBERSORT;signature 回归与置换显著性,§3.3)
5. Avila Cobos J, Vandenbroucke K, Vandesompele J, et al. Computational
   deconvolution of transcriptomics data from mixed cell populations.
   *Bioinformatics*. 2018;34(11):1969-79. doi:10.1093/bioinformatics/bty019
   (方法综述)
6. Coller HA, Sang L, Roberts JM. A new description of cellular quiescence.
   *PLoS Biol*. 2006;4(3):e83. doi:10.1371/journal.pbio.0040083
   (成纤维细胞静息转录组与静息 marker,默认签名 non_proliferative 集)
7. Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures
   Database hallmark gene set collection. *Cell Syst*. 2015;1(6):417-25.
   doi:10.1016/j.cels.2015.12.004(Hallmark E2F/G2M 集,默认签名 proliferative 集)
8. Hunt GJ, Freytag S, Bahlo M, Gagnon-Bartsch JA. dtangle: accurate and
   robust cell type deconvolution. *Bioinformatics*. 2019;35(12):2093-2099.
   doi:10.1093/bioinformatics/bty926(marker 集式相对丰度语义,§3.2)
