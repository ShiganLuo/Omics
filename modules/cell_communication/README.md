# cell_communication — 细胞通讯(配体-受体)分析模块

对合并 h5ad(带注释细胞类型 + 样本)按样本推断配体-受体潜在通讯
(LIANA 1.8.1 `rank_aggregate` 共识法),按 compare_design.json 的对比做
差异通讯、链式轨迹分型、sender/receiver 评分、差异图与判别表。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入数据契约

| 输入 | 路径(谁拼接) | 要求 |
|---|---|---|
| 合并 h5ad | `indir/{tissue}/{tissue}_{counter}_{h5ad_suffix}.h5ad`(subworkflow 传 `indir` = 上游 combine_dir) | 需带 `.raw`(全基因宇宙,与 pseudobulk DEG 基因宇宙一致),obs 含样本键(`sample_key`)与细胞类型键(`cell_type_key`)列 |
| 对比设计 | `Params.design_root/{tissue}/{counter}/compare_design.json`(路径全在 config) | pseudobulk DE 层产出:控制组/实验组名 + 样本清单,对比方向固定"对照组 vs 实验组" |
| LR 资源 | `Params.lr_resource`(config 绝对路径) | ligand/receptor 列的 TSV;生产实例 `/data/16T/Database/Reference/geneset/cell_communication/connectomedb2025_mmul_lr.tsv` |
| 判别表基因集摘要 | `Params.judge.summaries`(set 名 → summary.tsv 绝对路径 map) | overview summary.tsv(cell_type、contrast、nes、gsea_padj 列),judge 开关打开时必需 |

测试夹具实例(本模块全部引擎均以此验证过):
`/data/16T/luosg/workflow/Omics/assests/test/data/cell_communication/`
(TestTissue/TestTissue_scTE_auto.h5ad、design/、lr_resource.tsv、summary_fixture.tsv)。

### 1.2 输出布局(`{outdir}/function/cell_communication/`)

```
units/samples.tsv                      每 (counter, tissue, sample_id) 一行
units/contrasts.tsv                    每 (counter, tissue, comparison, contrast) 一行
{tissue}/{counter}/lr/liana_{sample}.tsv(.stats.tsv)   每样本 LR 统计 + 覆盖率
{tissue}/{counter}/{comparison}/lr_diff_{contrast}.tsv  每对比差异表
{tissue}/{counter}/{comparison}/lr_chain.tsv            边级轨迹分型
{tissue}/{counter}/{comparison}/sender_receiver_score.tsv
{tissue}/{counter}/{comparison}/sender_receiver_diff_dot.{fmt}
{tissue}/{counter}/{comparison}/lr_top_edges_dumbbell.{fmt}
{tissue}/{counter}/{comparison}/README.md               方法口径(随图交付)
{tissue}/{counter}/{comparison}/judge_table.tsv         判别表(judge 开关)
{tissue}/{counter}/{comparison}/judge_table.md          判别表方法注释
cell_communication.done                node.py 注册的哨兵
```

### 1.3 参数表(以引擎 argparse 为准逐项核对)

| config 键(`Params.cell_communication.`) | 引擎 CLI(短旗标) | 默认 | 说明 |
|---|---|---|---|
| `enabled` | —(node.py 哨兵注册开关) | false | 打开才接入流程 |
| `tissues` / `counters` | discover_units `--tissues/-t` `--counters/-c`(JSON 列表) | [] | 范围开关,空 = fail-fast;发现侧与全部 targets/input 消费侧同步过滤 |
| `comparisons` | discover_units `--comparisons/-p`(JSON 列表) | [] | 空 = 全部 comparison |
| `design_root` | discover_units `--design-root/-d` | 必填 | compare_design.json 所在根(diff/pseudobulk) |
| `lr_resource` | liana `--resource/-r`;diff/chain `--resource-annotation/-r`/`-a` | 必填 | LR 资源 TSV;diff/chain 经 input 声明消费 |
| `h5ad_suffix` | —(拼入 h5ad 路径) | auto | 上游合并 h5ad 后缀 |
| `cell_type_key` / `sample_key` | liana `--cell-type-key/-c` `--sample-key/-k` | cell_type / sample_id | obs 列名 |
| `expr_prop` / `min_cells` | liana `--expr-prop/-e` `--min-cells/-m` | 0.1 / 10 | 表达比例与最小细胞数过滤 |
| `n_perms` / `seed` | liana `--n-perms/-n` `--seed/-d` | 500 / 1337 | 置换检验次数与随机种子 |
| `p_cut` | diff `--p-cut/-p`;chain `--p-cut/-p` | 0.05 | 显著性阈值(组内样本最小置换 p) |
| `eps` | diff `--eps/-e`;chain `--eps/-e` | 0.1 | log2FC 伪计数 |
| `top_edges` | chain `--top-edges/-T` | 14 | 图 2 行数 |
| `formats` | chain `--formats/-F`(nargs+,多格式) | ["png"] | 出图格式,每格式一个文件 |
| `dpi` | chain `--dpi/-D` | 300 | 位图分辨率 |
| `focus_cell_types` | chain `--focus-cell-types/-f`(nargs*,空=全部) | [] | 图 2 行集过滤,两端都在列表内的边才入图 |
| `resource_name` / `resource_url` | chain `--resource-name/-r` `--resource-url/-u` | 见 json | 资源出处(落分析 README) |
| `judge.enabled` | —(targets 开关) | false | 判别表开关 |
| `judge.summaries` | judge `--summaries/-s`(单个 JSON 对象) | {} | set 名 → summary.tsv 路径 |
| `judge.top_leaders` / `judge.padj_cut` | judge `--top-leaders/-t` `--padj-cut/-p` | 2 / 0.05 | leader 数与显著性阈值 |

引擎通用旗标:`-l/--log`(可选日志文件,自动建父目录)。完整 config 见
`config/scRNAseq.json` 的 `Params.cell_communication` 段;schema 见
`cell_communication.schema.json` + `config/scRNAseq.schema.json`。

### 1.4 调用示例(真实命令)

工作流一键(先在 config/scRNAseq.json 打开 `Params.cell_communication.enabled`
并填 `lr_resource`/`design_root`):

```bash
python ${REPO}/run.py -m <meta_scRNAseq.tsv> -w scRNAseq -o <outdir> \
    --sdm --counters scTE cellranger --design <design_scRNAseq.json>
```

模块级(单独重跑本模块;真实执行需 --sdm apptainer):

```bash
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
    ~/miniforge3/envs/smk/bin/python run_module.py -m cell_communication \
    --config <cell_communication 配置 json> --sdm apptainer
```

引擎级(以测试夹具为例,五个引擎均可独立复跑):

```bash
# 每样本 LIANA 共识(scanpy.sif,含 liana 1.8.1)
apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif python \
    bin/liana_run.py -a .../TestTissue/TestTissue_scTE_auto.h5ad -s TestA \
    -r .../lr_resource.tsv -o liana_TestA.tsv -S liana_TestA.stats.tsv \
    -m 5 -n 20 -d 1337 -j 2
# 每对比差异表
python bin/ccc_diff.py -d <lr 目录> -i <contrasts.tsv> -c <contrast> \
    -o lr_diff_<contrast>.tsv -e 0.1 -p 0.05
# 每 comparison 链表 + 评分 + 图 + README
python bin/ccc_chain.py -d <comparison 目录> -i <contrasts.tsv> -C test_comparison \
    -n scTE -t TestTissue -o <comparison 目录> -F png pdf -T 5 -D 100
# 判别表
python bin/judge_table.py -c lr_chain.tsv \
    -s '{"Test Pathway Set": ".../summary_fixture.tsv"}' \
    -o judge_table.tsv -d judge_table.md -t 1 -p 0.05
```

测试(`--test dag` 只建 DAG,`--test shell` 落回执不执行):

```bash
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
    ~/miniforge3/envs/smk/bin/python run_module.py --test shell \
    --snakefile modules/cell_communication/cell_communication.smk \
    --config module_test/cell_communication_cell_communication/config.json \
    -o module_test/cell_communication_cell_communication
```

## 2. 结果解读(怎么读)

### 2.1 各表怎么读

- `liana_{sample}.tsv`:样本内每 LR 边一行,LIANA rank_aggregate 输出列
  (lr_means、lrscore、specificity_rank、magnitude_rank、cellphone_pvals 等);
  只作样本内排序与取值,不跨样本比较秩。
- `liana_{sample}.stats.tsv`:覆盖率(细胞数、细胞类型数、资源对数、
  进入 .raw 的配体/受体数、每细胞类型细胞数)。
- `lr_diff_{contrast}.tsv`:每边一行,组水平均值列 + 效应量列
  (delta_magnitude、delta_specificity)、pval_min、significant 标记,
  附资源注释列(interaction_id、evidence、human_ligand/human_receptor 别名、
  ligand/receptor_location、pmids,可溯源原始文献)。
- `lr_chain.tsv`:每边一行,`delta_magnitude::<contrast>` /
  `significant::<contrast>` 列对 + trajectory 分型 + n_significant,按相关度排序。
- `sender_receiver_score.tsv`:每对 sender→receiver 的显著边计数与效应量汇总。
- `judge_table.tsv`:每行一个 leader→follower 对(逐基因集),判定列见 §3.5。
- `{comparison}/README.md`:该 comparison 的方法口径(随图交付,含图面语义)。

### 2.2 图像结构与元件含义

**图 1 sender_receiver_diff_dot(气泡图)**

- 布局:每个对比一个面板,自左向右按 contrasts.tsv 的对比顺序
  (对照组 vs 实验组,原名)。
- 元件:每对 sender→receiver 一个气泡;点大小 = 显著边条数(图例参照圆);
  点颜色 = 显著边 delta_magnitude 的均值(发散色:红 = 实验组增强、
  蓝 = 对照组增强);图例一律无边框。
- 看图要点:先看颜色方向(哪一侧增强),再看大小(多少条显著边支撑);
  精确计数与求和以 sender_receiver_score.tsv 与 lr_diff 表为准,不从像素读数。

**图 2 lr_top_edges_dumbbell(哑铃图)**

- 布局:每行一条边,行标 = 配受体对 · sender→receiver;x = delta_magnitude。
- 元件:一行两点 = 两个对比(标记形状区分,见 contrast 图例);
  连线颜色 = trajectory 分型;空心点 = 该步不显著。
- 行集:n_significant > 0 的前 `top_edges` 条;配 `focus_cell_types` 时
  两端都在列表内的边才入图。
- 看图要点:连线走向即跨对比方向变化(recovery/rescue/sustained,见 §3.4);
  空心点表示该对比步没有显著支撑,读方向时要结合显著性。

图内文本标注按显著性贪心避让放置;因版面弃用的标注不强行摆放。

### 2.3 口径注意

不显著的边不进图;结论措辞只到"潜在通讯 / 特征基因集位移",不写因果与
空间邻近;对比一律"对照组 vs 实验组"方向,对比名不改写。

## 3. 算法原理与生物学意义(怎么算)

### 3.1 单元发现(discover_units.py)

读 `design_root/{tissue}/{counter}/compare_design.json`(pseudobulk 输出契约:
键内含控制组/实验组名与样本清单,不扫目录),按 tissues/counters/comparisons
scope 展开:每 (counter, tissue, sample_id) 一行 samples.tsv、每
(counter, tissue, comparison, contrast) 一行 contrasts.tsv。对比方向控制组在前、
实验组在后(语义即效应量方向)。smk 的 checkpoint 产出这两个索引,下游全部
targets/input 函数经 `cc_in_scope` 按同一 scope 过滤,防止过期索引行复活
被排除单元。

### 3.2 每样本共识推断(liana_run.py)

表达宇宙取 h5ad 的 `.raw`(全基因),与 pseudobulk DEG 宇宙一致;`.X` 是
缩放 HVG 矩阵,不用。资源配对先按 `.raw` 基因名过滤(match_coverage),
记录覆盖率。`liana.method.rank_aggregate`(liana 1.8.1)对样本子集跑
多方法共识(natmi / connectome / logfc / sc / cellphonedb 五个先验的秩聚合),
参数 `expr_prop`(表达比例阈)、`min_cells`(细胞类型最小细胞数)、
`n_perms` 置换、`seed` 固定可复现、`n_jobs = threads`。输出每边
lr_means(magnitude 均值度量)、lrscore(特异性评分 0~1)、
specificity_rank / magnitude_rank(共识秩,仅样本内可比)、
cellphone_pvals(CellPhoneDB 式置换 p)。空结果 fail-fast 并报告覆盖率。

### 3.3 差异表(ccc_diff.py)

group_stats:组内多样本时 lr_means/lrscore 取均值,pval 取组内最小
cellphone_pvals,n_samples 记样本数。compare_groups 对照/实验两组按
(source, target, ligand_complex, receptor_complex) 外连接,缺失侧补
0(均值)/1(p):

    delta_magnitude   = log2((lr_means_实验组 + eps) / (lr_means_对照组 + eps))
    delta_specificity = lrscore_实验组 − lrscore_对照组
    pval_min          = min(pval_对照组, pval_实验组)
    significant       = pval_min <= p_cut

### 3.4 链表与轨迹分型(ccc_chain.py)

compute_chain_table 把每对比的 delta/显著列并成 `::<contrast>` 列对,
缺失步补 0,统计 n_significant,按相关度排序。trajectory 分型
(与 set_locus 链总览语义一致)对每边取各对比 delta_magnitude 的符号序列
(去掉 0),判据:

- 非零符号 < 2 → `single_contrast`;
- 全同号 → `sustained_up`(正)/ `sustained_down`(负);
- 首负末正 → `recovery (down->up)`;首正末负 → `rescue (up->down)`;
- 其余 → `mixed`。

图 2 行集 = n_significant > 0 的前 top_edges 条(head,保持相关度序),
focus 过滤要求 source 与 target 都在 focus_cell_types 内;空行集报错
(不静默出空图)。图内文本重叠由墨迹级断言(assert_no_text_overlaps)拦截,
重叠即规则失败。

### 3.5 判别表(judge_table.py)

对每个注册基因集的 overview summary.tsv(cell_type、contrast、nes、
gsea_padj):responders 收集每细胞类型每对比的 NES/padj;显著 responder
(padj < padj_cut)按 max|NES| 降序取前 top_leaders 个为 leader,其余为
follower。对每对 leader→follower:取 lr_chain 中 source=leader、
target=follower 的边(名称规范化:`_`→空格、小写),在 follower 显著的
对比里,一条边"一致" = 该对比 significant 且
sign(delta_magnitude) == sign(follower 的 NES)。对水平统计量 = 一致率
(一致边数 / 该对比显著边数,跨对比合并),对 p=0.5 做单侧二项检验,
跨行 BH 校正。判定:follower_not_significant / no_significant_edge /
concordant_edges_enriched / concordance_not_enriched。

### 3.6 统计口径与适用条件局限

- **统计量定义**:lr_means / lrscore / cellphone_pvals 均为 LIANA 1.8.1
  rank_aggregate 输出列(定义见 §3.2);delta_magnitude / delta_specificity
  见 §3.3 公式;concordance 率与二项检验见 §3.5。
- **每组 1 个样本(无生物学重复)口径**:跨组差异只出效应量 + 样本内
  置换显著性,不出组间 p 值;`pval_min` 是组内最小置换 p,不是组间检验。
- **置换功效**:`n_perms` = 500 时可分辨的最小 p 约 1/(n_perms+1) ≈ 0.002;
  p_cut=0.05 只是置换分布的尾部阈,提高 n_perms 才提高分辨率。
- **多重检验**:差异表/链表按边过滤不做多重校正(效应量 + 置换 p 的
  描述性用法);判别表行间做 BH。显著 ≠ 因果,亦 ≠ 空间邻近。
- **秩不可跨样本比**:specificity_rank / magnitude_rank 只在样本内可比。

### 3.7 物种口径

恒河猴无实验验证的配受体库(CellChatDB 仅 human/mouse/zebrafish;
NicheNet 先验仅 human/mouse)。默认资源 connectomeDB2025 提供 Macaca mulatta
的 1:1 直系同源 LR 清单(Ensembl Compara 高置信映射),属人源实验证据的
直系同源投影;lr_diff/lr_chain 的 evidence 列均为 Inferred,pmids 列可溯源
人源证据文献。映射率与丢失基因随交付落各 comparison 的 README
(liana stats.tsv 的资源覆盖率行)。

### 3.8 生物学意义

本模块读数回答的是:不同条件下,哪些"发送细胞 → 接收细胞"的配体-受体
潜在通讯轴发生了位移、沿对比序列呈现何种方向模式(recovery / rescue /
sustained),以及通路 responder 细胞类型的变化是否与通讯边方向一致。
它连接到的生物过程是细胞间信号交流的转录潜能变化——不是直接的蛋白互作
或空间接触证据;在全能性转换/发育体系里,这类"特征基因集位移 + 潜在
通讯重排"用于提出后续实验验证的候选轴(配体-受体扰动、空间验证),
所有结论措辞保持在"潜在通讯"层面。

## 4. 参考文献

- LIANA+ 框架:Dimitrov D, et al. LIANA+ provides an all-in-one framework
  for cell–cell communication inference. Nature Cell Biology, 2024,
  26(9): 1613–1622. doi:10.1038/s41556-024-01469-w
- rank_aggregate 共识法出处(benchmark):Dimitrov D, et al. Comparison of
  methods and resources for cell-cell communication inference from
  single-cell RNA-Seq data. Nature Communications, 2022, 13: 3224.
  doi:10.1038/s41467-022-30755-0
- LR 资源 connectomeDB2025:https://github.com/bioinfo-YCU/ConnectomeDB
  (Macaca mulatta 1:1 直系同源投影;resource_name/resource_url 随分析
  README 落盘)
- 软件:liana 1.8.1(python 3.11;容器 /data/16T/Database/env/scanpy/scanpy.sif,
  复用前已跑 import 探针)。各方法原论文见 LIANA 方法 docstring
  (natmi/connectomeDB/logfc/sc/cellphonedb)。
