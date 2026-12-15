# rnaseq_ora_gsea — RNAseq DEG 结果的 ORA/GSEA 富集子模块

C 形态子模块(父模块 `modules/function`,共享 `bin/` 引擎与 `function.yaml`
环境)。把 scRNAseq 版 `pseudobulk_ora_gsea` 的基因集分析能力迁移到 bulk
RNAseq:GO/KEGG 过表征分析(ORA)+ 自定义基因集 + preranked GSEA + 焦点图集
(set_focus)+ 连续对比链图(set_locus)与链响应模式总览。没有细胞类型维度,
单元 = (genome, contrast)。

## 1. 模块输入输出与参数

### 1.1 输入(RNAseq DESeq2 TEcount gene 契约)

```
<indir>/<genome>/<contrast>/TEcount/<contrast>.TEcount_Gene.name.tsv
```

与 `modules/function/polygenomes/function.smk` 的 function_go_kegg 同一契约
(workflow 中 `indir` = `diff_expression` 根)。列为
`gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, <样本列…>`;
gene_name 是基因符号(不经 geneIDAnno 映射),GSEA 排序列默认取 `stat`
(DESeq2 Wald 统计量)。TE 层表(`.TEcount_TE.name.tsv`)不进本模块:TE 名
无法映射 GO/KEGG,基因集分析只做 gene 级。

### 1.2 输出(`<outdir>/function/rnaseq_ora_gsea/`)

```
units.txt                         单元清单(genome/contrast,checkpoint 写)
sig_sets.tsv                      ORA 显著集名册(genome contrast set set_token ora_min_padj)
set_locus_chains_raw.tsv          链发现原始行(genome chain set contrasts)
set_locus_chains.tsv              链选型表(+ figure/ora_max_padj/gsea_min_padj/reason)
set_locus_stats_manifest.tsv      每单元统计文件清单(策略/总览读数)
enrichment.done                   node.py 注册的哨兵
<genome>/<contrast>/
    go_up.csv go_down.csv kegg_up.csv kegg_down.csv gset_up.csv gset_down.csv
    up_genes.txt down_genes.txt go_kegg_sets.gmt
    go_back_to_back.<fmt> kegg_back_to_back.<fmt>
    GSEA/gsea.csv gsea.rnk gsea.<fmt>
    set_focus/<set_token>/
        ora.tsv data_es_curve.tsv data_ranked_set_members.tsv
        ora_vs_gsea.<fmt> single_panel.<fmt> rank_aligned.<fmt>
<genome>/set_locus_chain/<chain_token>/<set_token>/
    set_locus_chain.<fmt> | set_locus_concordance.<fmt>
<genome>/set_locus_chain/<chain_token>/_overview/
    nes_slope_matrix.<fmt> summary.tsv
```

不显著不出图、不出表(与 sc 版同口径):set_focus 产物只对名册
sig_sets.tsv 里 (genome, contrast, set) 显著对产出;链行只保留链内每个
contrast 都 ORA 显著的集(否则 figure=skip 留档在 chains.tsv,不产文件)。

### 1.3 参数(`Params.function.<genome>.rnaseq_ora_gsea`)

| 键 | 默认 | 说明 |
|---|---|---|
| `enabled` | true | 该 genome 启用;单位发现只扫启用的 genome,任一 genome 启用即注册哨兵 |
| `go_kegg.species` | (node.py 推导) | human/mouse/macaque;workflow 运行由 genome 推导,矛盾值生成期报错 |
| `go_kegg.lfc_cut` / `p_cut` | 1 / 0.05 | DEG 调用阈值(\|log2FC\| 与 padj) |
| `go_kegg.top` | 10 | back-to-back 图每侧条数 |
| `go_kegg.formats` / `dpi` | ["png"] / 300 | 图格式/分辨率;formats 必须跨 genome 一致 |
| `go_kegg.gsets` | null | 自定义基因集 GMT 列表(契约同 pseudobulk_ora_gsea:gsets_mode、` (gset)` 碰撞标记、SYMBOL 硬匹配不做物种映射) |
| `go_kegg.gsets_mode` | override | override=只跑自定义集(additive=叠加);gsets 为空时无效;override 状态必须跨 genome 一致 |
| `gsea.value_col` | stat | GSEA 排序列(stat 或 log2FC) |
| `gsea.min_size` / `max_size` | 15 / 500 | fgsea 集大小过滤 |
| `gsea.formats` / `dpi` | ["png"] / 300 | 瀑布图;跨 genome 一致 |
| `set_focus.figures` | 三型全出 | ora_vs_gsea / single_panel / rank_aligned;空列表=仅出表;跨 genome 一致 |
| `set_focus.legend` | "Gene-set" | 图例中基因集称呼 |
| `set_focus.chain_max_labels` | 14 | 链图/单图引线标签基因数上限 |
| `set_focus.formats` / `dpi` | ["png"] / 300 | 焦点图/链图;跨 genome 一致 |
| `chains` | [] | 链定义 [{name, contrasts: [...]}];非空即启用链图与模式总览 |

`comparisons`(workflow 一等字段,genome → contrast →
{control_group_name, experimental_group_name})是链合法性校验与图面
`control vs experimental` 标签的唯一来源。对比名与顺序都不改名:链声明的
contrasts 顺序即面板顺序,发现期只校验连续性(experimental[i] ==
control[i+1]),绝不重排。

### 1.4 直接调用引擎

```bash
# ORA(六表 + 自定义集)
Rscript modules/function/bin/go-kegg.r -i <DEG.name.tsv> -o <unit_dir> \
  -s mouse --gene-col gene_name --value-col log2FoldChange --p-col padj \
  --lfc-cut 1 --p-cut 0.05 --top 10 --format png --dpi 300

# GSEA(数据驱动基因集 = 单元 go_kegg_sets.gmt;ORA 统计注释到 gsea.csv)
Rscript modules/function/bin/gsea.r -m Gene -g <unit_dir>/go_kegg_sets.gmt \
  -i <DEG.name.tsv> -o <unit_dir> --gene-col gene_name --value-col stat \
  --prefix gsea --ora-up <go_up.csv> --ora-up <kegg_up.csv> --ora-up <gset_up.csv> \
  --ora-down <go_down.csv> --ora-down <kegg_down.csv> --ora-down <gset_down.csv>

# 链响应模式总览(行=基因集)
python modules/function/bin/rnaseq_chain_overview.py \
  --genome GRCm39 --chain <chain_token> --chains set_locus_chains.tsv \
  --stat-manifest set_locus_stats_manifest.tsv \
  --comparisons '{"A_vs_B": {"control_group_name": "A", ...}}' --outdir <dir>

# 焦点表/焦点图(列映射:RNAseq 列名 → 引擎内部 canonical 列名)
python modules/function/bin/ora_vs_gsea.py -i <DEG.name.tsv> \
  -u <up_genes.txt> -d <down_genes.txt> -g <go_kegg_sets.gmt> -s <set_token> \
  -c <GSEA/gsea.csv> --ora-up <go_up.csv> --ora-up <kegg_up.csv> --ora-up <gset_up.csv> \
  --ora-down <go_down.csv> --ora-down <kegg_down.csv> --ora-down <gset_down.csv> \
  --gene-col gene_name --value-col stat --logfc-col log2FoldChange \
  --stat-col stat --p-col pvalue --padj-col padj -o <set_focus/<set_token>>
```

DEG 列映射(`--gene-col/--logfc-col/--stat-col/--p-col/--padj-col`)把输入
表列名映射到引擎内部 canonical 列名(gene/log2FC/stat/pval/pval_adj);
`data_ranked_set_members.tsv` 等数据表输出恒为 canonical 名,链引擎对
两套 schema 透明。`.tsv` 按 tab 读、`.csv` 按逗号读;伪批量 DEG.csv 不传
映射旗标即完全走旧行为(默认值=旧硬编码列名)。

### 1.5 规则与运行

checkpoint:`rnaseq_ora_gsea_index`(单位发现)、`rnaseq_ora_gsea_sig_sets`
(显著集名册)、`rnaseq_ora_gsea_set_locus_chain_index`(链发现)、
`rnaseq_ora_gsea_set_locus_policy`(链选型)。规则:`rnaseq_ora_gsea_go_kegg`、
`rnaseq_ora_gsea_gsea`、`rnaseq_ora_gsea_set_focus`(表)、
`rnaseq_ora_gsea_set_focus_fig`(图)、`rnaseq_ora_gsea_set_locus`(链图,
{stem}=set_locus_chain|set_locus_concordance 由选型表决定)、
`rnaseq_ora_gsea_set_locus_overview`(模式总览)、`rnaseq_ora_gsea_done` /
`rnaseq_ora_gsea_result`(收尾)。

```bash
# DAG 测试(module_test 夹具)
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py --test dag \
  --snakefile modules/function/rnaseq_ora_gsea/rnaseq_ora_gsea.smk \
  --config module_test/function_rnaseq_ora_gsea_rnaseq_ora_gsea/config.json \
  -o module_test/function_rnaseq_ora_gsea_rnaseq_ora_gsea
```

范围变更(改 chains/genomes 配置)后删除 `units.txt`、`sig_sets.tsv`、
`set_locus_chains*.tsv`、`set_locus_stats_manifest.tsv` 强制重建 checkpoint
产物,否则陈旧行会把已排除的单元拉回 DAG。`bin/*.py` 引擎改动不触发
snakemake 重跑(产出比输入新即 nothing to be done),须删产出或
`run_module --forcerun RULE:w=v` 再跑。

### 1.6 链图方法选型与响应模式分类

链 = 配置声明的 >=2 个连续对比(连续性 = experimental[i] == control[i+1])。
选型表(set_locus_chains.tsv)每行 (genome, chain, set) 的 figure 列:

- 全链 ORA 显著(每 contrast min(up,down) padj < 0.05)才产出;否则
  figure=skip 留档(reason 列记录原因:ORA ns / GSEA 行缺失不可评估);
- 链 >= 3 个 contrast → `set_locus`(面板竖直堆叠);
- 链 = 2 个 contrast 且 GSEA 每个 contrast 都显著 → `set_locus`;
- 链 = 2 个 contrast、ORA 显著但 GSEA 不显著 → `concordance`
  (A×B log2FC 单坐标系)。

链响应模式总览(rnaseq_chain_overview.py,nes_slope_matrix + summary.tsv):
bulk RNAseq 无细胞类型维度,行维度改为**基因集**——每链一张图,选型行每集
一行,横轴为链内 contrast 步骤。响应分型(Reversible / Sustained
up-regulation / Sustained down-regulation / Bidirectional dysregulation)
按链首与链尾 contrast 的 GSEA NES 符号判定(2 对比链即 A→B,与
pseudobulk_ora_gsea 版口径一致),双向紊乱判定同 sc 版(某步 ORA up/down
两侧均显著且 |−log10(up) − (−log10(down))| < 2)。每步的响应性质
(coherent_up / shifted_down / local_up / mixed 等)逐行写入 summary.tsv,
占主导 ORA 方向与 NES 符号相反的行标 conflict。展示门槛:选型行覆盖
< 2 个基因集的链不产出任何总览文件(与 sc 版 <2 细胞类型同哲学)。总览图
不带标题、图例无边框;渲染内置文本排布自检,重叠或出画布直接拒图失败。

### 1.7 统计口径

- ORA = go-kegg.r 六表(go/kegg × up/down + gset × up/down)的超几何
  检验 BH 校正 padj;读数一律走 `ora_source.py`(四表 verbatim,padj=1 补齐),
  不本地重算。
- GSEA = fgsea 在单元 `go_kegg_sets.gmt` 全库上 preranked(rank =
  value_col),BH 校正 padj;集宇宙 = ORA 测过的全部 term(含 gsets),
  gsea.csv 行带 ora_up/down_padj 注释列。
- 集名单单一事实源 = sig_sets.tsv;跨表行查找键过 `norm_set`(剥
  ` (ID)`/` (gset)` 碰撞后缀)。

## 2. 结果解读

- `go_up.csv` 等六表:每行一个 term(ID/Description/GeneRatio/BgRatio/
  pvalue/p.adjust/基因列表);`up_genes.txt`/`down_genes.txt` 是 DEG 调用
  产出的上下调基因集(ORA 的前景),背景 = 表达全集。
- `go_kegg_sets.gmt`:本轮检验过的全集注释(供 GSEA/焦点图成员归属),
  col1=展示名(碰撞时带 ` (ID)` 后缀)、col2=term ID。
- `GSEA/gsea.csv`:每集一行 NES/padj + ORA 注释;瀑布图按 NES 排序。
- `set_focus/<set>/`:单集的排名成员表、ES 曲线表与三型焦点图;只对显著对
  产出。
- `set_locus_chain/`:沿链的单集响应链图;`_overview/summary.tsv` 是总览
  图的全部底表(逐 set × contrast 的 ORA k/K/padj、NES、gsea padj、分型)。

结论措辞口径:基因集富集只表述为"特征基因集位移/富集",不写"通路激活";
统计不显著的项不出图、不入结论。

## 3. 算法原理

ORA(过表征分析)在每个 contrast 的上调/下调基因列表上分别做超几何检验,
检验单位是 go_kegg_sets.gmt 中每个集与前景的交集大小;BH 校正后以 padj
为显著性口径。preranked GSEA 把全部基因按 Wald 统计量排序,对同一集宇宙
计算富集分数(ES)与归一化 NES,fgsea 快速近似置换分布并做 BH 校正;ORA
回答"显著基因里集成员是否过多",GSEA 回答"集成员是否整体偏向排序顶端/
底端",两者互补,焦点图(or a_vs_gsea)把同一集的两种读数并排呈现。

链图把连续对比(experimental[i] == control[i+1])的单集 ES 曲线面板按
时间/阶段顺序堆叠,红标 = 各面板主导 ORA 方向的命中;concordance 图把
两个对比的 log2FC 放进同一坐标系直接看点的迁移方向。链响应模式总览把
一条链上所有选型基因集的 NES 轨迹与 ORA 显著性矩阵汇总,给出"可逆 /
持续上调 / 持续下调 / 双向紊乱"的分型视图。

生物学意义:发育重编程(如全能性建立)过程中,基因集层面的响应很少是单点
的——同一程序在连续阶段可能先升后回落(可逆),也可能一路下行(持续下
调)。ORA/GSEA 的逐对比读数只给出每个阶段的截面;链图与模式总览把截面
串成轨迹,区分"回补"与"持续压制"这两类对机制解读完全不同的模式,这正是
bulk RNAseq 多阶段/多条件设计(如 E14→KSR→TLSCS 阶段系列)最需要的
呈现方式。

## 4. 参考文献

- Boyle, E.I. et al. GO::TermFinder. Bioinformatics, 2004.(超几何 ORA)
- Subramanian, A. et al. Gene set enrichment analysis. PNAS, 2005.(GSEA)
- Korotkevich, G. et al. Fast gene set enrichment analysis. bioRxiv, 2021.(fgsea)
- Love, M.I. et al. Moderated estimation of fold change. Genome Biol, 2014.(DESeq2)
