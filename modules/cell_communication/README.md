# cell_communication — 细胞通讯(配体-受体)分析模块

对合并 h5ad(带注释细胞类型 + 样本)按样本推断配体-受体潜在通讯
(LIANA 1.8.1 `rank_aggregate` 共识法),按 compare_design.json 的对比做
差异通讯、链式轨迹分型、sender/receiver 评分、差异图与判别表。

## 输入数据契约

| 输入 | 路径来源 | 说明 |
|---|---|---|
| 合并 h5ad | `indir/{tissue}/{tissue}_{counter}_{h5ad_suffix}.h5ad` | 需带 `.raw`(全基因宇宙)与 obs 的样本/细胞类型列 |
| 对比设计 | `Params.design_root/{tissue}/{counter}/compare_design.json` | pseudobulk DE 层产出(控制组/实验组名 + 样本清单) |
| LR 资源 | `Params.lr_resource` | ligand/receptor 列的 TSV(默认 connectomeDB2025 恒河猴清单) |
| 判别表基因集摘要 | `Params.judge.summaries` | overview summary.tsv(路径 map),judge 开关打开时必需 |

## Params 旋钮(默认值见 cell_communication.json)

- `enabled`(bool,false):node.py 是否注册 `cell_communication.done`;
- `tissues` / `counters` / `comparisons`:范围开关,同时限定 index 发现与
  targets 输出侧;`comparisons` 空 = 全部;
- `design_root`:compare_design.json 所在根(diff/pseudobulk);
- `lr_resource` / `resource_name` / `resource_url`:配受体资源与出处(落 README);
- `h5ad_suffix`(auto)、`cell_type_key`(cell_type)、`sample_key`(sample_id);
- `expr_prop`(0.1)、`min_cells`(10)、`n_perms`(500)、`seed`(1337):LIANA 参数;
- `p_cut`(0.05):cellphone_pvals 显著性阈值;`eps`(0.1):log2FC 伪计数;
- `top_edges`(14)、`formats`(["png"])、`dpi`(300):图参数;
- `focus_cell_types`(列表,空 = 全部):图 2 行集过滤,两端都在列表内的边才入图;
- `judge`:enabled / summaries(set 名 → summary.tsv 路径)/ top_leaders(2)/
  padj_cut(0.05)。

## 输出布局(`{outdir}/function/cell_communication/`)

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
cell_communication.done                node.py 注册的哨兵
```

## 统计量与口径(分析目录 README 有完整版)

lr_means / lrscore / cellphone_pvals 均为 LIANA 1.8.1 `rank_aggregate` 输出列;
delta_magnitude = log2((lr_means_exp+eps)/(lr_means_ctrl+eps));trajectory 分型
语义与 set_locus 链总览一致(recovery/rescue/sustained/mixed)。每组 1 个样本
(无生物学重复):跨组只出效应量 + 样本内置换显著性,不出组间 p 值;不显著的边
不进图。结论措辞只到"潜在通讯 / 特征基因集位移",不写因果与空间邻近。

## 物种口径

恒河猴无实验验证的配受体库(CellChatDB 仅 human/mouse/zebrafish;
NicheNet 先验仅 human/mouse)。默认资源 connectomeDB2025 提供 Macaca mulatta
的 1:1 直系同源 LR 清单(Ensembl Compara 高置信映射),属**人源实验证据的直系
同源投影**;映射率与丢失基因必须随交付落 README。

## 规则

- `cell_communication_index`(checkpoint):读 compare_design.json 发现单元;
- `cell_communication_liana`:每样本 LIANA 共识推断(scanpy.sif,含 liana);
- `cell_communication_diff`:每对比差异表;
- `cell_communication_chain`:每 comparison 链表 + 评分 + 图 + README;
- `cell_communication_judge`:判别表(汇总 overview summary 与通讯证据);
- `cell_communication_done` / `cell_communication_result`:哨兵与聚合。
