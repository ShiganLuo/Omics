# TEsenescence — TE × 衰老/基因程序关联诊断模块

对 scTE 伪批量 DEG + 单细胞 h5ad 做"TE 与衰老/基因程序关联"的三层诊断:
伪批量共变(含机会校准)、单细胞耦合(含深度对照)、TE 相关基因 GSEA(含深度
对照裁剪),可选 ERVK/rmsk 家族聚合。方法源自 HERVK_RVLP_diagnosis 排查
(2026-12-15,口径见该目录 README §8)。全部读数为共变/位移口径,不作通路
激活或因果结论。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入(config 键,全部为显式文件路径,无目录扫描)

| 输入 | 说明 |
|---|---|
| `h5ad_counts` | 组织 → merged h5ad(`*_scTE_merged.h5ad`)路径字典;X 为整数 raw counts(全特征,含 TE 行) |
| `h5ad_annot` | 组织 → auto h5ad(`*_scTE_auto.h5ad`)路径字典;提供 `obs.cell_type` 注释,与 counts h5ad 按 barcode 关联(auto 细胞为 merged 子集)。注:auto h5ad 无全特征 raw counts(X 为 scale 矩阵、`.raw` 为 log1p-CP10k),计数一律取 merged;历史分析的 `.raw` 重建值已经 merged 全特征逐格回归验证一致(0 不匹配) |
| `deg_te` | 组织 → TE 伪批量 DEG 表(csv;列 `gene/cell_type/comparison/log2FC/pval_adj`) |
| `deg_gene` | 组织 → 基因伪批量 DEG 表(同列契约;面板基因行由此取) |
| `rmsk_gtf`(可选) | rmsk TE 注释 GTF(`family_id`);配置后启用家族聚合层 |
| `gmts`(可选) | GMT 文件路径列表;配置后启用 GSEA 层(缺省跳过,gsea 只产 manifest) |
| `Params.TEsenescence.shared.panels` | 面板定义 `{面板名: [基因,...]}`;缺省内置六面板(见 TEsenescence.json) |

### 1.2 输出({outdir}/ 下)

```
te_panel_covariation.tsv        TE 名义档行 × 面板的上/下计数与位移中位数
te_covariation_enrichment.tsv   TE×面板共现超几何检验(机会校正)+ BH
te_family_covariation.tsv       家族聚合层(rmsk_gtf 配置时)
te_panel_coupling.tsv           单细胞耦合 rho(TE UMI, 面板分数)+ 各面板深度对照
te_gsea_manifest.tsv            GSEA 层产物清单(gmts 未配置时仅一行说明)
te_gsea.tsv / depth_control_gsea.tsv   TE 侧 GSEA / 深度对照 GSEA(gmts 配置时;列 te/tissue/cell_type/collection/term/es/nes/pval/fdr/gene_size/lead_genes)
fig_te_program_criteria.*       判据表图(formats 可配)
fig_te_coupling.*               耦合哑铃图(formats 可配)
diag_readme.md                  随图口径文档(统计名词定义、操作化选择、文献依据)
```

### 1.3 参数表(参数全部经 config;引擎无硬编码默认)

| config 键(Params.TEsenescence.*) | 默认 | 说明 |
|---|---|---|
| `shared.panels` | 内置六面板 | `{面板名: [基因,...]}`;面板基因缺失时该基因跳过并记 log |
| `shared.te_candidates` | `null` | TE 亚家族白名单;`null`=全部候选,列表=白名单,`[]`=报错(空名单不得静默变全量) |
| `shared.focus_cell_types` | `{}` | `{组织: [细胞类型,...]}`;`{}`=全部细胞类型 |
| `shared.strict_padj` | 0.05 | strict 档 padj 阈值 |
| `shared.strict_lfc` | 1.0 | strict 档 \|log2FC\| 阈值 |
| `shared.nominal_padj` | 0.05 | 名义档 padj 阈值 |
| `shared.depth_control` | true | 耦合与 GSEA 是否计算/裁剪深度对照 |
| `tesen_gsea.permutation_num` | 1000 | GSEA 置换次数 |
| `tesen_gsea.min_set_size` / `max_set_size` | 15 / 500 | 基因集大小过滤 |
| `tesen_gsea.seed` | 0 | 随机种子 |
| `tesen_figures.formats` / `dpi` | `["png"]` / 300 | 图格式列表 / 分辨率 |
| `tesen_figures.max_rows` | 30 | 判据表图与耦合图最多画的行数(引擎旗标 `--max-rows`,`<=0` = 不截断);超限时按 strict 衰老上调数降序 → co-up 组合数降序 → TE 名升序 选行并截断,被截断的 TE 不入图,全量行见 `te_panel_covariation.tsv`(截断数与规则随图写入 `diag_readme.md`) |
| `tesen_figures.capable_families` | `["ERVK"]` | 有"产颗粒家族先例"的 rmsk family 列表,决定 verdict 绿/黄档;物种与文献背景不同须显式改(如非 HERV-K 研究置 `[]`) |

引擎直接调用示例:

```bash
python3 modules/TEsenescence/bin/te_senescence.py covariation \
  --deg-te-json '{"Uterus": "/path/deg_te.csv"}' \
  --deg-gene-json '{"Uterus": "/path/deg_gene.csv"}' \
  --tissues Uterus --panels-json '{"SASP_cytokine": ["IL6"]}' \
  --outdir out --strict-padj 0.05 --strict-lfc 1.0 --nominal-padj 0.05
```

## 2. 结果解读(怎么读)

### 2.1 表

- `te_panel_covariation.tsv`:每个 TE 名义档显著行(细胞类型×对比)× 面板一行;
  `n_up/n_dn` = 面板名义档基因上/下调计数,`med_lfc_nominal/med_lfc_all` = 显著行/
  全部受检基因 log2FC 中位数。读"TE 变化时面板是否同向",不代表因果。
- `te_covariation_enrichment.tsv`:`co_up` = TE 上调行与"面板多数同向(≥2 基因)"
  组合的重叠数,`p_hyper/q_bh` = 机会校正后显著性;q≥阈值即"共现可由机会解释"。
- `te_panel_coupling.tsv`:`rho_te_panel` = 单细胞 Spearman(TE UMI, 面板分数),
  `rho_depth_panel` = 同细胞 rho(总基因 UMI, 面板分数);delta = 两者之差,
  delta≤0 即"耦合不超过测序深度本身";样本内行(scope=sample_id)优先于 pooled。
- `te_gsea.tsv` / `depth_control_gsea.tsv`:NES>0 = 与 TE UMI 正相关的基因集位移;
  判读规则:先看深度对照表,两侧都显著的条目按 RNA 含量混杂弃读。

### 2.2 图像结构与元件含义

- `fig_te_program_criteria`:判据表(沿用 fig3 图形语法)。行 = TE,列 =
  family / up with aging / same-cell SASP co-up / copies ≥6 kb / verdict;
  verdict 色块:绿 = 家族先例 + 衰老上调,黄 = 仅家族资格,橙 = 上调但不能
  产颗粒,灰 = 两者皆无。
- `fig_te_coupling`:哑铃图(沿用 fig2 面板 B 图形语法)。行 = TE 的选行细胞
  类型;黑圆 = rho(TE UMI, 面板分数),橙方 = 深度对照 rho;误差线 = Fisher-z
  95% CI;黑圆高于橙方才是"同细胞耦合超过深度假象"。
- 两图的统计名词定义、操作化选择与文献依据随图落在 `diag_readme.md`。

## 3. 算法原理与生物学意义(怎么算)

1. 伪批量层:TE 名义档行(padj < nominal_padj)按 log2FC 符号计上/下;共现
   计数用超几何检验对照"面板同向组合"的机会基线,BH 校正跨 TE×面板。
2. 单细胞层:TE UMI 由 `.raw` 重建(round(expm1(X)×total/1e4),与
   layers['counts'] 逐格核对);面板分数 = 面板基因 log1p(CP10k) 均值;
   rho = 单细胞 Spearman;深度对照 = rho(total_gene_umi, 面板分数)。
3. GSEA 层:每个 TE×细胞类型内,逐基因 Spearman(基因 log1p-CP10k, TE UMI)
   为排序统计量,gseapy prerank(weighted KS,置换检验);深度对照表用
   总基因 UMI 替代 TE 作排序变量;两侧都显著的条目判为 RNA 含量混杂。
   注意:本模块 GSEA 用 gseapy,与流水线 rnaseq_ora_gsea 的 R 引擎口径相近
   但非同一实现(NES/FDR 细节可能有差),跨模块数值不直接互比。
4. 家族层:rmsk `family_id` 成员的 UMI 求和为家族分数,或成员 log2FC 取
   median 为家族位移;重复 1–3 的读数口径。

**生物学意义:** TE(尤其是 ERV 家族)的表达受表观调控松弛影响,在衰老组织中
可与 SASP、干扰素、细胞周期阻滞等衰老程序共变;本模块把"TE 伴随哪些程序
位移、同细胞耦合是否超过测序深度假象"量化为可复核的表格与图,支撑
"TE 是衰老驱动因素还是伴随标记"的判读。三层互证(机会校正、深度对照、
GSEA 深度裁剪)是为了把组成效应与 RNA 含量混杂从共变中剥离;剥离后仍
重复的格局才可作为"特征基因集位移/状态共变"陈述,不作通路激活或因果
结论(依据:HERVK_RVLP_diagnosis 排查口径,Liu et al. 2023 的机制链为
待检验假设而非本模块读数)。

## 4. 参考文献

- Liu X, et al. Resurrection of endogenous retroviruses during aging reinforces senescence. Cell (2023). DOI:10.1016/j.cell.2023.06.014(机制假设来源)
- Subramanian A, et al. Gene set enrichment analysis. PNAS (2005). DOI:10.1073/pnas.0506580102(GSEA 统计框架)
- gseapy 文档(fangwlin/gseapy;prerank 实现)
- 本模块口径出处:HERVK_RVLP_diagnosis/README.md §8(2026-12-15 排查)
