# function — 功能富集分析模块(GO/KEGG、GSEA、GSVA)

对差异表达结果做功能解读:`function_go_kegg`(上下调基因 GO/KEGG
过表征,clusterProfiler)、`function_gsea`(排序基因集富集,fgsea)、
`function_gsva`(样本级通路活性,自研 Python GSVA)。同目录
`pseudobulk_ora_gsea/`、`rnaseq_ora_gsea/`、`sv_go_kegg/` 为独立子模块
(各有 README,不在本文档范围);`bin/map_gmt_orthologs.py` 是独立预处理脚本
(跨物种 GMT 符号翻译,不接线,见 §2);polygenomes 变体见 `polygenomes/`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir` (config) | 差异表达目录(上游 DESeq2 的 `outdir`,默认 `output/diff_expression`):go_kegg 取 `{indir}/{contrast}/TEcount/{contrast}.TEcount_Gene.name.tsv`,gsea 取 `{indir}/{contrast}/TEcount/{contrast}.TEcount_Gene.tsv`(缺失即报错) |
| `counts_dir` (config) | featureCounts 计数目录(gsva 用):`all_paired_featureCounts.tsv` / `all_single_featureCounts.tsv`,按 `paired_samples`/`single_samples` 是否非空决定取哪些 |
| `comparisons` (config) | `{contrast: {"control_group_name", "experimental_group_name"}}` 对比定义;contrast 不在其中直接 `ValueError` |
| `Params.function.gsea.gmt` (config) | GSEA 基因集 GMT(必需,存在性校验;示例 json 写作 `Params.function.gmt`,以 .smk 为准) |
| `Params.function.gsva.gmt` (config) | GSVA 基因集 GMT(必需) |
| `genome.references.geneIDAnno` (config) | 基因 ID 注释(gsea 用;注意取的是 `genome.references` 下,错误信息/示例 json 写作 `genome.geneIDAnno`) |
| `genome.gtf` (config) | GTF(gsva 的基因 ID → 名转换,必需) |

### 1.2 输出

```
# function_go_kegg(每 contrast;图按 formats 每种格式一份,默认 png)
{outdir}/{contrast}/go_back_to_back.<fmt> / kegg_back_to_back.<fmt>
{outdir}/{contrast}/go_up.csv / go_down.csv / kegg_up.csv / kegg_down.csv
{outdir}/{contrast}/up_genes.txt / down_genes.txt

# function_gsea(每 contrast;图默认 jpeg)
{outdir}/{contrast}/GSEA/TEcount_Gene_GSEA.<fmt> / TEcount_Gene_GSEA.csv
(+ TEcount_Gene_GSEA.rnk 排序列表、GSEA/enrichment_plots/<通路>_enrichment.<fmt>,
脚本内产物)

# function_gsva(全队列;热图默认 png)
{outdir}/gsva/gsva_scores.tsv          # geneset × 样本富集评分
{outdir}/gsva/gsva_heatmap.<fmt>       # 聚类热图
{outdir}/gsva/expression_tpm.tsv       # 中间产物:TPM 标准化矩阵
```

回执:`{outdir}/{contrast}/go_kegg.sh`、`gsea.sh`、`{outdir}/gsva/gsva.sh`;
日志 `{logdir}/../group/function/{contrast}.*.log`、`{logdir}/function/gsva.log`。

### 1.3 参数

config 位于 `Params.function` 下:

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.function.species` | `-s`(go-kegg)/ `--title` 文案 | `mouse` | 物种(org.Mm/org.Hs 注释库选择;gsva 图标题) |
| `Params.function.go_kegg.lfc_cut` | `--lfc-cut` | 1 | 上下调基因 log2FC 阈值 |
| `Params.function.go_kegg.p_cut` | `--p-cut` | 0.05 | 显著性阈值 |
| `Params.function.go_kegg.top` | `--top` | 10 | 每侧展示条目数 |
| `Params.function.go_kegg.formats` | `--format`(可重复) | `[png]` | 输出图片格式(多种同时输出);合法值 png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba(matplotlib 全集;R 侧 ggsave 设备集)。go-kegg.r 是 R 脚本,仅受理 ggsave 设备集,pgf/raw/rgba 传入即报错 |
| `Params.function.gsea.gmt` | `-g`(gsea) | — | 必需 |
| `Params.function.gsea.formats` | `--format`(可重复) | `[jpeg]` | GSEA 图输出格式(同上;gsea.r 为 R 脚本,ggsave 设备集) |
| `Params.function.function_gsea.order_by` | `-s`/`--order-by` | `fixed` | GSEA 瀑布图通路纵轴顺序:`fixed`=通路名字典序(固定,跨对比一致)、`NES`=按 NES 降序、`padj`=按 padj 升序、`pval`=按 pval 升序(padj/pval 并列时按 NES 降序,再按通路名);只影响瀑布图,top5 富集小图仍按 NES 取前 5 |
| `Params.function.gsva.gmt` | `-g`(gsva) | — | 必需 |
| `Params.function.gsva.formats` | `-f`/`--format`(可重复) | `[png]` | GSVA 热图输出格式(matplotlib 全集) |
| `genome.references.geneIDAnno` | `-a`(gsea) | — | 必需 |
| `genome.gtf` | `normalization.py --gtf` | — | 必需 |
| (threads) | — | 1 | 各规则 `rule_res` 可覆盖 |
| (mem_mb) | — | 8000 | 资源声明 |

直接调用示例(引擎命令,与规则生成的回执一致;`--format` 可重复传,
R 侧脚本仅受理 png pdf svg ps eps tif tiff jpg jpeg):

```bash
Rscript modules/function/bin/go-kegg.r \
    -i out/diff_expression/treat_vs_ctrl/TEcount/treat_vs_ctrl.TEcount_Gene.name.tsv \
    -o out/function/treat_vs_ctrl -s mouse \
    --lfc-cut 1 --p-cut 0.05 --top 10 --format png

Rscript modules/function/bin/gsea.r -m Gene \
    -g geneset.gmt \
    -i out/diff_expression/treat_vs_ctrl/TEcount/treat_vs_ctrl.TEcount_Gene.tsv \
    -o out/function/treat_vs_ctrl -a geneIDAnno -t treat_vs_ctrl --format jpeg

python modules/function/bin/normalization.py \
    -i out/counts/all_paired_featureCounts.tsv \
    -o out/function/gsva/expression_tpm.tsv \
    --method tpm --gtf annotation.gtf --convert-gene-name
python modules/function/bin/gsva.py \
    -i out/function/gsva/expression_tpm.tsv -g geneset.gmt \
    -o out/function/gsva --title "GSVA (mouse)" --format png
```

## 2. 跨物种 GMT 翻译(`bin/map_gmt_orthologs.py`,独立脚本,不接线)

异种 GMT 送进 `go-kegg.r --gsets`(以及 `pseudobulk_ora_gsea` 的 `gsets`)前要先翻译:引擎按 SYMBOL 硬匹配,不做物种映射。本脚本只做这一步预处理,不参与任何 rule。本节按「映射文件来源 → 文件内容 → 从 human GMT 到目标物种 GMT 的步骤」组织,以本次 `GSI_human.gmt` → `GSI_mulatta.gmt`(NCBI 来源)为例。

### 2.1 调用与参数

```bash
python modules/function/bin/map_gmt_orthologs.py \
    --gmt GSI_human.gmt --target-species macaque --source-species human \
    --homolog-source ncbi \
    --target-symbols /data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/GCF_049350105.2_T2T-MMU8v2.0_genomic.sorted.gtf.gz \
    --out GSI_mulatta.gmt --report GSI_human_to_mulatta_unmapped.tsv \
    --fallback-report GSI_human_to_mulatta_fallback.tsv
```

| 参数 | 默认 | 说明 |
|---|---|---|
| `--gmt` / `--out` / `--report` | — | 输入 GMT、输出 GMT、未映射成员报告 |
| `--target-species` / `--source-species` | — / 推断 | `human\|mouse\|macaque`;`--homolog-source ncbi` 必填 source |
| `--homolog-source` | `auto` | 同源来源:`auto`(本地表,否则 Ensembl REST)、`local`(只本地表)、`ncbi`(NCBI Gene orthologs,从 `--ncbi-dir` 读)、`rest`(只 Ensembl REST) |
| `--ncbi-dir` | `/data/16T/Database/Reference/geneset/orthologs/ncbi` | `ncbi` 来源的原料目录(见 §2.2) |
| `--homolog-table` | — | 显式同源表(表头含 `<species>_gene` 两列;有 `orthology_type` 列时只取 `one2one`/`1:1` 行) |
| `--homolog-root` | `/data/16T/Database/Reference` | 未给 `--homolog-table` 时在此目录下找文件名/表头含 homolog/ortholog 的 `*.tsv`,按成员覆盖数选最优 |
| `--symbol-fallback` | `on` | 无 ortholog 行的成员是否保留原符号(`on\|off`) |
| `--target-symbols` | 空 | 目标物种注释符号表(GTF/GTF.gz 的 `gene_name`/`gene` 属性、带 `gene_name`/`gene_symbol`/`symbol` 表头的表格、或每行一个符号的文本);给出时回退只对表内符号生效并标 `verified=yes`,不给则无条件回退并标 `verified=no` |
| `--fallback-report` | 空 | 回退决策清单输出路径 |

### 2.2 映射文件:来源

| 来源 | 选用方式 | 文件 | 来源与日期 |
|---|---|---|---|
| Ensembl BioMart | `--homolog-source auto`(默认)/`local` | `/data/16T/Database/Reference/geneset/orthologs/mmul_human_1to1.tsv` | Ensembl BioMart `mmulatta_gene_ensembl`(Mmul_10)× `hsapiens` homologs,`https://www.ensembl.org/biomart/martservice`,2026-12-05 检索 |
| NCBI Gene orthologs | `--homolog-source ncbi` | `/data/16T/Database/Reference/geneset/orthologs/ncbi/` 下 3 个文件 | NCBI FTP:`gene_orthologs.gz`、`Homo_sapiens.gene_info.gz`(Last-Modified 2026-12-22,2026-12-24 下载);`Macaca_mulatta.gene_symbols.tsv` 2026-12-24 由 T2T GTF 派生。md5/大小、复现命令见 `orthologs/ncbi/README.md` |

Ensembl 只有恒河猴 `Mmul_10`,没有 T2T 版本;T2T 版同源只能走 NCBI(或同名回退)。

### 2.3 映射文件:具体内容

| 文件 | 列 | 行数 | 示例 / 说明 |
|---|---|---|---|
| `orthologs/mmul_human_1to1.tsv` | `mmul_gene, human_gene, mmul_ensembl_id, human_ensembl_id, orthology_type, orthology_confidence, percent_identity_human` | 19,341 | `CCNF / CCNF / ENSMMUG00000000001 / ENSG00000162063 / ortholog_one2one / 1 / 97.3282`(7 列,制表符分隔);过滤条件 `ortholog_one2one` + `orthology_confidence=1`;ID 层严格 1:1,符号层不唯一(18,749 唯一 human / 16,675 唯一 mmul;SNORA72、Y_RNA、RNU6-* 等 snRNA/snoRNA 多 ID 共符号) |
| `orthologs/ncbi/gene_orthologs.gz` | `#tax_id, GeneID, relationship, Other_tax_id, Other_GeneID` | 全物种;9606↔9544 共 17,589 行 | `9606 1017 Ortholog 9544 711002`(human CDK2 ↔ macaque CDK2);`relationship` 恒为 `Ortholog`;human↔macaque 两侧各 17,589 唯一 GeneID,严格 1:1 |
| `orthologs/ncbi/Homo_sapiens.gene_info.gz` | NCBI gene_info 16 列(首行 `#tax_id GeneID Symbol ...`) | taxid 9606 共 194,230 行 | `9606 1017 CDK2 ...`;只取 `GeneID`/`Symbol` 两列;唯一符号 194,077 |
| `orthologs/ncbi/Macaca_mulatta.gene_symbols.tsv` | `GeneID, symbol` | 44,631 | `711002 CDK2`;从 T2T GTF `gene` 行的 `db_xref "GeneID:..."`(数字 ID)与 `gene "..."`(符号)提取——`gene_id` 属性本身写的是符号;唯一符号 44,250 |

由 NCBI 三份文件得到 human 符号→macaque 符号:17,589 个 GeneID 对 → 17,585 个符号对(4 对一侧无符号被跳过;符号重复时 first match wins,本例无)。

### 2.4 从 human GMT 到恒河猴 GMT 的步骤

以 `GSI_human.gmt`(13 集、1,468 条目 / 817 唯一符号)为例:

1. 读入 human GMT:每行 = 集名、term ID、成员(human 符号)。
2. 构建符号映射字典:
   - NCBI:取 `gene_orthologs` 的 9606↔9544 对(17,589)→ 两侧 GeneID 各换成符号(human `gene_info` / macaque 符号表)→ human 符号→macaque 符号(17,585 条);
   - Ensembl:直接读 `mmul_human_1to1.tsv` 的 `human_gene`→`mmul_gene`(one2one 行)。
3. 逐集逐成员转换:
   - 成员在字典里 → 写字典给的目标符号(GSI:790/817 符号);
   - 不在字典里且 `--symbol-fallback on` → 若该符号在 `--target-symbols`(本例 T2T GTF,44,250 符号)里则原样保留,记 `symbol_identity_fallback`、verified=yes(GSI:13 符号 / 49 条目);
   - 仍无 → 记入 `--report`(`no_ortholog`,GSI:14 符号 / 24 条目)。
4. 集内去重:同一集合中映射后重复的目标符号只保留先出现者(丢弃数打印 `dup_dropped`;GSI 为 0)。
5. 写出 `--out` GMT(集名、term ID、目标物种符号…)、`--report`、`--fallback-report`;整集全未映射则该行不写出。

CDK2 算例(GSI `Cell Cycle` 集):`CDK2` → human GeneID `1017` → 同源对 `9606 1017 ↔ 9544 711002` → macaque 符号 `CDK2` → 输出 `GSI_mulatta.gmt` 中写出 `CDK2`。

### 2.5 输出文件

| 文件 | 内容 |
|---|---|
| `--out` | GMT:通路名、term ID(原 GMT 第二列)、目标物种基因符号… |
| `--report` | `set_name, member, reason`(未映射成员,reason 为 `no_ortholog`) |
| `--fallback-report` | `set_name, member, reason, verified`(`reason` 为 `symbol_identity_fallback` 或 `symbol_identity_fallback_unverified`) |

脚本不输出映射率汇总,需从上述报告自行汇总。

### 2.6 边界与本次结果

- 两套来源都只用直系同源对:Ensembl 限 `ortholog_one2one`;NCBI 的 human↔macaque Ortholog 对在 GeneID 层为严格 1:1(17,589:17,589)。非 1:1 或缺失的人类基因只能靠同名回退,且要求 `--target-symbols` 注释表里有该符号。
- `GSI_human.gmt`(817 个唯一符号,`--target-symbols` 均用 T2T GTF)在两来源下的覆盖:
  - NCBI(本次交付):同源对 790 + 同名回退 13(49 条目)= 803/817,余 14 符号 / 24 条目(CDK11A、H2BC12L、H2BC3、HAUS3、MZT2A、POM121、PPP2R3B、TK1、TUBA3C、TUBA3D、TUBA4B、TUBB2B、TUBB8、TUBB8B);
  - Ensembl(`auto`/`local`):1:1 715 + 回退 91(190 条目)= 806/817,余 11;H2BC12L→H2BC12 集内重复 6 条被去重。1:1 层 NCBI 多覆盖 86 个(CDK2、CDKN2A、BIRC5、HDAC1 等),Ensembl 独有 11 个(TK1、TUBA1C、TUBB2B 等);
  - 若以 Ensembl Mmul_10 `geneIDAnnotation.csv` 作 `--target-symbols`,Ensembl 只回退 49 个(764/817):CDK2、CDKN2A、HUS1、RNF8 等不在该注释里。
- 已交付 `/data/16T/Database/Reference/geneset/GSI_mulatta.gmt`(2026-12-24,NCBI 来源):13 集、1,444/1,468 条目 = 803/817 唯一 human 符号(98.3%,逐集 0.961–1.000),无集内重复;1,340/1,444 条目落在当前表达宇宙(`gsea.rnk`,15,721 符号)。配套 `orthologs/GSI_human_to_mulatta_unmapped.tsv`(14 符号)、`orthologs/GSI_human_to_mulatta_fallback.tsv`(49 条回退)、`mapping_rate_report.tsv` 的 `GSI::*` 行(type=`gmt+ncbi_ortholog+symbol_fallback`)。

## 3. 算法原理与生物学意义

- **GO/KEGG(go-kegg.r,clusterProfiler `enrichGO`/`enrichKEGG`)**:按
  `lfc_cut` + `p_cut` 把 DESeq2 结果分为上调/下调基因集,对 GO
  (BP/MF/CC)与 KEGG 通路做超几何检验过表征,BH 校正;`*_up/down.csv`
  为条目表(ID、Description、pvalue、p.adjust、geneID、Count),
  back-to-back 双向条形图上下对照,`up/down_genes.txt` 是两个基因集
  本体。读法:优先看 p.adjust 显著且 Count 不小的条目,方向由上/下
  调侧决定;
- **GSEA(gsea.r,fgsea)**:基因按 DESeq2 统计量排序成 .rnk,fgsea
  计算每基因集的富集沿排序分布的加权 KS 统计量与 NES(标准化富集
  分数)、padj;`TEcount_Gene_GSEA.csv` 每行一个通路(NES、padj),
  顶部通路出富集曲线图;汇总条形图按 padj < 0.05 双档着色(显著
  #D73027、ns 灰),图例注明阈值口径。与过表征不同,GSEA 不设基因
  截断,能捕捉协同微弱变化的通路;
- **GSVA(gsva.py,自研 Python 实现)**:TPM 标准化(`normalization.py`)
  后,逐样本对每基因集计算 KS 型富集评分(rankdata 累积统计,符号约定
  与 GSVA/GSEA 一致),输出 geneset × 样本评分矩阵与聚类热图——把
  「基因差异」提升为「样本级通路表型」,可与分组/临床表型并列解读。

生物学意义:富集分析把基因列表翻译成生物学过程/通路语言;GO/KEGG
回答「哪些过程过表征」,GSEA 回答「哪些通路整体偏移」,GSVA 回答
「每个样本的通路活性谱」。注意 gsva 为自研实现(非 R GSVA 包),评分
仅供相对比较。

## 4. 参考文献

1. clusterProfiler —— https://github.com/YuLab-SMU/clusterProfiler
   (Yu G, Wang LG, Han Y, He QY. *clusterProfiler: an R package for
   comparing biological themes among gene clusters*. OMICS 16(5):284-287,
   2012. DOI: 10.1089/omi.2011.0118.)
2. fgsea —— https://github.com/ctlab/fgsea
3. Hänzelmann S, Castelo R, Guinney J. *GSVA: gene set variation analysis
   for microarray and RNA-seq data*. BMC Bioinformatics 14:7, 2013.
   DOI: 10.1186/1471-2105-14-7.(方法概念;本模块为自研 Python 实现)
4. Subramanian A et al. *Gene set enrichment analysis: a knowledge-based
   approach for interpreting genome-wide expression profiles*. PNAS
   102(43):15545-15550, 2005. DOI: 10.1073/pnas.0506580102.
