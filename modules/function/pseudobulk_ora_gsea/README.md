# pseudobulk_ora_gsea — scRNAseq pseudobulk 结果的 GO/KEGG 富集子模块

`modules/function` 的布局 C 子工具。扫描 scRNAseq pseudobulk 输出树，对每个
`(counter, mode, tissue, contrast, cell_type)` 单元的 DEG 表做 up/down 分开的
GO/KEGG 富集，引擎复用父目录 `modules/function/bin/go-kegg.r`（clusterProfiler +
org.Hs/Mm/Mmu.eg.db，human/mouse/macaque）。te 模式同样受理（TE 名称无法映射
基因库时产空表，属正常结果）。

## 1. 模块输入输出与参数

### 1.1 输入（pseudobulk 输出契约）

```
<root>/<tissue>/<counter>/deg_pseudobulk{,_gene,_te}/
    deg_<tissue>/<contrast>/<cell_type>/<contrast>_<cell_type>_DEG.csv
```

`root` 空则取 `indir`（subworkflow 传上游 pseudobulk 的 `outdir`，即
`diff/pseudobulk`）。列为 `gene, cell_type, comparison, baseMean, log2FC,
lfcSE, stat, pval, pval_adj, significant`；映射 `--gene-col gene --value-col
log2FC --p-col pval_adj`。`<tissue>` 目录与 `deg_<tissue>` 目录必须一致；
`all_pseudobulk_DEG.csv`（聚合表）不在扫描范围。单元发现由
`modules/function/bin/discover_units.py` 在 checkpoint 规则里完成，路径知识只写在该引擎与
`.smk` 的 input 函数两处（同一契约）。共享锚点对比（同一 contrast 注册在
多个 comparison 键下）的别名映射一并写入
`<outdir>/function/go_kegg/unit_alias.tsv`（`counter/tissue/alias/canonical`）：
alias 单元的 GO/KEGG 直接复用 canonical 单元产物，GSEA 仅复制 canonical 的
`gsea.csv` 后重绘图，均不重复计算。

### 1.2 输出

`<outdir>/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/`，
每单元 11 个文件（与 go-kegg.r 产物同构，零富集时也全部产出）：

`go_up.csv` `go_down.csv` `kegg_up.csv` `kegg_down.csv` `gset_up.csv` `gset_down.csv`
`go_back_to_back.<fmt>` `kegg_back_to_back.<fmt>` `up_genes.txt` `down_genes.txt`
`go_kegg_sets.gmt`（六表 term 全体 + `go_kegg.gsets` 自定义集全量的成员 GMT：
集名=清洗后通路名、描述列=term ID；自定义集成员=GMT 原成员(SYMBOL 硬匹配，
不做物种映射)；GSEA 的基因集与检验背景即此全库）

每单元另有 `GSEA/` 子目录(gsea.r 产物；基因集数据驱动=该单元
`go_kegg_sets.gmt`，不需用户配置)：`gsea.rnk`（排序列表）、
`gsea.csv`（fgsea 结果表 + ORA 拼接列：`pathway` 集名、`id` term ID、
fgsea 标准列，以及 `ora_up_padj/ora_up_k/ora_up_K` 与
`ora_down_padj/ora_down_k/ora_down_K`——ORA 显著项是否也 GSEA 显著
可直接从行内读出；`padj` 为全库(term 并集)上的 BH 校正）、
`gsea.<fmt>`（瀑布图）、`enrichment_plots/`（top 基因集富集曲线图）。

配置 `set_focus.sets` 时每单元每焦点基因集另有 `set_focus/<set>/` 子目录
（`modules/function/bin/ora_vs_gsea.py` 产物）：`<figure>.<fmt>`（焦点图,按 `set_focus.figures`
每选中一种图型一份,默认三份:`ora_vs_gsea.<fmt>` ORA-vs-GSEA 焦点图、
`single_panel.<fmt>` 单面板融合图、`rank_aligned.<fmt>` set-locus 单图）、
`ora.tsv`（自定义 GMT 全集的 up/down 超几何 ORA 表）、`data_es_curve.tsv`
（运行富集分数曲线数据）、`data_ranked_set_members.tsv`（排序成员表）。

配置 `set_focus.sets` 且 `set_focus.chain` 为 true 时,凡 design 中同一
comparison 含 >= 2 个连续对比(experimental[i] == control[i+1])的链,每
`(comparison, cell_type, set)` 另产一张链图（`modules/function/bin/set_locus_chain.py` CLI,
消费 pseudobulk 步骤写出的 `compare_design.json` 与各对比的 set_focus 数据表）：
`<outdir>/function/go_kegg/{counter}/{mode}/{tissue}/set_locus_chain/
{comparison}/{cell_type}/{set}/set_locus_chain.<fmt>` + 同目录回执 `.sh`。
链清单 `<outdir>/function/go_kegg/set_locus_chains.tsv` 由
`modules/function/bin/discover_chains.py` 在 `pseudobulk_ora_gsea_set_locus_chain_index`
checkpoint 里产出。单对比 comparison 不产链图(rank_aligned 单图已覆盖)。
跨细胞 NES 总览图 `pseudobulk_ora_gsea_cross_cell` 另产
`<contrast>/cross_cell/<set>/cross_cell_NES_overview.{fmt}` + 同名 TSV;无可画
组合不产任何文件（原因留档在索引），组合归属由索引 `cross_cell_index.tsv` 决定（见 §1.7）。

图按 `formats` 每种格式一份（默认 png）。单元清单
`<outdir>/function/go_kegg/units.txt`、跨细胞索引
`<outdir>/function/go_kegg/cross_cell_index.tsv` 与完成哨兵
`<outdir>/function/go_kegg/enrichment.done`（node.py 注册的面板产物）落在
`go_kegg/` 根目录。

### 1.3 参数（Params.function.pseudobulk_ora_gsea）

| 键 | 说明 | 默认 |
|---|---|---|
| `enabled` | node.py 读取;true 才注册 `enrichment.done` 进 DAG | 必填 |
| `root` | pseudobulk 根目录;空则用 `indir` | null |
| `modes` | 参与富集的 DEG 模式;**唯一合法值 gene**,all(基因+TE 混行,遗留口径)与 te(TE 名无法映射 GO/KEGG,富集恒为空)均为非法值,由 schema enum 拒绝,smk 不做校验;缺省(不设/`[]`)= gene | `[]` |
| `counters` | 参与富集的计数器(cellranger/scTE);显式设置才限定,缺省(不设/`[]`)=照单全收 | `[]` |

按规则分段(每段独立出图,各带 `formats`/`dpi`;参照 modules.md
「嵌套参数段」与 decoil 的 structure/plot/compare):

`go_kegg`(pseudobulk_ora_gsea_go_kegg,GO/KEGG 超几何 ORA):

| 键 | 说明 | 默认 |
|---|---|---|
| `species` | human / mouse / macaque。workflow 运行由 node.py 按 `genome.default` 推导自动补齐;显式配置与推导不一致时生成期直接报错(不静默替换);run_module 单独运行不经 node.py,需显式给出 | 由 `genome.default` 推导 |
| `lfc_cut` / `p_cut` | 上下调基因阈值 | 1 / 0.05 |
| `top` | 图中每方向条目数 | 10 |
| `formats` | 双向条形图格式,多种同时输出(合法值 png pdf svg ps eps tif tiff jpg jpeg;go-kegg.r 为 R 脚本,ggsave 设备集,pgf/raw/rgba 传入即报错) | `["png"]` |
| `dpi` | 位图 DPI | 300 |
| `gsets` | 自定义基因集 GMT 路径列表(可多个,与 GO/KEGG 的关系由 `gsets_mode` 决定):每个 GMT 经 `enricher()`(TERM2GENE=集→成员 SYMBOL,TERM2NAME=集名)对 up/down 基因各跑一次,产出 `gset_up.csv`/`gset_down.csv`(与 go/kegg 四表同 schema);term ID 口径=GMT 第二列非空用它、否则用集名本身;成员按 SYMBOL 硬匹配不做物种映射;自定义集并入 `go_kegg_sets.gmt`(并入范围随 `gsets_mode`),名称进碰撞普查(叠加模式查全注释 GO+KEGG+自定义、覆盖模式只查自定义集内部;描述被 ≥2 个 ID 共享则加碰撞后缀:GO/KEGG 为 " (ID)",自定义集为固定标记 " (gset)"、同名自定义集按注册序递增 " (gset:2)"…;自定义集不用 " (ID)" 形,因其 term ID 可为 URL,`norm_set` 的封闭词表剥不掉)。集合成员(基因内容)不因后缀改变;" (gset)" 系命名为保留字,自定义集名请勿自带。GMT 需要同源映射时用独立脚本 `modules/function/bin/map_gmt_orthologs.py` 预处理(不接线);node.py 生成期对 GMT 成符 SYMBOL 大小写口径做启发式物种检查,疑似跨物种只警告不拦截 | `null` |
| `gsets_mode` | gsets 与 GO/KEGG 的关系:`override`(默认)=覆盖,只执行自定义基因集——GO/KEGG 四表出空表(同 schema,消费端按"未检验"padj=1 补齐)、不产 go/kegg back-to-back 图、`go_kegg_sets.gmt` 只含自定义集(GSEA 只测自定义集);`additive`=叠加,GO/KEGG 四表照旧 + gset 表、全库合并进 gmt。gsets 为空时本参数无效,始终跑 GO/KEGG | `"override"` |

`gsea`(pseudobulk_ora_gsea_gsea,fgsea;基因集数据驱动=该单元
`go_kegg_sets.gmt`(GO+KEGG+自定义全库),ORA 显著性拼接自该单元六表;
`set_focus` 复用该单元 `go_kegg_sets.gmt` 与本段 `value_col`,单一事实源,
配置层不再提供基因集路径):

| 键 | 说明 | 默认 |
|---|---|---|
| `value_col` | GSEA 排序列(`stat` = DESeq2 Wald 统计量,推荐;`log2FC` = 效应量) | `stat` |
| `min_size` / `max_size` | fgsea 基因集与排序列表交集大小上下限 | 15 / 500 |
| `formats` | 瀑布图格式(gsea.r,ggsave 设备集) | `["png"]` |
| `dpi` | 位图 DPI | 300 |

`set_focus`(pseudobulk_ora_gsea_set_focus,ORA-vs-GSEA 焦点表与图;按单元批处理):

| 键 | 说明 | 默认 |
|---|---|---|
| (无 `sets` 键) | 焦点集名单数据驱动:六表 ORA 显著集由 `sig_sets.tsv` checkpoint 派生,不接受外部传入 | — |
| `figures` | 焦点图型列表,可多选:`ora_vs_gsea`(GSEA 三联 + 火山图)、`single_panel`(火山图 + 成员 barcode + log2FC 密度单面板)、`rank_aligned`(set-locus 单图:rank metric + running ES + barcode 三层,委托 `modules/function/bin/set_locus_chain.py`,标注 ORA 统计与 GSEA NES/padj);每图型产出 `<figure>.<fmt>` | 三者全出(空列表 `[]` = 仅出表:只产 `ora.tsv` 与数据表,不出任何焦点图) |
| `legend` | 焦点图图例中基因集的称呼(如 `Senescence`) | `Gene-set` |
| `chain` | 是否产出设计链合并图 set_locus_chain(同一 comparison >=2 个连续对比的面板竖直堆叠为一图;面板标签/正负侧注自动取 design 组名,翻转核心基因 = 首面板 ORA 方向显著且末面板反号显著,两面板同标);false 关闭 | true |
| `chain_max_labels` | 链图与 rank_aligned 单图中引线标签基因数上限(按首面板 \|秩次指标\| 取最大) | 5 |
| `formats` | 焦点图格式(matplotlib savefig 全集) | `["png"]` |
| `dpi` | 位图 DPI | 300 |
| `force_rerun` | 批处理忽略每集合的 mtime 缓存强制重算(默认 false:产物齐备且不早于输入则跳过) | false |

### 1.4 直接调用引擎

```bash
Rscript modules/function/bin/go-kegg.r \
  -i <contrast>_<cell_type>_DEG.csv -o <unit_outdir> -s macaque \
  --gene-col gene --value-col log2FC --p-col pval_adj \
  --lfc-cut 1 --p-cut 0.05 --top 10 --format png
```

单元发现引擎：

```bash
python modules/function/bin/discover_units.py \
  --root <pseudobulk_root> --modes '[]' \
  --mode-dirs '{"all":"deg_pseudobulk","gene":"deg_pseudobulk_gene","te":"deg_pseudobulk_te"}' \
  --out units.txt
```

ORA-vs-GSEA 焦点图引擎(NES/padj 读自该单元 `GSEA/gsea.csv`,须先跑
`pseudobulk_ora_gsea_gsea`;`--value-col` 必须与其 `gsea.value_col` 一致):

```bash
python modules/function/bin/ora_vs_gsea.py \
  -i <contrast>_<cell_type>_DEG.csv -u up_genes.txt -d down_genes.txt \
  -g geneset.gmt -s KEGG_CELLULAR_SENESCENCE --legend-prefix Senescence \
  -c GSEA/gsea.csv --value-col stat -o set_focus/KEGG_CELLULAR_SENESCENCE \
  -f png -f pdf --dpi 300 \
  -F ora_vs_gsea single_panel rank_aligned
```

`-F/--figures` 选图型(多值或逗号拼接均可,如 `-F single_panel,rank_aligned`),
默认三者全出;只要 `single_panel`/`rank_aligned` 时不读 `GSEA/gsea.csv`。

批处理模式(规则实际调用形态,一次加载单元输入后遍历名册显著集合):

```bash
python modules/function/bin/ora_vs_gsea.py ... -o <unit>/set_focus \
  --sets-roster sig_sets.tsv \
  --unit scTE/gene/<tissue>/<contrast>/<cell_type> \
  -f png -f pdf -F ora_vs_gsea single_panel rank_aligned \
  --done-file <unit>/set_focus.done
```

引擎按 `sig_sets.tsv` 的 `sig_cells` 取该单元显著集合,逐集合写入
`set_focus/<set_token>/`;产物齐备且不早于输入 mtime 的集合自动跳过
(`force_rerun` / `--force-rerun` 强制重算),全部成功后写哨兵 `set_focus.done`。

### 1.4.1 基因级限制与流程配置

`gsea` 与 `set_focus` 属基因集规则,**限基因级单元**(`mode` = `gene`/
`all`):TE 级(`mode = te`)单元的标识符为 TE 名,与基因集零重叠,规则
输入函数直接 ValueError 拒绝,targets 亦过滤 te 单元;链选型层同样跳过
te 行(`reason` 注明)。GO/KEGG 不受此限制。

pipeline 配置(`config/scRNAseq.json` 的
`Params.function.pseudobulk_ora_gsea`)已接线:`set_focus.chain`(true)与
`set_focus.chain_max_labels`(5)控制链式图流程;`resources.` 下含
`pseudobulk_ora_gsea_gsea`/`pseudobulk_ora_gsea_set_focus`/
`pseudobulk_ora_gsea_set_locus_chain_index`/
`pseudobulk_ora_gsea_set_locus_policy`/
`pseudobulk_ora_gsea_set_locus_chain`/
`pseudobulk_ora_gsea_set_locus_concordance` 的 threads/mem_mb 资源位。

### 1.5 规则与运行

规则：`pseudobulk_ora_gsea_index`（checkpoint，发现单元）→
`pseudobulk_ora_gsea_go_kegg`（每单元富集）→ `pseudobulk_ora_gsea_gsea`
（每单元 GSEA，恒定调度）→ `pseudobulk_ora_gsea_set_focus`
（每单元一批：遍历 `sig_sets.tsv` 名册该单元显著集,产出全部 `set_focus/<set>/`
表与图,只声明哨兵 `set_focus.done` 为 Snakemake output）→
`pseudobulk_ora_gsea_set_locus`（每 comparison×cell×stem 一批,遍历 chains.tsv 选中集合,只声明 `<stem>.done`）→
`pseudobulk_ora_gsea_set_locus_overview`（每 comparison 一批,只声明 `_overview.done`）→
`pseudobulk_ora_gsea_set_locus_chain_index`（checkpoint，发现设计链，读
`compare_design.json`）→ `pseudobulk_ora_gsea_set_locus_chain`（每链每细胞
类型每集合的堆叠 set-locus 图，仅 `chain` 为 true 时
调度）→ `pseudobulk_ora_gsea_done`（哨兵）→ `pseudobulk_ora_gsea_result`
（面板聚合点，仅 input）。跨细胞规则 `pseudobulk_ora_gsea_cross_cell_index`
（checkpoint，判定每组合 figure/skip）→ `pseudobulk_ora_gsea_cross_cell`
（§1.7）同样聚合进哨兵与
`pseudobulk_ora_gsea_result`（`cross_cell_targets` 按索引分派，仅 gene 模式）。

set-locus 图（rank_aligned 单图与 set_locus_chain 链图共用
`modules/function/bin/set_locus_chain.py` 一套渲染）风格约定：注释文字一律无底衬(透明)、
positive/negative 侧注黑色且固定"左=正端(实验组高)、右=负端"、组名过长自动
换行、图例单行三项、GSEA 统计只标 NES 与 padj、ES 面板不画基因 rug(位置由
barcode 层承担)、不画 log2FC=0 竖线；`value_col` 目前仅支持 `log2FC` 排序
语义。目标文件须用绝对路径(相对路径在 snakemake 9 规则匹配会报
MissingRuleException)。

直接 snakemake（脚本化调用推荐，配置不经 run_module 物化）：

```bash
snakemake -s workflow/Omics/modules/function/pseudobulk_ora_gsea/pseudobulk_ora_gsea.smk \
  --configfile /path/to/pseudobulk_ora_gsea.config.json \
  --cores 24 --resources mem_mb=900000 \
  --sdm=apptainer --apptainer-args "--bind /data/16T" \
  pseudobulk_ora_gsea_result
```

run_module（需要显式 target；`--config` 会被同目录模板物化覆盖，参数请用
点号覆盖或直接改模板副本）：

```bash
python workflow/Omics/run_module.py \
  --snakefile modules/function/pseudobulk_ora_gsea/pseudobulk_ora_gsea.smk \
  --Params.function.pseudobulk_ora_gsea.root=/path/to/pseudobulk_root \
  --Params.function.pseudobulk_ora_gsea.species=macaque \
  -o /path/to/out -t 8 --sdm apptainer \
  --target pseudobulk_ora_gsea_result
```

真实运行配置示例（luanchao 项目，macaque；输出落在
`<outdir>/function/go_kegg/`）：

```json
{
  "indir": "/data/16T/luosg/output/luanchao_mulatta/scRNAseq/diff/pseudobulk",
  "outdir": "/data/16T/luosg/output/luanchao_mulatta/scRNAseq",
  "logdir": "/data/16T/luosg/output/luanchao_mulatta/scRNAseq/log",
  "ROOT_DIR": "/data/16T/luosg/workflow/Omics",
  "env": {
    "env_dir": "/data/16T/Database/env",
    "function": "/data/16T/Database/env/function/function.sif"
  },
  "Params": {
    "function": {
      "pseudobulk_ora_gsea": {
        "modes": [],
        "counters": [],
        "include_subclusters": false,
        "go_kegg": {"species": "macaque"},
        "gsea": {"value_col": "stat"},
        "set_focus": {"legend": "Gene-set", "chain": true},
        "cross_cell": {"row_gate": "ora_sig", "sig": 0.05}
      }
    }
  }
}
```

注意：`--config` 指向的路径会被 run_module 的模板物化覆盖——配置放独立文件，
勿与模板同路径。

### 1.6 任务数量机制(读 Job stats 用)

每条规则的作业展开单位与目标数口径:

| 规则 | 每作业单位 | 目标数 | 过滤生效层 |
|---|---|---|---|
| `pseudobulk_ora_gsea_go_kegg` | 1 单元 | \|units.txt\| | 单元发现层(modes/counters/include_subclusters) |
| `pseudobulk_ora_gsea_gsea` | 1 单元 | \|units.txt\|(gsea_targets 再过滤一次) | 同上 |
| `pseudobulk_ora_gsea_set_focus` | 1 单元(批处理):名册该单元全部显著集的 ora.tsv + 数据表 + figures×formats 图 | 有 ≥1 显著集的单元数(名册 sig_cells 组合在各单元内折叠) | set_focus_targets:modes/counters + sig_cells 门控;单元内按集合走 mtime 缓存 |
| `pseudobulk_ora_gsea_set_locus` | 1 (counter/mode/tissue/comparison/cell_type/stem) 批处理:遍历 chains.tsv 该单元全部选中集合,按集合 mtime 缓存,只声明 `<stem>.done` 标记 | 有选中行的单元数×stem(如 mouse 151 个,旧逐集合展开为 23,252×格式) | 链形裁剪(set_locus_policy) + 输出层 gate |
| `pseudobulk_ora_gsea_set_locus_overview` | 1 (counter/mode/tissue/comparison) 批处理:遍历该对比下 ≥2 细胞类型的选中集合,只声明 `_overview.done` 标记 | 有 ≥2 细胞集合的对比数(如 mouse 6 个,旧逐集合展开为 4,756) | 链形裁剪 + 输出层 ≥2 细胞门控 |
| `pseudobulk_ora_gsea_cross_cell` | 1 (对比×集合×图型×格式) | cross_cell_index.tsv 行×图型×格式 | discover_cross_cell(连续对比经 --designs 排除) |
| 收尾 | go_done / go_result / set_locus_policy | 各 1 | — |

数量级的乘法链在上游:

1. 六表 ORA 显著性(不显著不出)→ `sig_sets.tsv`(单元×集合×显著细胞)→ 按单元折叠为批处理作业(每单元内遍历该单元显著集),DAG 作业数 = 有显著集的单元数,不再随组合数 $S$ 膨胀;
2. 设计链 `set_locus_chains.tsv`(对比链×细胞×集合×行内对比扇出)→ `set_locus_policy_inputs` 按单元索要六表 + `go_kegg_sets.gmt` + `gsea.csv`(2026-12-08 起不再索要 per-set `ora.tsv`,链读数走 `ora_source`);
3. 共享锚 alias 单元各自额外计数。

checkpoint 产物(`units.txt`、`unit_alias.tsv`、`sig_sets.tsv`、`set_locus_chains.tsv`、`cross_cell_index.tsv`)按
`--rerun-triggers mtime` **不随代码改动重算**:改过发现/过滤逻辑后须删这些文件
(或 `--forcerun scRNAseq_pseudobulk_ora_gsea_index` 级联)才会按新代码重建。
目标函数层的 modes/counters 过滤对图/链/cross_cell 目标即时生效;表目标口径由链索引
支配,以重建后的索引为准。

观测示例(2026-12-07,macaque):上游未重建时 Job stats ≈ 10.8 万
(set_focus 表 100,971、图 6,743);上游按 gene 口径重建后 units.txt = 46 行、
sig_sets.tsv = 4,585 行(全部 scTE/gene)。2026-12-21 起 set_focus 改为
单元级批处理:mouse 数据 165 个单元、112,996 个(单元×集合)组合仅 165 个
DAG 作业,解析时间从 >1h 降到 ~5s;产物目录布局与内容不变。

#### 公式化表示

记号:

$$
\begin{aligned}
U &= \left| \mathrm{units.txt} \right|
  && \text{单元数(经 modes/counters/include\_subclusters 过滤)} \\
R &&& \text{名册条目数(} \mathrm{sig\_sets.tsv} \text{ 行,第 } r \text{ 行带显著细胞集 } C_r) \\
S &= \sum_{r \in R} \left| C_r \right|
  && \text{名册组合数(单元} \times \text{集合)} \\
L,\ f(\ell) &&& \text{链行数(} \mathrm{set\_locus\_chains.tsv} \text{),} f(\ell) = \text{链行 } \ell \text{ 的行内对比数} \\
P &= \left| \bigcup_{\ell \in L} \left( \{\ell\} \times \mathrm{contrasts}(\ell) \right) \right|
  && \text{链策略索要的(单元} \times \text{集合)去重数} \\
X,\ F,\ Z,\ T &&& \text{cross\_cell 索引行数、焦点图型数、格式数、链图 stem 数}
\end{aligned}
$$

作业数:

$$
\begin{aligned}
N_{\mathrm{go}} &= U \\
N_{\mathrm{gsea}} &= U \\
N_{\mathrm{focus,fig}} &= S \\
N_{\mathrm{focus,table}} &= S
  \qquad \text{(只给显著单元×集合产表;消费端读六表,} P \text{不再拉表作业)} \\
N_{\mathrm{chain}} &= T \cdot Z \cdot \left| \{ \, \ell \in L : \text{链形合格} \, \} \right| \\
N_{\mathrm{cross}} &= F \cdot Z \cdot X \\
N_{\mathrm{total}} &= N_{\mathrm{go}} + N_{\mathrm{gsea}} + N_{\mathrm{focus,table}}
  + N_{\mathrm{focus,fig}} + N_{\mathrm{chain}} + N_{\mathrm{cross}} + 3
\end{aligned}
$$

数量级展开($\bar{G}$ = 每单元显著集合均数,由六表 ORA 显著性门槛决定):

$$
S \approx U \cdot \bar{G}, \qquad P \approx \sum_{\ell \in L} f(\ell)
$$

表/图作业恒等于 $S$(不显著不出表);$P$ 只决定链策略的读数规模
(按单元读六表,量级 $U$)。因此控制数量级的杠杆依次为:上游显著性
门槛(决定 $\bar{G}$)→ modes/counters($U$、$R$ 的生成侧过滤)。

### 1.7 链图方法选型与适用范围

链规则只对 **ORA 显著**的通路输出:链条的每个对比中该集合的超几何
`padj < 0.05`(up/down 两方向取最小;即链内 max(padj) < 0.05)。不满足
的行保留在 `set_locus_chains.tsv`(`figure = skip`,附 `reason`),不产图。

方法选型分两级 checkpoint:`pseudobulk_ora_gsea_set_locus_chain_index`
产出 `set_locus_chains_raw.tsv`(纯链发现,7 列);
`pseudobulk_ora_gsea_set_locus_policy` 只对链行涉及的基因级单元收集
每单元六张 go-kegg.r ORA 表(`go_up/go_down/kegg_up/kegg_down/gset_up/gset_down`)、
`go_kegg_sets.gmt` 与 `GSEA/gsea.csv`(清单留档
`set_locus_stats_manifest.tsv`,按单元一行),由
`discover_chains.py --policy-in` 经 `ora_source` 按真实统计量注解,写
`set_locus_chains.tsv` 的 `figure` 列。TE 级行(`mode = te`)直接跳过
——基因集不适用于 TE 级 DEG 表(与人基因集零重叠),`reason` 注明。
选型规则:

- **`set_locus`**(`set_locus_chain.<fmt>`):链条含 **≥3 个对比**,或
  链内**所有对比的 GSEA 均显著**(该集合 fgsea `padj < 0.05`)。适合
  集合整体位移可由 GSEA 解释的链:图中展示成员在排序列表的位次、
  running ES 走向与翻转核心基因。
- **`concordance`**(`set_locus_concordance.<fmt>`):其余情况(2 对比
  链且存在 GSEA 不显著的对比)。适合 **ORA 显著而 GSEA 不显著**的
  通路:x/y 分别为两端 log2FC 的单坐标系散点,反对角象限 = 方向翻转
  (回补);命中来源用形状区分(圆 = 仅 A 端、三角 = 仅 B 端、星 =
  双端);顶部与右侧边际密度小图核对"集合整体不位移而个别成员显著"
  这一 GSEA 不显著的成因;注释只写 over-representation (ORA)。

两类方法共享同一引擎(`modules/function/bin/set_locus_chain.py`, `--figures
set_locus|concordance`),由同一规则 `pseudobulk_ora_gsea_set_locus` 产出:输出文件名 {stem}
(`set_locus_chain` / `set_locus_concordance`)即方法,chains.tsv `figure`
列决定哪个 stem 被产出,引擎按 `--figures` 渲染;`pseudobulk_ora_gsea_result`
汇总输出。`pseudobulk_ora_gsea_set_locus_overview` 按 (comparison x set)
产模式总览(`nes_slope_matrix` 轨迹+矩阵 + `summary.tsv`),行集 = chains.tsv 中选型非 skip 且覆盖
>= 2 个 cell_type 的行(单细胞组合不注册目标、不产任何文件,与 cross_cell
`single_significant_cell` 同口径);对比标签取
compare_design.json 的 `control_group_name vs experimental_group_name`
(对照组 vs 实验组,原名不改)。

## 响应模式分类方法(两层)

三个判定指标:ORA up/down padj(超几何,BH 校正;差异基因表两个尾部的成员
过表征,分方向各检一次)、GSEA NES(fgsea 全排序;基因集沿表达排序的净
位移)、GSEA padj(净位移的置信)。ORA 看尾部、GSEA 看净偏移:同向 = 协调
变化,不一致 = 局部响应或内部再分配(不一致本身是信息)。

第一层——单步(每个对比)的响应性质,六类:

| 类型 | 判据 | 生物学意义 |
|---|---|---|
| 协同上移 coherent_up | GSEA 显著且 NES>0,ORA up 显著 | 基因集转录特征协调上移(mRNA 层面,不等同通路/蛋白激活) |
| 协同下移 coherent_down | GSEA 显著且 NES<0,ORA down 显著 | 转录特征整体下移 |
| 双向再分配 bidirectional | ORA up、down 双向显著且强度相当(\|-log10 padj 差\|<2);偏侧时记 mixed | 成员分上、下两群、净偏移≈0;内部异质性/重塑,不可按单向叙事 |
| 局部响应 local_up/local_down | 仅一侧 ORA 显著,GSEA 不显著 | 少数成员过阈值进入尾部、整体特征未位移;只可表述为部分成员变化 |
| 整体微位移 shifted_up/shifted_down | GSEA 显著,ORA 两侧皆 ns | 全集合沿排序轻微一致移动、无成员过阈值("特征基因集位移"正统读法) |
| 无响应 none | 三者皆 ns | 无可检出变化 |

第二层——两步轨迹(middle age → ovariectomy → ovarian transplantation)四型:

| 型 | 判据 | 生物学意义 |
|---|---|---|
| 可逆 Reversible | 两步 NES 符号相反;up→down = 回补 rescue,down→up = 恢复 recovery | 特征随激素环境撤退出现、随移植重建复原,提示调控性、可挽救的响应 |
| 持续下调 Sustained down-regulation | 两步 NES 均负("富集分数逐步下调":每个转变都是下调) | 移植后不回补,提示持久重塑/不可逆改变或移植未覆盖该程序 |
| 持续上调 Sustained up-regulation | 两步 NES 均正 | 同上,方向相反 |
| 双向紊乱 Bidirectional dysregulation | 任一对比 ORA 双向显著且强度相当(优先判定) | 轨迹不给方向;成员再分配,常与群落/亚群比例变化并行 |

指标分工:NES 定轨迹方向;GSEA padj 定每步置信(实心/空心);ORA padj 定
双向判定与每步支持面(矩阵格)。ORA 显著主导侧与 NES 符号相反的步骤记入
summary.tsv 的 `conflict` 列(证据冲突,解读时降级)。

口径边界:以上全部是基因集在 mRNA 层面的转录特征位移/再分配;不反映蛋白
丰度、分泌水平或信号通路激活状态。
set_focus 单图维持默认三种方法(`ora_vs_gsea`/`single_panel`/
`rank_aligned`)全部输出。

发现阶段的统计量来源:`set_locus_stats_manifest.tsv`(checkpoint 附带
输出,按单元一行,记录 unit -> `GSEA/gsea.csv` + `go_kegg_sets.gmt` +
六张 ORA 表(`go_up/go_down/kegg_up/kegg_down/gset_up/gset_down`)映射;`ora_source` 从
六表 verbatim 读 padj,名称→term ID 走 gmt,表缺方向按 extract_ora 同
口径 padj=1 补齐);`set_locus_chains.tsv` 另存
`ora_max_padj`/`gsea_min_padj`列备查。单对比(链不存在)只产出
set_focus 单图,与 GSEA/GO 同"有则做"策略。

集合名按 gmt 条目原名匹配;**路径段消毒**:输出路径中的集合名空格
换下划线(`path_set()`),官方名原样保留在 chains.tsv、图例、表格与
一切按名查表处(路径里的 `Extracellular_matrix_organization` 与表里的
`Extracellular matrix organization` 是同一集合);图例默认用官方集合名,第二/三项不重复
全称,单行超宽时自动降字号(≤6 级),仍放不下则报错——文字出画布一律
视为失败(`verify_texts`/`shrink_legend` 把关)。set_locus 链图红标 =
各面板自身主导 ORA 方向的命中基因(与图例/面板注释一致);标签梯标注的
是回补核心(首面板主导方向命中 ∩ 末端面板反方向命中)。面板标签只用字母
A/B,不写"X vs Y"比较内容——方向语义由轴侧注释 `positive = … · negative
= …` 承载(避免与"对照组 vs 实验组"的表述习惯冲突)。GSEA 查表不到对应行时,
选型显式判为不可评估并 skip(不再默认当作 GSEA 不显著);concordance 图
边际密度的两条曲线各自归一化到峰高(纵轴为相对密度,比较分布形状)。


### 1.7 跨细胞 NES 总览图（cross_cell）

**输出**：`<outdir>/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/
cross_cell/{set}/cross_cell_NES_overview.{fmt}` + 同目录 `cross_cell_NES_overview.tsv`；
`fmt` 取 `cross_cell.formats`（默认 `["png"]`）。先写 TSV 再绑图，TSV 含该对比
**全部发现单元**（含被行门控排除者），列 `cell_type, gsea_NES, gsea_pval,
gsea_padj, gsea_size, direction, significant_padj05, ora_up_k, ora_up_K,
ora_up_padj, ora_down_k, ora_down_K, ora_down_padj, drawn, note`；
数值只读自各单元 `GSEA/gsea.csv`（`pathway == <set>` 行的 NES/padj）与
该单元六张 go-kegg.r 表（`go_up/go_down/kegg_up/kegg_down/gset_up/gset_down`，经
`ora_source` verbatim 取 k、K、padj，名称→term ID 走
`go_kegg_sets.gmt`，表缺方向按 extract_ora 同口径 padj=1 补齐），
**不重算富集**。缺 `GSEA/gsea.csv` 的单元不入图，日志打印并在
TSV `note` 列记原因（`drawn=False`）；ORA 列恒有值——不可测集合
（gmt 无此集）呈补齐值 `padj=1.000`、`k=K=0`，可测性由
`set absent from gsea.csv` 注记承载。

**图语义**（与工作目录 `cross_cell/cross_cell_NES_overview.png` 同口径）：

- 顶部居中标题 = 基因集名（如 `KEGG_CELLULAR_SENESCENCE`）。
- 左侧细胞名（y 轴），行序 = `gsea_NES` 降序。
- 紧贴 y 轴两条热图条，列头 `ORA up padj` / `ORA down padj`：显著格
  （`padj < sig`）方向实色块（上条 `#C44E52` / 下条 `#4C72B0`）内印白字
  `padj = …`；不显著格纯灰块 `#D0D0D0` 内印灰字（`#5C5C5C`）
  `padj = …` + `ns`。每格都印数值。
- 右侧 NES 棒棒糖：零竖线，红 `#C44E52` = 正 / 蓝 `#4C72B0` = 负；
  端点实心 = GSEA `padj < 0.05`、空心 = 不显著，端点不标数值；x 轴标签
  `NES (positive = up in middle age)`（`fontweight="normal"`, `fontsize=9`）。
- 底部共享图例 5 项：`ORA up padj < 0.05 (padj shown)`、`ORA down padj < 0.05
  (padj shown)`、`ORA padj >= 0.05 (ns, padj shown)`、`GSEA padj < 0.05`、
  `GSEA padj >= 0.05`；方块对热图格、圆点对棒棒糖，`frameon=False`。
  图内无其它文字（无脚注、无门槛线、无面板字母、无白底框）。
- 数值格式：padj `< 0.01` 两位有效数字科学记数（`7.5e-3`），否则三位小数
  （`0.183`、`1.000`）；NES 两位小数。
- 画布自适应：`figsize = (13, max(3.8, 2.9 + 0.5 * n))`，列宽按实测文字宽度算
  （最长细胞名 + 热图条容得下 `padj = …` + 间隙），三列逐行对齐。
- 每次渲染打印程序化自检：全部文字两两 bbox 重叠检测与出画布检测
  （白名单空，目标 `overlaps=0 out_of_canvas=0`）、最小文字间隙、
  NES 数据范围 vs 轴范围 `covered`、三列 `rows aligned`。

**行门控**：`row_gate = ora_sig`（默认）只画 ORA up 或 ORA down 至少一侧
`padj < sig` 的细胞；两侧全不显著的行不画但入 TSV（`drawn=False`）。
`row_gate = all` 时全部单元都画。

**索引**：每组合（contrast x set）的产物归属由 checkpoint
`pseudobulk_ora_gsea_cross_cell_index` 判定，索引
`<outdir>/function/go_kegg/cross_cell_index.tsv`（列 `counter, mode, tissue,
contrast, set, n_units, n_drawn, product, reason`）：该 set 在所有单元
`gsea.csv` 均无行 → `product=skipped`（`reason=gsea_not_tested`）；`n_drawn==0`
（含 0 个单元过行门控）→ `product=skipped`（`reason=no_significant_cell`）；
`n_drawn==1` → `product=skipped`（`reason=single_significant_cell`）——跨细胞
总览起码要有 2 个细胞在该通路上 ORA 显著才展示，单细胞没有跨细胞展示必要；
否则（`n_drawn >= 2`）产图。`product=skipped` 的组合不产出任何文件——原因与
逐组合统计只留档在索引行。引擎侧同用 `decide_product` 自检：实际过门控细胞数
不足 2 直接报错拒图（索引与引擎不一致时先重建 `cross_cell_index.tsv`）。

**参数（Params.function.pseudobulk_ora_gsea.cross_cell）**：

| 键 | 说明 | 默认 |
|---|---|---|
| `formats` | 图格式，多种同时输出（matplotlib savefig 全集） | `["png"]` |
| `dpi` | 位图 DPI | 300 |
| `row_gate` | 行门控：`ora_sig`（只画 ORA 任一侧显著）/ `all`（全画） | `ora_sig` |
| `sig` | padj 显著性门槛（热图条实色/灰块、`ns` 标注、GSEA 实心/空心共用） | 0.05 |

基因集清单**不在本段重复配置**：规则复用 `set_focus.sets`（与 `set_focus`
复用 `gsea.gmt` 同一惯例）。

**直调引擎**（§1.4 风格；单元清单由 `--gsea-tables`/`--ora-tables` 逐项
声明，引擎不再扫 `--contrast-dir` 找文件；`--ora-tables` 是每单元六张
go-kegg.r 表（`go_up.csv`/`go_down.csv`/`kegg_up.csv`/`kegg_down.csv`/`gset_up.csv`/`gset_down.csv`）；
两清单单元数或单元集合不一致直接报错退出，`--contrast-dir` 只用于校验
声明路径都在其下）：

```bash
python modules/function/bin/cross_cell_overview.py \
  --contrast-dir <outdir>/function/go_kegg/<counter>/<mode>/<tissue>/<contrast> \
  --gsea-tables <...>/<cell_type_1>/GSEA/gsea.csv <...>/<cell_type_2>/GSEA/gsea.csv \
  --ora-tables <...>/<cell_type_1>/go_up.csv <...>/<cell_type_1>/go_down.csv \
    <...>/<cell_type_1>/kegg_up.csv <...>/<cell_type_1>/kegg_down.csv \
    <...>/<cell_type_2>/go_up.csv <...>/<cell_type_2>/go_down.csv \
    <...>/<cell_type_2>/kegg_up.csv <...>/<cell_type_2>/kegg_down.csv \
  --set KEGG_CELLULAR_SENESCENCE -o <out_dir> --dpi 300 -f png \
  --sig 0.05 --row-gate ora_sig
```

单元名从路径结构解析（`…/<cell_type>/GSEA/gsea.csv` 与
`…/<cell_type>/<go|kegg>_<up|down>.csv`）；两清单按单元名排序后逐单元配对，
日志照常打印被跳过的单元（如某单元缺 gsea 行）。

**gene 级限定**：跨细胞产物只在 `mode = gene` 注册（`cross_cell_targets`
推导式过滤，`mode != gene` 的索引行永不注册；基因集与 TE 级 DEG 表零重叠，
与 `gsea`/`set_focus` 同一限制）。

**与 set_locus_chain 的分工**：链图（`set_locus_chain` / `set_locus_concordance`）
管同一 comparison 内**连续对比**（`experimental[i] == control[i+1]`）的逐面板
轨迹，消费 `compare_design.json`；本图管**非连续比对**——单个对比下跨细胞
类型的单点对照（NES 棒棒糖 + 两条 ORA padj 热图条），不读 design，有
`gsea.csv` 的单元即可入图（ORA 统计恒可从六表读出或补齐）。

## 2. 结果解读

- **`{go,kegg,gset}_{up,down}.csv`**：clusterProfiler 富集结果表，列 `ID`
  （GO/KEGG 条目号;gset 表为自定义集 term ID=GMT 第二列,空则集名）、
  `Description`（条目名;gset 表为集名）、`GeneRatio`/`BgRatio`
  （命中基因/背景基因比例）、`pvalue`、`p.adjust`、`qvalue`、`geneID`
  （命中基因，`/` 分隔）、`Count`（命中数）。up/down 两个方向分别成表；
  无富集条目时表只有表头。gset 表为 `go_kegg.gsets` 自定义 GMT 的
  `enricher()` 结果(成员 SYMBOL 硬匹配,不做物种映射),未配置 gsets 时
  两张表只有表头。
- **`up_genes.txt` / `down_genes.txt`**：参与富集的上/下调基因名（去重），
  即 §3 判定规则筛出的输入基因。
- **图像结构与元件含义（`*_back_to_back.<fmt>`）**：双向条形图，纵向排列
  富集条目（自上而下按 pvalue 升序取 `top` 条），横轴为 `-log10(pvalue)`；
  上调方向的条形画在轴的一侧、下调方向画在另一侧（背靠背），条目名经
  清理与换行后标注在纵轴。条形越长表示富集越显著。两侧均无条目时图中央
  显示 `No enriched terms` 占位文字。看图要点：两侧条目不对称属正常
  （up/down 基因数不同）；te 模式常见占位图（TE 名无法映射基因库）。
- **`set_focus/<set>/ora.tsv`**：自定义 GMT 的超几何 ORA 表（GMT 全部条目
  × up/down 两方向），列 `set`、`direction`、`k/K/n/N`（命中数/集合在背景
  中的基因数/列表基因数/背景基因数）、`GeneRatio`/`BgRatio`、`pvalue`、
  `padj`（方向内 BH）、`focus`（是否焦点集）。与 go-kegg.r 的
  `{go,kegg}_{up,down}.csv` 同构，但注释库是 GMT 本身，不经物种基因库映射。
- **`set_focus/<set>/ora_vs_gsea.<fmt>`**：左三联图（运行富集分数曲线 +
  基因集 barcode + 排名度量渐变面板，gsea.r/gseapy 风格）解释 GSEA 结论，
  右火山图（ORA 视角）标注显著差异的集合成员。曲线峰值被 barcode 的头部
  聚集驱动、而多数成员散布中部时，ES 被稀释、GSEA 不显著而 ORA 显著——
  两法回答的问题不同（见 §3.6），图上 `NES = .., padj = ..` 直接给出 GSEA
  判定，ES 曲线永不单独出现（无标注的 ES 曲线会被读成"显著富集"）。
- **`set_focus/<set>/single_panel.<fmt>`**：单面板融合图。火山图为主体
  （基因级证据），顶部两层共享 x 轴窄带：barcode 毯须（139 成员按 log2FC
  落点，红 = ORA hits）与 log2FC 密度曲线（灰 = 全基因、蓝 = 集合）。读法：
  密度带看集合整体是否右移（描述性、无 p 值），barcode 看成员落点，火山图
  看个体效应量与显著性。图上只标 `ORA: k/K, padj = ..`，不画 GSEA 统计
  ——整幅图不做集合级富集推断，GSEA 结论由 `ora_vs_gsea.<fmt>` 或文字陈述。
- **`set_focus/<set>/rank_aligned.<fmt>`**：rank 对齐图。上栏 x = 排序位置
  的 ranking metric landscape（灰细竖线），集合成员叠放（红 = ORA hits，
  右上空区一列基因名 + 引线；蓝 = 其余成员）；下栏同 x 轴的成员 barcode
  （红/蓝须，两端 Positive/Negative）。竖着读一列 = 该基因的效应量（点
  高度）、集合归属（颜色/须）、排序位置（x）。`--value-col log2FC` 时画
  ±1 虚线（fold-change 阈值），`stat` 排序时不画。同样只标 ORA 统计。

## 3. 算法原理

1. **上/下调基因划分**：对 DEG 表按阈值过滤——up：`log2FC >= lfc_cut` 且
   `pval_adj <= p_cut`；down：`log2FC <= -lfc_cut` 且 `pval_adj <= p_cut`；
   `pval_adj` 为 NA 的行剔除，基因名去重。
2. **GO/KEGG 富集**：上、下调基因分开做过表征分析（clusterProfiler
   `enrichGO`/`enrichKEGG` 超几何检验），物种注释库按 `species` 选择
   （org.Hs.eg.db / org.Mm.eg.db / org.Mmu.eg.db）；多重检验校正产生
   `p.adjust`/`qvalue`。
3. **空结果语义**：基因列表为空或无富集条目时按契约仍产出全部 8 个文件
   （空表 + 占位图），te 模式的 TE 名大多无法映射基因库，空表属预期结果。
4. **焦点 ORA（超几何检验，`ora.tsv`）**：背景 `N` = DEG 表全部基因，
   列表 `n` = up/down 基因（与背景取交集后），集合 `K` = GMT 条目基因∩背景，
   命中 `k` = 集合∩列表。上尾概率 `p = P(X >= k)`，`X ~ Hypergeom(N, K, n)`，
   即 `p = Σ_{i=k}^{min(n,K)} C(K,i)·C(N-K,n-i) / C(N,n)`（scipy
   `hypergeom.sf(k-1, N, K, n)`）。同一方向内对 GMT 全部条目做 BH 得 `padj`
   ——焦点集的显著性是在整个基因集库语境下的，不是单条目的裸 p 值；
   检验域必须保持全库：仅对目标集合单独检验时 BH 校正退化为原始 p
   （单条目 BH 恒等于 p 本身），`padj` 会系统性虚高。
5. **GSEA 运行富集分数（加权 KS，三联图左）**：与 gsea.r/fgsea 同一约定：
   按 `gsea.value_col` 降序排序（同名基因取均值），命中步长
   `|v_i| / Σ_{hits}|v_j|`，未命中步长 `-1 / (N - n_hits)`，逐位累加得运行
   曲线；`ES = max|running|`（峰位即曲线转折）。图上标注的 `NES`/`padj`
   来自该单元 `GSEA/gsea.csv`（fgsea 基因集置换零分布 + 全库 BH，检验域
   同样必须是全库——单独检验目标集合会使 `padj` 退化为原始 p），作图
   排序列必须与其 `gsea_value_col` 一致，否则曲线与统计量不同源；引擎对
   文字压曲线、标签碰撞、出界做程序化自检。
6. **ORA 与 GSEA 分歧的机制（§2 焦点图）**：ORA 问"过阈值的差异基因里
   该集合是否超代表"，只受少数强信号基因驱动；GSEA 问"集合整体是否偏向
   排序一端"，多数成员散布中部会把运行分数稀释掉。少数成员过阈值、其余
   不动时，ORA 显著而 GSEA 不显著是自洽的——两法回答不同问题，报告时
   并列陈述，不作矛盾处理。

## 4. 参考文献

- Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing
  biological themes among gene clusters. OMICS. 2012;16(5):284-287.
  doi:10.1089/omi.2011.0118
- clusterProfiler / org.Hs.eg.db / org.Mm.eg.db / org.Mmu.eg.db:
  Bioconductor annotation packages (https://bioconductor.org/packages/clusterProfiler)
- 本模块引擎：`modules/function/bin/go-kegg.r`（脚本头注明功能与依赖）
- 本模块引擎：`modules/function/bin/ora_vs_gsea.py`（焦点图 +
  自定义 GMT ORA；图风格对齐 `modules/function/bin/gsea.r`
  `plot_enrichment_gseapy_style`）
- Subramanian A, et al. Gene set enrichment analysis: a knowledge-based
  approach for interpreting genome-wide expression profiles. PNAS.
  2005;102(43):15545-15550. doi:10.1073/pnas.0506580102（GSEA 加权 KS）
- Korotkevich G, et al. Fast gene set enrichment analysis. bioRxiv.
  2021. doi:10.1101/060012（fgsea 置换零分布与 NES）
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. JRSS-B.
  1995;57(1):289-300.（BH 多重检验校正）
