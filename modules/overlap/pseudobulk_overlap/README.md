# pseudobulk_overlap(scRNAseq overlap 子模块)

按 design JSON 的 overlap 登记对各对比的 pseudobulk DEG 表做差异集合重叠分析,
产出区域计数表、区域成员表与维恩图。属于 `modules/overlap/` 父模块的子模块
(布局参照 gatk/openms;引擎脚本在父级共享 `modules/overlap/bin/`)。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入

| config 键 | 类型 | 形态 | 谁拼路径 |
|---|---|---|---|
| `overlap_analyses` | dict | analysis 名 → 派生对比串列表(`<对比名>.<ref_vs_test>`,≥2 成员);design JSON overlap 块原样 | 顶层 config 传入 |
| `deg_inputs` | dict | 派生对比串 → pseudobulk DEG 表路径 | 顶层 config 传入完整路径;经规则 `params.deg_inputs` 直传引擎 `--deg-inputs`(表是 scanpy_pseudobulk 的副产物,不在声明产出里) |
| `prerequisites` | list | 上游声明产出(`pseudobulk_report.html` 每 (tissue, counter) 一份) | 顶层 config 传入;规则 input 排序用,存在的 DEG 表同时作为真实 input 进 DAG |
| `indir` / `outdir` / `logdir` | str | 目录 | 顶层 config |
| `ROOT_DIR` | str | 仓库根,用于定位 `bin/` 脚本 | 顶层 config |

DEG 表格式:CSV,列 `gene/cell_type/comparison/baseMean/log2FC/pval/pval_adj`
(即 `deg_pseudobulk_te/all_pseudobulk_DEG.csv` 布局);`log2FC = log2(experimental/control)`,
与流水线 ref_vs_treat 口径一致,不可翻转。

### 1.2 输出(每个 analysis 一个子目录)

- `{outdir}/{analysis}/overlap_counts.tsv` —— 区域计数(见 §2.1 列含义)。
- `{outdir}/{analysis}/region_members.tsv` —— 区域逐成员明细(见 §2.1)。
- `{outdir}/{analysis}/venn.<fmt>` —— 每个 `--format` 一份;成员 2–4 出维恩,
  ≥5 成员仅出表(不产 venn,规则侧 formats 空时亦然)。

### 1.3 参数表(config ↔ CLI ↔ 默认值)

| config 键(Params.pseudobulk_overlap.pseudobulk_overlap_run.<key>) | CLI | 默认 | 说明 |
|---|---|---|---|
| `padj_cut` | `--padj` | 0.05 | presence 判定:DESeq2 padj 阈值(名义档) |
| `lfc_cut` | `--lfc` | 1.0 | presence 判定:\|log2FC\| 阈值;strict 档 = 0.05+1.0,名义档家族计数 = 0.05+0 |
| `unit` | `--unit` | te_subfamily | 计数单元:te_subfamily / te_family / gene |
| `aggregate` | `--aggregate` | any_cell_type | 存在性聚合:≥1 个细胞类型行达标即计为差异 |
| `formats` | `--format`(可重复) | ["png"] | 图形格式,支持 png/pdf/svg/ps/eps/tif/tiff/jpg 等;空 = 仅表 |
| `dpi` | `--dpi` | 300 | 位图 dpi,矢量格式忽略 |
| (规则注入) | `--analysis` / `--outdir` / `--deg-inputs`(JSON dict) | — | analysis 名、输出目录、成员→DEG 表字典(config `deg_inputs` 的该 analysis 子集,JSON 直传,引擎 `json.loads` 吃原生 dict 形态) |

`unit=te_family` 需 family 映射表而当前规则未传 `--family-map`:该档以带修复指引
的错误退出(缺映射即报错,不猜注释)。

### 1.4 直接调用引擎

```bash
python modules/overlap/bin/pseudobulk_overlap.py \
  --analysis ovary_uterus_natural_aging --outdir out/overlap/ovary_uterus_natural_aging \
  --padj 0.05 --lfc 1.0 --unit te_subfamily --aggregate any_cell_type --dpi 300 \
  --deg-inputs '{"age_effect.luanchao_youth_vs_luanchao_middle_age": "/path/ovaries_all_pseudobulk_DEG.csv", "age_effect.zigong_youth_vs_zigong_middle_age": "/path/Uterus_all_pseudobulk_DEG.csv"}' \
  --format png
```

### 1.5 接入流程(scRNAseq)

- 接入面:`subworkflow/scRNAseq.smk`(`module pseudobulk_overlap` + 门控
  `use rule * from pseudobulk_overlap as scRNAseq_*`)、`node.py runscRNAseq`
  (解析 + 产出登记)、`config/scRNAseq.json` 的 `Params.pseudobulk_overlap`
  (enabled / counter / pseudobulk_overlap_run)、`config/scRNAseq.schema.json`、
  `config/scRNAseq.json` 的 `env["overlap"]` 与 `resources.pseudobulk_overlap_run`。
- 项目键 ↔ 模块键:项目 `Params.pseudobulk_overlap` 原样转发为模块 config 的
  `Params.pseudobulk_overlap`。`enabled`/`counter` 是流程侧旋钮(模块规则不读),
  `pseudobulk_overlap_run.*` 即 §1.3 引擎旋钮。
- `deg_inputs` 由 node.py 解析:成员 = design overlap 块的派生对比串,表路径 =
  `<outdir>/diff/pseudobulk/<tissue>/<counter>/deg_pseudobulk_<mode>/all_pseudobulk_DEG.csv`
  (tissue 来自 design 派生条目;mode 由 `unit` 决定:te_subfamily/te_family→te,
  gene→gene;counter 默认 scTE)。该表是每 (tissue, counter) 一张的全对比汇总表,
  引擎按 `comparison` 列过滤到本对比。
- 接入门控(node.py 判定,subworkflow 用同一结果判定):`enabled=true` + design
  登记 overlap 块 + 每个成员的 (tissue, counter) 具备 DEG 表源
  (`Params.scanpy.<counter>.scanpy_pseudobulk.enabled` 且 `deg_mode` 含所需
  mode,counter 在 `Params.workflow.counters` 内)。不满足的 analysis 跳过并
  warning;全部不满足 = 模块规则不挂载(此时 `--forcerun` 指名规则报
  MissingRuleException)。
- 边界:模块规则按 2-4 成员的 analysis 接入(venn 几何);>4 成员的 analysis 被
  node.py 跳过并 warning(引擎对 ≥5 成员仅出表,如需接入要扩展模块规则的图输出)。
- 产出落点:`{outdir}/diff/overlap/<analysis>/`(overlap_counts.tsv /
  region_members.tsv / venn.<fmt>),node.py 同步登记进 outfiles。
- 上游排序:规则 input 的 `prerequisites` = 各成员 (tissue, counter) 的
  `pseudobulk_report.html`(scanpy_pseudobulk 的声明产出);DEG 表是该 job 的
  副产物——已存在的表作为真实 input 进 DAG,不存在时靠 prerequisites 排序,
  引擎运行时按 `--deg-inputs` 读取。

## 2. 结果解读(怎么读)

### 2.1 表怎么读

- `overlap_counts.tsv`:一行一个集合区域(成员的独占/共享组合),`n` = 该区域
  unit 数;共享区另有 `same_direction` / `opposite_direction` 拆分(成员间
  中位数方向符号相同/相反的 unit 数)。
- `region_members.tsv`:一行一个区域内的 unit,列 = `region / unit / family /
  <成员名>.median_log2FC(每成员一列) / same_or_opposite`;文件头 `#` 注释
  写明 presence 阈值与方向口径。两表行数互洽:counts 的 `n` = members 对应区域行数。

### 2.2 图像结构与元件含义

- 布局:左 = 维恩圆(2–4 个集合,圆形/椭圆),右 = 区域清单块(每块:区域名、
  计数、top 成员名列表 + "+N more")。
- 圆内数字 = 该区域 unit 计数;共享区数字下方小字 = same/opposite 方向拆分。
- 集合标签 = design 对比串原文(全英文、组序不改);颜色仅区分集合,无额外语义。
- 看图要点:先看共享区计数与方向拆分(共同核心是否同向),再看各独占区(top
  成员名给出该对比特异的具体 unit);全量成员以 region_members.tsv 为准。

## 3. 算法原理与生物学意义(怎么算)

1. presence(差异成员判定):对某成员(对比)的 DEG 表,取 `padj < padj_cut` 且
   `|log2FC| >= lfc_cut` 的行;`aggregate=any_cell_type` 表示任一细胞类型行达标,
   该 unit 即计入该对比的差异集合。集合 = 达标 unit 的并集(unit=te_subfamily 时
   以 TE 名为 unit;行宇宙 = 表本身(流水线已按 deg_pseudobulk_te/gene 预切分,
   不按名字猜注释);仅显式来源(--te-prefix / --family-map)参与行过滤,gene 档不筛行)。
2. 方向:该对比达标行 `log2FC` 的中位数符号(正 = experimental 侧高);共享区
   same/opposite = 各成员中位数符号相同/相反。
3. 区域:成员组合的每一位独占/共享划分(2 成员 3 区、3 成员 7 区、4 成员 15 区,
   空区保留行数 0 的记录与否由脚本断言统一);图上计数与表行数脚本内置断言一致。
4. 阈值与优先级:presence 先于区域划分;同 unit 在同成员内多细胞类型达标只计 1;
   median 对达标行取(不受未达标行影响)。

生物学意义:重叠分析读的是"不同比较组别各自显著变化的 TE 集合,共同核心有多大、
方向是否一致、特异部分归谁"。共同核心 + 同向提示多条件共有的响应成分,独占区
提示组织/干预特异的响应成分;这些是集合层面的描述性读数,不作机制或因果结论
(单动物设计下只作组水平趋势表述,方向口径见 §3.2)。

## 4. 参考文献

- DESeq2(差异检验,padj 来源):Love MI, Huber W, Anders S. Genome Biol. 2014.
  PMID 25516281。
- presence/聚合/方向拆解、区域划分为流水线自定操作化(与 TE_aging_commonality
  分析同口径);维恩几何为集合示意,无统计检验语义。

脚本来源:bin/pseudobulk_overlap.py 由
`TE_aging_commonality/scripts/plot_te_venn_commonality.py` 搬运功能化
(保留集合断言与结构自检;数据集身份参数化,CLI 见 §1.3)。
