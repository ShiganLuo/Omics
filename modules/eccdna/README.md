# eccdna — ecDNA 下游交叉样本分析家族模块

基于 Decoil 重建结果（`/PacVar/eccdna/sample/<sample>/decoil/`）的 eccDNA 下游分析家族，
纯 DNA/长读长侧，不依赖转录组数据。目录为 C 形态（父目录 + 子模块）：

| 子模块 | 解决的问题 | 引擎 |
|---|---|---|
| `family/` | 跨样本断点共享家族（同源环）+ 家族基因注释 + 家族结构图 | `bin/breakpoint_families.py`、`bin/annotate_family_genes.py`、`bin/plot_breakpoint_families.py` |
| `repeat/` | 断点重复含量、环体重复富集、junction 微同源 + 2×2 汇总图 | `bin/breakpoint_repeat.py`、`bin/eccdna_repeat_enrichment.py`、`bin/junction_microhomology.py`、`bin/plot_eccdna_repeats.py` |

共享代码在父级 `bin/`：

- `repeat_utils.py` — rmsk 索引（`RmskIndex`，含 pickle 缓存）、`.fai` 随机读 FASTA
  （`FastaReader`）、decoil `filtered.bed`/`links` 加载、经验 p 与 BH-FDR；
- `_ecdnalib.py` — `setup_logger`（逐字复制自 `src/common/util/LogUtil.py`，模块自包含）。

随 PacVar 接入：subworkflow 在 `decoil` 之后加载 `eccdna_family` / `eccdna_repeat`
两个 module，模块 `outdir` = `{outdir}/eccdna/analysis`，逐样本 decoil 产物目录经
`ecdna_dir`（= `decoil_config["outdir"]/sample`）传入；输出落在
`{outdir}/eccdna/analysis/family/` 与 `{outdir}/eccdna/analysis/repeat/`。

子模块说明与参数见各子目录 `README.md`：

- `family/README.md`
- `repeat/README.md`

环境：`eccdna.yaml`（python + matplotlib；流程 `env.eccdna` 复用现有
`function.sif`，不新建 SIF）。被分流的 RNA 侧证据脚本（Arriba 融合交叉、
RNA 比对 ecDNA 重建序列、RNA/DNA 比值及其图）留在 `src/eccDNA/`，不属于本模块。
