# fiberseq（Fiber-seq 下游分析家族模块，布局 C：父目录 + 子模块）

单工具链（python + numpy/scipy/matplotlib/pysam + UCSC bedGraphToBigWig），
所有子模块共享父目录 `fiberseq.yaml`（一个 SIF）。分析方法来源：
Cell Rep Methods 2024 [1]、Genome Res 2024 [2]、Nat Genet 2025 [3]。

## 子模块（每个 .smk 一个原子分析，独立可复用）

| 子模块 | 规则 | 输出（`fiberseq_analysis/<子模块>/{sample_id|contrast}/`） |
|---|---|---|
| `annotate/` | annotate_run | peaks_annotated.tsv / peaks_summary.tsv |
| `motif/` | motif_scan, motif_profile | motif_sites.bed / motif_profile.tsv / 谱图 |
| `footprint/` | footprint_run | footprint_{categories,profiles,scores}.tsv + PDF |
| `nucpos/` | nucpos_run | nuc_offset_{per_anchor,summary}.tsv + PDF |
| `quant/` | quant_run, quant_hap, quant_merge | region_quant.tsv / matrix/ |
| `diff/` | diff_run | diff_*.tsv + volcano + 基因表（供 modules/function） |
| `mods/` | mods_longtable, fiberseq_mods_sigtest | {metric}_long.tsv + {contrast}/significance_test.tsv + significant_objects.{tsv,bed}（BED 可直接喂 regionplot regions） |
| `coactuation/` | coactuation_run, coactuation_fig | coactuation_{pairs,unit_scan,hotspots,summary}.tsv + {sample}.units.bed + {sample}.{coverage,fire}.npz（单元合并 + 纤维活性分层 CMH 零模型 + MAPQ 核查的同分子共激活配对检验）+ figures/ 跨组比较图（fig1 结构 / fig2 全基因组图，仅 MAPQ 通过显著对） |
| `haplotype/` | haplotype_diff | haplotype_diff.tsv |
| `censat/` | censat_run | censat_*.tsv + PDF |
| `telocen_norm/` | telocen_norm | region_normalized.tsv / class_diff_normalized.tsv + telocen_normalized.{fmt}（两组端粒-着丝粒区域深度归一化比较，fig2） |
| `epi_drift/` | epi_drift | 每个 `Params.epi_drift.mod` 条目（5mC 默认 / 5hmC / 5mC+5hmC）一套 epigenetic_drift{tag}_windows.tsv / .json + .{fmt}（两组单纤维 CpG 修饰方差漂移检验，fig9；tag 恒为 _5mC/_5hmC/_5mC_5hmC） |
| `cen_read_level/` | cen_read_level_known_aligned, cen_read_level_scan, cen_read_level_compare | {sample_id}_known_aligned_names.txt / {sample_id}_alphasat_reads.tsv / {sample_id}_scan_summary.json / cen_read_level_stats.tsv + fig1-3（无比对 alphaSat 单分子筛查与两组比较） |
| `track/` | track_run | *.bw + trackDb.txt |
| `idli/` | idli_run, idli_fig | idli_{footprints,type_summary,horizon,enrichment,triplets,qc}.tsv + idli_{horizon,umap,enrichment}.{fmt}（IDLI 核小体形变分型，Yang 2026） |
| `spacing/` | spacing_typing, spacing_homotypy | fiber_type{s,_summary,_profiles}.tsv + homotypy/{pair_or,homotypy_score,distance_decay,stratified_tests}.tsv + 图（单分子 NRL 分型 + fiber 同型互作，Zhang 2026 / Ostrowski 2025） |
| `rnap/` | rnap_footprint, rnap_coupling | rnap_{footprints,gene_reads,nuc_gmm,summary}.tsv + coupling/rnap_pair_coupling.*.tsv（RNAP 足迹分类与转录耦联，Tullius 2024） |
| `replication/` | replication_run | accessibility_foldchange / footprint_sizes / type_enrichment / tf_windows / tf_profile .tsv + replicating.{fmt}（新复制染色质成熟动力学，Ostrowski 2025） |

共享脚本在 `bin/`，共享库 `src/common/util/FiberlibUtil.py`。

## 绘图输出（formats 参数）

各绘图脚本/规则支持 `formats` 多格式同时输出（modules.md #9）：每种格式
一个文件 `<base>.<fmt>`；合法值 `png pdf svg ps eps tif tiff jpg jpeg pgf
raw rgba`（matplotlib savefig 全集），非法值在解析期即报错。dpi 统一传递
（矢量格式由 matplotlib 忽略）。默认值保持既有输出格式不变（默认 `pdf`；
`bin/utils/region_mod_compare.py` 默认 `png, svg`）。

| 参数路径 | CLI | 默认 | 图（base，位于各自输出目录） |
|---|---|---|---|
| `Params.fiberseq_motif.formats` | `--format`（可重复） | pdf | `{sample_id}.motif_profile` |
| `Params.fiberseq_footprint.formats` | `--format`（可重复） | pdf | `{sample_id}.footprint_profile` |
| `Params.fiberseq_nucpos.formats` | `-f/--format`（可重复） | pdf | `{sample_id}.nucpos` |
| `Params.fiberseq_diff.formats` | `-f/--format`（可重复） | pdf | `volcano_{contrast}` |
| `Params.fiberseq_censat.formats` | `--format`（可重复） | pdf | `{sample_id}.censat_profile` |
| `Params.telocen_norm.formats` | `--format`（可重复） | png | `telocen_normalized` |
| `Params.epi_drift.formats` | `--format`（可重复） | png | `epigenetic_drift{tag}`（tag=_5mC/_5hmC/_5mC_5hmC） |
| `Params.cen_read_level.formats` | `--format`（可重复） | png | `fig1_attrition_abundance` / `fig2_accessibility` / `fig3_mcpg` |

注：`censat_profile.py`/`footprint_profile.py`/`motif_profile.py` 的 `-f`
已被 `--flank` 占用，故这三个脚本只有长选项 `--format`。
`bin/utils/region_mod_compare.py`（两组 region 修饰比较，独立 CLI，未接入
.smk）同样接受 `-f/--format`，图 base 为 `fig_class_metrics` /
`fig_region_scatter` / `fig_profiles_accessibility` / `fig_profiles_mcpg`。

## 跨子模块输入约定

- 元素文件（indir = `common/4_elements`，唯一权威路径）：
  `{indir}/{sample_id}/{sample_id}.{m6a,nuc,msp,cpg}.bed.gz`、
  `.fire.bed.gz`（bgzip+tabix）、`.fire_peaks.bed`
- 分析产物根 = `fiberseq_analysis/`（子目录无 `fiberseq_` 前缀）：
- motif 位点：`{analysis}/motif/{sample_id}/{sample_id}.motif_sites.bed`
- 定量矩阵：`{analysis}/quant/matrix/`；hap 定量：`{analysis}/quant/{sample_id}/`
- peak 注释：`{analysis}/annotate/{sample_id}/`（diff 用，annot_sample 可指定）
- 命令回执双写：outdir 里 `<rule>_<sample>.sh`（无时间戳，每次覆盖，
  与结果同在，可直接复制重跑）；`{logdir}/cmd/{sample_id|contrast}/` 里
  `<rule>_<sample>_<timestamp>.sh`（带时间戳历史备份）

## 参考文件引导（缺参考即跳过）

`node.py` 注册输出前检查各分析所需参考键，缺失时告警并跳过该分析（不注册
输出，Snakemake 不生成对应规则），不再在 DAG 构建期报错：

| 分析 | 必需参考键（`genome.references.<genome>`） |
|---|---|
| `telocen_norm` | `telocen_bed` |
| `repeatome` | `telocen_bed`, `sat_arrays_bed`, `repeat_universe_bed`, `fai_index` |
| `cen_read_level` | `sat_arrays_bed`, `alphasat_panel` |
| `epi_drift` | `fai_index` |
| `mods_relationship` | `fasta`, `fai_index` |
| `telomere` telogator2 方法 | `subtel_ref`（非 human 物种） |
| `telomere` assembly_scan/tidk 方法 | `{outdir}/assembly/{sample}/assembly/asm.bp.p_ctg.fa`（或 `Params.hifiasm.enabled=true` 流程内组装，或 `assembly_dir` 指向已有组装） |
| `telomere` telseq 方法 | 无额外参考键（用 `genome.fasta` 生成端粒 GC 区间累计长度）；读 `common/1_raw_data/{sample}/{sample}.bam` 原始 BAM。**长读长 HiFi 上端粒读段欠采样，telseq 结果仅作下界、不作主要读数**（见 telomere length README「TelSeq(⑥)详解」第 9 条）；默认方法列表不含 telseq，需显式配置 `Params.telomere.method` 才启用 |

`telomere` 的 `telogator2` 方法仅内置 human 参考；非 human 物种未配
`subtel_ref` 时跳过该方法（小鼠端粒 30–150 kb 超出 HiFi 读段长度，
推荐 `assembly_scan`），其余方法照跑。

`Params.hifiasm.enabled` 缺省 **false**（不再跟随 `Params.telomere.enabled`）：
HiFi 组装代价高，需显式置 true 才在流程内跑 `hifiasm_assemble`；已有组装可
用顶层 `assembly_dir` 复用。`assembly_scan`/`tidk` 需要组装 FASTA，hifiasm
关闭且组装文件不存在时跳过并在告警里给出原因。

## 环境

conda/SIF 分两层:
- `fiberseq.yaml`(ft/pysam 栈,原家族 SIF `fiberseq.sif`)——
  prepare/analysis 原有子模块与 BAM 引擎;
- 2026-12 新增四个子模块(idli/spacing/rnap/replication)依赖
  scanpy/leidenalg/sklearn,各自目录带同名 yaml(idli.yaml 等,
  内容一致),复用已验证镜像:接线时在 workflow config 的 `env` 段
  显式映射各 stem 到
  `/data/16T/Database/env/scanpy/scanpy.sif`(依赖探针已通过:
  scanpy/leidenalg/igraph/sklearn/torch 齐备,仅无 pysam——新引擎
  均为 BED12/文本输入,不碰 BAM)。子模块 smk 以
  `include: "../../common/common.smk"` 直接引入共享工具(与
  modules/openms 一致),`conda: "<自身目录名>.yaml"`。

idli/spacing 两个子模块以及独立模块 modules/chainet、modules/aging_remodel
仍为「论文方法落地、暂未接入 Fiberseq.smk」状态(replication、rnap、
fiberhmm 已独立为顶层模块 modules/fiberhmm 并经 Fiberseq.smk 接入;其余 standalone 经
run_module.py --snakefile 可测);接入时按 subworkflow.md 的
传参规范补 module + use rule 接线与 node.py 注册。

FiberHMM 是独立顶层模块 `modules/fiberhmm/`（Form B，自有环境
`fiberhmm.yaml`，镜像 `/data/16T/Database/env/fiberhmm/fiberhmm.sif`，
config 的 `env.fiberhmm` 显式映射），经 Fiberseq.smk 的 `module fiberseq_fiberhmm`
接线消费本子工作流的 BAM。默认关闭（`Params.fiberhmm.enabled=false`），
置 true 才注册输出与规则。

## Sources

- [1] https://doi.org/10.1016/j.crmeth.2024.100911
- [2] https://doi.org/10.1101/gr.279095.124
- [3] https://doi.org/10.1038/s41588-025-02324-w
- [4] IDLI(Yang et al., Nature 2026)https://doi.org/10.1038/s41586-026-10418-6
- [5] LASSI / fiber homotypy(Zhang et al., bioRxiv 2026)
  https://doi.org/10.64898/2026.06.02.729033
- [6] RNAP 耦联(Tullius et al., Mol Cell 2024)
  https://doi.org/10.1016/j.molcel.2024.08.013
- [7] RASAM 新复制染色质(Ostrowski et al., Cell 2025)
  https://doi.org/10.1016/j.cell.2024.10.039
