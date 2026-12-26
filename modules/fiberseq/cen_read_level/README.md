# fiberseq/cen_read_level — 无比对 alphaSat 单分子筛查与比较

立项动机:比对窗分析(cen_core_survey)被质疑"端粒/着丝粒大多没比对上"。
本模块绕开比对,直接在原始 fiberseq BAM(含 jasmine 修饰调用)上以 k-mer
哈希面板识别 alphaSat 分子,在全体分子上重测可及性/甲基化,并对流失做定量。

来源:`output/luanchao_mulatta/Fiberseq/fiberseq_analysis/cen_read_level/`
的一次性分析(2026-11-23,已参数化,无硬编码路径/样本)。

## 规则

| rule | 输出 |
|---|---|
| `cen_read_level_known_aligned` | `{sample_id}_known_aligned_names.txt`——对齐 BAM 在 alphaSat 阵列区间上的 read 名清单(筛查灵敏度对照 + 流失量化) |
| `cen_read_level_scan` | `{sample_id}_alphasat_reads.tsv`(逐 read 表,density ≥ floor)、`{sample_id}_scan_summary.json`(全库统计:总量、密度直方图、灵敏度) |
| `cen_read_level_compare` | `cen_read_level_stats.tsv` + `fig1_attrition_abundance`/`fig2_accessibility`/`fig3_mcpg`(.{fmt},流失丰度/可及性/mCpG) |
| `cen_read_level_result` | 收尾聚合(无产物,登记主要输出供 node.py/DAG 聚合) |

## 输入配置

```json
"indir": "<...>/common/2_fiberseq_bam",
"aligned_indir": "<...>/common/3_align_bam",
"Params": {"cen_read_level": {"groups": {"youth": ["S1"], "aged": ["S2"]}}},
"genome": {"sat_arrays_bed": "/path/Mmul_T2T.sat_arrays.bed",
           "alphasat_panel": "/path/Mmul_T2T.alphasat_panel_k17.npz"}
```

- 样本 BAM 走路径模式:`indir/{sample_id}/{sample_id}.fiberseq.fire.bam`
  (原始 fire BAM,扫描用)、`aligned_indir/{sample_id}/{sample_id}.fiberseq.fire.sorted.bam`
  (比对 BAM,known-aligned 对照用);`aligned_indir` 缺省回落 `indir`。

- `groups` 必须恰好 2 组(键=组标签,值=样本列表,顺序:基线组在前);多样本/组
  时分子跨样本池化后比较。留空时由 node.py 从 meta 设计(ctr_/exp_)自动推导,
  对照在前、实验在后;手工配置覆盖推导值。
- `genome.sat_arrays_bed`:4 列 BED,第 4 列为 `alphaSat` 的阵列区间
  (Mmul_T2T 注释见 `/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/Mmul_T2T.sat_arrays.bed`)。
- `genome.alphasat_panel`:k-mer 哈希面板 npz(见下节)。
- 参数:`floor`(0.002,逐 read 表收录阈值)、`density_min`(0.05,alphaSat
  分子判定阈值,compare 用)、`formats`/`dpi`(200,与原分析一致)、
  `force_rerun`(false)。

## 面板来源与重建

`Mmul_T2T.alphasat_panel_k17.npz` = 284 万 canonical 17-mer 中的 126,804 个
唯一哈希(sorted uint64 + 元信息),单体来源 = RepeatMasker .out 的 ALR/Alpha
家族逐条真单体,10% 留出验收。**构建验收**(panel_validation.json):留出真
单体命中中位数 0.945、唯一序列 ≤0.0035、随机 ≤0.0006(真/背景分离 270 倍)。

面板是**基因组级参考产物**,建一次、随基因组注释变更才重建;流程直接消费,
不设构建规则。重建用 `bin/build_alphasat_panel.py`:`--rm-out` RepeatMasker .out、
`--ref-fa`、`--outdir`、`--k`、`--val-locs` 唯一序列对照窗(其 contig 必须在该 ref 的
fai 中,缺省值仅适用 Mmul_T2T,其他基因组须显式传);`--family-pattern`(repName 子串,
可重复,默认 `ALR`,即灵长类 alphaSat;小鼠 major satellite 用 `GSAT_MM`+`SYNREP_MM`)、
`--panel-name`(输出前缀,默认 `panel_alphasat`)、验收门槛 `--min-heldout-median` /
`--max-unique` / `--max-random`(默认 0.10/0.005/0.005,阈值落 `*_validation.json`),
不达标即报错退出,详见脚本 docstring。

基因组面板示例:
- `Mmul_T2T.alphasat_panel_k17.npz`(本模块原始,ALR/Alpha 单体);
- `T2T_mhaESC_v1.5/majorsat_panel_k17.npz`(小鼠,`--family-pattern GSAT_MM --family-pattern
  SYNREP_MM --max-unique 0.05`;构建记录见同目录 `REFERENCE_BUILD.md`。注意小鼠
  Dfam 4.0 curated 无名为 major/minor satellite 的家族,GSAT_MM/SYNREP_MM 按 234 bp 周期
  证据映射为 majorSat;该面板留出中位数 1.00、随机 0.0002、常染色质窗 0.02,阈值需放宽到
  0.05——小鼠卫星 k-mer 在常染色质 15 kb 窗自带 0.7–2% 背景,阵列内 0.76–1.0)。

注意:原始分析的 RM .out 位于当年 run 树的 `tmp/region_mod_diff/RepeatMasker/`,
已随 tmp 清理丢失;`rheMac10_rmsk_TE.lifted.bed` 的 ALR 条目是合并区间
(2,087 段)≠ 单体级(15,898 条),不能等价替代。若需重建面板,先对参考
基因组重跑 RepeatMasker 得到 .out。

## 计算缓存

全库流式扫描较慢(~1h/样本):`cen_read_level_scan` 把「BAM/面板/known-names
的 path/size/mtime + floor + k」指纹连同逐 read 表(gzip)写入输出目录的
`.{sample_id}.scan_stamp.json` / `.{sample_id}.alphasat_reads.tsv.gz`,
指纹命中时重放两张输出;Snakemake 重跑前会清掉声明输出,所以缓存自带数据。
`force_rerun`(CLI `-F/--force-rerun`)强制重算。

## 日志

引擎与三个比较/筛查脚本经 `bin/_fiberlib.py` 的 `setup_logger`(LogUtil 副本)
建 logger 实例,`-l/--log` 传规则日志路径;`build_alphasat_panel.py` 为手工
工具,沿用 print。

## 统计口径(诚实说明)

- alphaSat 分子:alphasat_density ≥ 0.05 的 read(背景期望 ~1.5e-5,分离充分)。
- 可及性:m6a_per_kb = 修饰码 a(Hia5 沉积 6mA,开放染色质标记)计数 / kb。
- 甲基化:mcpg_frac = 修饰码 m(5mC)计数 / read 内 CG 数。
- 组间比较:Mann-Whitney U(分子层)。**分子不是生物学重复**,p 值仅描述
  分布差异,n=1/组不构成样本层显著性;分子占比差异用 2×2 卡方(read 层,
  同为描述性)。
- 流失量化:比对 BAM 中与 alphaSat 阵列相交的 read 数对照无比对筛查出的
  分子数。

## Pitfalls

- 扫描输入是**原始** fire BAM(`common/2_fiberseq_bam`,含 MM 修饰调用、
  不依赖比对),known-aligned 对照用**比对** BAM(`common/3_align_bam`);
  两者别接反。
- 面板密度计算对 panel 用 searchsorted(panel 已排序);勿换成 isin(每调用
  重排,巨慢)。
- 原分析 stats 表列名按样本 ID,本模块按组标签(`{label}_n/median/q25/q75`);
  与旧 summary/ 对照时表头不同、数值一致。
