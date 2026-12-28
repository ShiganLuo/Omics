# fiberseq/repeatome — 全重复组修饰通道量化（m6A / 5mC / 5hmC，两组比较）

对两个样本组（第一组=对照）在 Mmul_T2T 的四类重复组单元上计算修饰通道的
**每比对 Mb 密度**，附四条测量准入审计与类层变化趋势汇总。修饰通道由
`Params.repeatome.mod` 列表选择（默认同时输出 m6A、5mC、5hmC 三种；可选
`5mC+5hmC` 合并通道），每个条目输出一套带 tag 的结果集（`_m6A` / `_5mC` /
`_5hmC` / `_5mC_5hmC`）：m6A = Hia5 可及性足迹（MM `A+a`），5mC = 内源
5-甲基胞嘧啶（MM `C+m`/`G-m`），5hmC = 内源 5-羟甲基胞嘧啶（MM `C+h`/`G-h`）。
表 + 图交付：`random_windows.bed` + 每通道 5 张表 + 三通道对照图
`fig_repeatome_mod_channels.{fmt}`，全部落 `{outdir}/fiberseq_analysis/repeatome/`。

引擎 `bin/repeat_quant.py` 自包含（标准库 + numpy/pysam/scipy，规范 #0），
测量口径逐条复制 `modules/fiberseq/telocen_norm/bin/telocen_norm.py`，
因此 per-Mb 数字可与 telocen_norm 直接对表。

## 1. 模块输入输出与参数（怎么跑）

### 1.1 规则

| rule | 类型 | 输出 |
|---|---|---|
| `repeatome` | 跨样本（组级） | 每个 `mod` 条目一套：`random_windows{tag}.tsv`、`telocen_regions_quant{tag}.tsv`、`sat_arrays_quant{tag}.tsv`、`te_family_quant{tag}.tsv`、`class_summary{tag}.tsv`；另有共享的 `random_windows.bed`（`{tag}` = `_m6A` / `_5mC` / `_5hmC` / `_5mC_5hmC`） |
| `repeatome_plot` | 跨样本（组级） | 三通道对照图 `fig_repeatome_mod_channels.{fmt}`（`fmt` 取 `Params.repeatome.formats`，默认 png） |
| `repeatome_result` | 收尾聚合 | 无产物，仅声明上表全部输出（含图），供 node.py / DAG 聚合 |

日志与 benchmark 走组级路径 `logdir/repeatome/repeatome{,_plot}.{log,benchmark.tsv}`
（本模块只有组级规则，不设 `logdir_combine`）。

### 1.2 输入

| config 键 | 形态 | 由谁拼接 / 默认取值 |
|---|---|---|
| `inputs.repeatome.bam` | `{sample_id: <aligned .fiberseq.fire.sorted.bam>}` dict | subworkflow 用 `aligned_dir` 拼（`{aligned_dir}/{s}/{s}.fiberseq.fire.sorted.bam`）；规则 input 函数按 `groups` 取出两组样本的 BAM，逐个 `_require` |
| `Params.repeatome.groups` | `{label: [sample_id, ...]}`，**恰好 2 组** | 留空时 node.py 从 meta 设计列（ctrl_/exp_）自动推导，对照在前、实验在后；手工配置覆盖推导值 |
| `Params.repeatome.mod` | 字符串列表，取值为全称 `m6A` / `5mC` / `5hmC` / `5mC+5hmC` | 默认 `["m6A", "5mC", "5hmC"]`（三种都输出）；`5mC+5hmC` 为合并胞嘧啶通道（= 旧 telocen_norm mCpG 口径）；单值字符串按单元素列表处理 |
| `genome.telocen_bed` | 4 列 BED（chrom start end region_class） | `/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/Mmul_T2T.telocen_regions.bed`（154 区域，4 类） |
| `genome.sat_arrays_bed` | 4 列 BED（chrom start end class） | `/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/Mmul_T2T.sat_arrays.bed`（9700 阵列，5 类，**跨度口径**） |
| `genome.repeat_universe_bed` | 6 列 BED（chrom start end source class_id family_id），**行间互斥** | `/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/repeat_universe.bed`（7,256,548 互斥分段；由 `rheMac10_rmsk_TE.lifted.bed` + `Mmul_T2T.sat_arrays.bed` + fai 经 `build_repeat_universe.py` 拆分去重得到，md5 `b9869d124a8c8b5bba45e57628d0eedf`，2026-12-13 注册进 Database，2026-12-26 修列映射后重建）；小鼠 T2T_mhaESC_v1.5 同法构建见 `/data/16T/Database/Reference/mouse/NCBI/T2T_mhaESC_v1.5/repeat_universe.bed` 与 `REFERENCE_BUILD.md`。构建脚本现随仓库：`modules/fiberseq/bin/utils/build_repeat_universe.py`（`--te-bed` canonical 8 列 TE BED（表头 `#chrom start end subfamily_id score strand family_id class_id`）+ `--sat-bed` 4 列卫星阵列 BED + `--fai` → 6 列互斥分段；`class_id/family_id` 取 canonical TE BED 的 `class_id/family_id` 列；同源重叠先起始者优先，相邻同标签合并；`source` = `te` / `sat`（class_id=`sat:<class>`, family_id=`NA`）/ `te+sat`（TE 标签胜出）） |
| `genome.fai_index` | genome `.fai`（contig 顺序与长度） | `/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/GCF_049350105.2_T2T-MMU8v2.0_genomic.fa.fai` |
| `env.fiberseq` | SIF 映射 | `/data/16T/Database/env/fiberseq/fiberseq.sif`（`sif("../fiberseq.yaml", "repeatome")` 经 yaml stem `fiberseq` 解析；模块无自建 yaml，继承族级 `modules/fiberseq/fiberseq.yaml`） |

四条参考路径全部经 `_require()` 在 input 函数里校验：为空即抛
`Missing reference file for repeatome: set '<key>' ...`，缺文件在建图期
（DAG build）由 Snakemake 的 `MissingInputException` 拦截，不会跑到任务中途。

### 1.3 输出（含列含义与读法）

输出根：`{outdir}/fiberseq_analysis/repeatome/`（workflow 里 = `{Fiberseq outdir}/fiberseq_analysis/repeatome/`）。

每个 `mod` 条目（tag `_m6A` / `_5mC` / `_5hmC` / `_5mC_5hmC`）输出一套 5 张表，
同目录共存互不覆盖；`random_windows.bed` 为共享坐标文件（与通道无关）：

| 文件（`{tag}` = `_m6A` / `_5mC` / `_5hmC` / `_5mC_5hmC`） | 行 | 说明 |
|---|---|---|
| `random_windows.bed` | 200 | 抽中的随机窗坐标（chrom/start/end/`win_XXXX`），**落盘可复用** |
| `random_windows{tag}.tsv` | 200 | 每窗 × 双样本该通道指标 + 准入 verdict |
| `telocen_regions_quant{tag}.tsv` | 154 | 端粒/着丝粒区域 × 双样本该通道指标 + verdict |
| `sat_arrays_quant{tag}.tsv` | 9700 | 卫星阵列 × 双样本该通道指标 + verdict |
| `te_family_quant{tag}.tsv` | 108 | (class_id, family_id) 池化层双样本该通道指标 + 率比检验 + verdict |
| `class_summary{tag}.tsv` | 27 | 单元类型 × 类 × 该通道：组均值、log2FC（变化趋势）、检验、方向计数、准入计数 |
| `fig_repeatome_mod_channels.{fmt}` | — | 三通道对照图（面板 A 单元层 log2FC / B 显著 TE 家族 / C 随机窗分布），结构与读法见 §3；`fmt` 由 `Params.repeatome.formats` 决定 |

三张单元表（窗/区域/阵列）列结构相同（`{slug}` = `m6a` / `5mc` / `5hmc` / `5mc_5hmc`）：

- 标识：`unit_id`、`class`、`chrom`、`start`、`end`、`length`
- 每样本 7 列（**对照样本在前**）：`<s>.n_reads`（单元内至少 1 个比对碱基的 primary 读段数）、
  `<s>.n_reads_mapq20`（其中 MAPQ≥`mapq_min` 的读段数）、`<s>.n_fibers`（进聚类纤维数）、
  `<s>.breadth`（比对块并集 / 单元长度，4 位小数）、`<s>.aligned_bp`（分母）、
  `<s>.{slug}_marks`（该通道分子）、`<s>.{slug}_per_mb`
  （marks / aligned_bp × 1e6，4 位小数；`aligned_bp=0` 记 `NA`）
- 审计：`verdict`（四态，见 §2.4）、`admission_detail`（逐条 pass/fail 字符串）

`te_family_quant{tag}.tsv`：`class_id`、`family_id`、`n_elements`（互斥**分段**数，非原始 TE
element 数）、`n_elements_{slug}_<s>`（池内 ≥1 个该通道标记的分段数，稀疏诊断）、
每样本 `aligned_bp / {slug}_marks / n_reads / n_reads_mapq20 / {slug}_per_mb`、
`log2fc_{slug}`、`rate_ratio_{slug}`、`rate_ratio_p_{slug}`、`verdict`、`admission_detail`。

`class_summary{tag}.tsv`（27 列）：`unit_type`（telocen_region / sat_array / random_window / te_class）、
`class`、`metric`（`{slug}_per_mb`）、`n_units_total`、`n_units_quantifiable`、
`n_units_comparable`、`v_comparable / v_mappable_subset / v_not_measurable / v_not_audited`
（四态计数）、`mean_youth / mean_aged / log2fc`（**quantifiable 口径**）、
`mean_youth_comparable / mean_aged_comparable / log2fc_comparable`（**comparable 口径**）、
`wilcoxon_p_comparable`、`dir_youth_gt_aged / dir_n`、`dir_comp_youth_gt_aged / dir_comp_n`、
`pooled_youth_per_mb / pooled_aged_per_mb / pooled_log2fc / pooled_rate_ratio_p`、`note`。

**读法要点**：`log2fc` 负值 = 第二组 aged 更低（即对照侧更高）；显著性只看
`wilcoxon_p_comparable`（大单元）与 `pooled_rate_ratio_p`（TE 池）；两个均值口径并存时
（如 alphaSat 5mC），以 `*_comparable` 口径下结论；`v_not_measurable` /
`v_not_audited` 的类不入结论。变化趋势按通道分别读 `class_summary{tag}.tsv`，
跨通道对照（例如 m6A 下降的同时 5mC/5hmC 的趋势）需逐通道对表。

### 1.4 参数表（config 键 ↔ 引擎 CLI ↔ 默认值 ↔ 说明）

| config 键 | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.repeatome.enabled` | — | `true` | node.py 门控；false 时不注册 outfiles、不进 DAG |
| `Params.repeatome.groups` | `--groups`（JSON，规则传入） | `{}` | 恰好 2 组，第一组=对照（log2FC 分母） |
| `Params.repeatome.mod` | `--mod`（可重复；smk 逐条目传入） | `["m6A","5mC","5hmC"]` | 修饰通道列表（全称）：`m6A`（MM `A+a`）、`5mC`（`C+m`/`G-m`）、`5hmC`（`C+h`/`G-h`）、可选 `5mC+5hmC`（合并）；每个条目输出一套带 tag 文件 |
| `Params.repeatome.threads` | `--threads` | `8` | 引擎 worker 进程数（I/O 受限，4–8 打满一块 HDD）；规则 `threads:` 同源 `rule_res` |
| `Params.repeatome.formats` | `--format`（可重复，`repeatome_plot` 逐条目传入） | `["png"]` | 图的输出格式列表，可同时多种（`png`/`pdf`/`svg`/`ps`/`eps`/`tif`/`tiff`/`jpg`/`jpeg`/`pgf`/`raw`/`rgba`，非法值报错）；每种一个 `fig_repeatome_mod_channels.<fmt>` |
| `Params.repeatome.dpi` | `--dpi` | `300` | 位图 dpi（矢量格式忽略） |
| `Params.repeatome.random_windows_n` | `--windows` | `200` | 随机窗个数（长度加权抽样，窗间不重叠） |
| `Params.repeatome.random_seed` | `--seed` | `20261213` | 随机窗抽样种子，同种子复现同一窗集 |
| `Params.repeatome.mapq_min` | `--mapq-min` | `20` | 准入第 2 条的 MAPQ 下限，也是 `n_reads_mapq20` 列的口径；**指标本身不过滤 MAPQ** |
| `Params.repeatome.min_reads` | `--min-reads` | `10` | 准入第 1 条：两样本单元内比对读段均 ≥10 |
| `Params.repeatome.min_mapq_reads` | `--min-mapq-reads` | `10` | 准入第 2 条：两样本 MAPQ≥`mapq_min` 读段均 ≥10 |
| `Params.repeatome.min_breadth` | `--min-breadth` | `0.9` | 准入第 3 条：两样本覆盖广度均 ≥90% |
| `Params.repeatome.min_fibers` | `--min-fibers` | `1` | 准入第 4 条：两样本进聚类纤维均 >0 |
| —（引擎侧默认） | `--window-size` | `5000` | 随机窗长度（bp） |
| —（引擎侧默认） | `--chroms` | 未设 | 冒烟模式：只扫列出的 contig，其余单元判 `not_audited`，随机窗只在这些 contig 上抽样 |
| —（引擎侧默认） | `--bam-threads` | `2` | 每个 BAM 句柄的 BGZF 解压线程 |
| —（引擎侧默认） | `--log` | 未设 | 日志文件（规则传 `log_path`） |
| —（引擎侧默认） | `--selftest` | — | 跑内置 4 项等价性自检（含 1b 通道拆分自检）后退出（需同时给齐必填参数） |
| `resources.repeatome.threads` | — | `8` | workflow `resources` 段，经 `rule_res("repeatome")` 进规则 |
| `resources.repeatome.mem_mb` | — | `8000` | 同上，规则回退值 8000 |
| `resources.repeatome_plot.threads` | — | `2` | 绘图规则 `repeatome_plot` 的 `rule_res` 条目 |
| `resources.repeatome_plot.mem_mb` | — | `8000` | 同上，规则回退值 8000 |

四个准入/抽样旋钮（`random_windows_n`、`random_seed`、`mapq_min`、准入四条阈值）、
通道旋钮 `mod` 与出图旋钮 `formats` / `dpi` 在 **五处同步**：模块模板 `repeatome.json`、项目 `config/Fiberseq.json` 的
`Params.repeatome`、双 schema（`repeatome.schema.json` + `config/Fiberseq.schema.json`）
与本 README §1.4；smk 读点一律写全嵌套路径并带 `or <默认>`。

### 1.5 直接调用引擎

真实输入（参考件全部在 Database，`repeat_universe.bed` 已注册，不再指向 output 树）：

```bash
env -u PYTHONPATH /home/luosg/miniforge3/bin/python \
  /data/16T/luosg/workflow/Omics/modules/fiberseq/repeatome/bin/repeat_quant.py \
  --regions  /data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/Mmul_T2T.telocen_regions.bed \
  --sat-arrays /data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/Mmul_T2T.sat_arrays.bed \
  --repeat-universe /data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/repeat_universe.bed \
  --fai /data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/GCF_049350105.2_T2T-MMU8v2.0_genomic.fa.fai \
  --bams '{"luanchao-21310": "/data/16T/luosg/output/luanchao_mulatta/Fiberseq/common/3_align_bam/luanchao-21310/luanchao-21310.fiberseq.fire.sorted.bam",
           "luanchao-11236": "/data/16T/luosg/output/luanchao_mulatta/Fiberseq/common/3_align_bam/luanchao-11236/luanchao-11236.fiberseq.fire.sorted.bam"}' \
  --groups '{"youth": ["luanchao-21310"], "aged": ["luanchao-11236"]}' \
  --outdir /data/16T/luosg/output/luanchao_mulatta/Fiberseq/fiberseq_analysis/repeatome \
  --threads 8 --windows 200 --seed 20261213 \
  --mapq-min 20 --min-reads 10 --min-mapq-reads 10 --min-breadth 0.9 --min-fibers 1 \
  --mod m6A --mod 5mC --mod 5hmC \
  --log /data/16T/luosg/output/luanchao_mulatta/Fiberseq/fiberseq_analysis/repeatome/repeat_quant.log
```

`--mod` 可省略（默认输出 m6A / 5mC / 5hmC 三种）；只挑部分通道时重复传 `--mod`
即可（如 `--mod m6A --mod 5mC`），需要旧合并口径时加 `--mod 5mC+5hmC`。

冒烟（单 contig + 10 窗）：在上命令后加 `--chroms NC_133406.1 --windows 10`。
自检：`repeat_quant.py --regions /dev/null --sat-arrays /dev/null --repeat-universe /dev/null
--fai /dev/null --bams '{}' --groups '{"x":[],"y":[]}' --outdir /tmp/x --selftest`。

流程侧入口（子模块脚手架 + 测试）：

```bash
# 单模块 DAG / 回执
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py --test dag \
  --snakefile modules/fiberseq/repeatome/repeatome.smk \
  --config module_test/fiberseq_repeatome_repeatome/config.json \
  -o module_test/fiberseq_repeatome_repeatome
# workflow 级（node.py 注册 + subworkflow 接线 + DAG）
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run.py --test dag -w Fiberseq
```

`run_module.py --test shell` 生成的回执形如（单条引擎命令 + 5 条线程限流导出，
双写 `repeatome.sh` 与 `log/cmd/repeatome_<时间戳>.sh`）：

```bash
python .../bin/repeat_quant.py --regions <telocen_bed> --sat-arrays <sat_bed> \
  --repeat-universe <universe_bed> --fai <fai> --outdir <outdir> --threads 8 \
  --windows 200 --seed 20261213 --mapq-min 20 --min-reads 10 --min-mapq-reads 10 \
  --min-breadth 0.9 --min-fibers 1 --log <log_path> \
  --groups '<json>' --bams '<json>' --mod m6A --mod 5mC --mod 5hmC
```

## 2. 算法原理与生物学意义（怎么算）

### 2.1 测量口径（与 telocen_norm 逐条一致）

| 项 | 定义 |
|---|---|
| 读段过滤 | 只留 primary（丢 unmapped/secondary/supplementary）；**指标不过滤 MAPQ**，MAPQ 只进准入审计列 |
| `aligned_bp`（分母） | 单元内 `pysam get_blocks()` 裁剪后的碱基数 = 逐碱基比对深度的积分；相邻等信息的 M/=/X 块先合并，指标不变、每读段工作量降两个数量级 |
| `m6a_marks`（分子） | MM 标签 `A+a` 位点（不查 strand），经 CIGAR 的 M/=/X 块映射到参考坐标后落在单元内的个数；软剪、插入、缺失内的位点丢弃，等价 `get_aligned_pairs(matches_only=True)` |
| `5mc_marks`（分子） | MM 标签 `C+m`、`G-m` 位点，同上映射（按修饰代码 `m` 拆分） |
| `5hmc_marks`（分子） | MM 标签 `C+h`、`G-h` 位点，同上映射（按修饰代码 `h` 拆分） |
| `5mc_5hmc_marks`（可选合并通道） | `5mc_marks + 5hmc_marks`（`C+m/C+h/G-m/G-h` 全部胞嘧啶代码位点），与旧 telocen_norm mCpG 口径逐条一致 |
| `{slug}_per_mb` | `marks / aligned_bp × 1e6`；`aligned_bp = 0` 记 `NA`（4 位小数，与 telocen_norm 同） |

MM 解析规则（`mm_positions_fast`，与 telocen_norm 逐字节等价）：条目形如
`BASE[±]mod` + 逗号分隔 delta 列表（可带 `?`/`,` 前缀，解析时剥掉）。解码：取读段
序列上该碱基（大小写不敏感）的出现序号数组 `idx`；首个 delta 为绝对下标
`cur[0] = d0`，其后 `cur[i] = di + cumsum(d0..d[i-1] + 1)`（即每个 delta 是
`+1+d` 的间隔），`idx[cur]` 越界即截断于首个非法项，畸形条目（正则不匹配 / 无
数字）返回空位点。分类（`parse_mm_channels`）：`C+m/G-m` → 5mC，`C+h/G-h` → 5hmC
（均链特异，只看 `C+`/`G-` 前缀内的修饰代码 `m`/`h`），`A+a` → m6A（不查链），
其余条目忽略；可选合并通道 `5mC+5hmC` = 5mC 与 5hmC 位点数组拼接，因此与旧
`mCpG`（`mod in "mh"`）逐条计数等价。**5mC/5hmC 按 MM 标签代码位点计数，不按 ML
概率阈值二值化**（与 telocen_norm / epi_drift 的文本 MM 解析同口径——双列位点
`C+m` 与 `C+h` 同时出现时两通道各计一次，故 5mC+5hmC = 两者之和）。

### 2.2 四个单元集

| 单元集 | 来源 | 单元数 | 类 |
|---|---|---|---|
| `telocen_region` | `genome.telocen_bed` | 154 | cen_core / cen_flank / subtelomere / telomere_core |
| `sat_array` | `genome.sat_arrays_bed`（跨度口径，gap≤10 kb 聚类域，含域内非卫星间隔） | 9700 | otherSat / alphaSat / SST1 / GSAT / TAR1 |
| `te_family` | `genome.repeat_universe_bed` 互斥分段，按 (class_id, family_id) 池化 | 108 池 | LINE / SINE / LTR / DNA / Satellite / sat:* / Unknown … |
| `random_window` | fai 长度加权随机 5 kb 窗（`random_seed` 种子，**不排重复区**，窗间不重叠，坐标落盘） | `random_windows_n` | random_window |

随机窗抽样：contig 按 fai 长度加权选中，起点在 `[0, L−size]` 均匀抽，与已抽窗重叠则
重抽（上限 `n×200+1000` 次后报错提示调小 `--windows/--window-size`），因此窗集是一组
互不重叠的单元；同 `random_seed` 完全复现。

### 2.3 计算管线(逐步算法)

**步骤 0 — 装载与索引**

- fai → contig 长度表;三类小单元集各建 `UnitSet`:按 contig 分组、start 稳定排序,
  保存四元组(全局 id、starts、ends、`premax = np.maximum.accumulate(ends)`)。
  telocen 与 sat 集**允许区间嵌套/重叠**(如长阵列包短阵列),因此不能用互斥二分。
- `RepeatUniverse`:流式读 6 列 BED,`(class_id, family_id)` 经字典分配池 id;每 contig
  按 start 排序后**校验互斥**(`st[1:] < en[:-1]` 即 SystemExit 并指明坐标)——互斥是
  步骤 5 单包含二分查找的**前提**,不是可选优化。
- 非法输入(区间 ≤0 长度、contig 不在 fai、列数不符)一律 SystemExit 指明位置,
  不静默跳过。

**步骤 1 — 随机窗抽样**(详见 §2.2):`random.Random(seed)`,累积和 + 均匀随机数做
长度加权 contig 选择,起点 `randrange(0, L-size+1)`,与已抽窗相交即重抽
(上限 `n×200+1000` 次),保证窗集互不重叠;坐标写 `random_windows.bed`。

**步骤 2 — 任务分解与并行**

- 任务 = (sample, contig) 笛卡尔积;`multiprocessing` **fork** 进程池,只读的单元集经
  池初始化器放入全局 CTX,靠 fork 的 copy-on-write 共享,**不 pickle**;
- 每任务局部累加器:`SetAcc`(每单元 aligned + 每通道一个 marks 数组 + reads/mapq/
  fibers/covered/seen)、`CoverAcc`(覆盖并集)、每通道一个 `MarkSink`(TE 分段标记)、
  每通道的 `fam_*` 数组;回到父进程用 `merge_result` 逐数组相加、seen 位或。
- **确定性**:所有累加值为整数(int64,或装整数的 float64 < 2^53),加法可交换,
  任务完成顺序不影响输出——同参数重跑输出字节级一致。

**步骤 3 — 单读段处理**(每任务主循环,`fetch(contig)`)

1. 过滤:unmapped/secondary/supplementary 丢弃(= 只留 primary);
2. `get_blocks()` → **相邻无隙块合并**(`merge_blocks`:前块 end == 后块 start 即并)。
   读段用 `=/X` CIGAR 时 get_blocks 每个 op 一段、每读段上百段,而相邻段的
   aligned bp / 重叠 / 覆盖信息逐段相同,合并不改变任何指标、每读段工作量降
   约两个数量级;
3. 读段跨度 = [首块 start, 末块 end);`read_aln` = 块长和;
   `mapq_ok` = MAPQ ≥ `mapq_min`(只进审计列与准入,不进指标);
4. MM 标签 → 参考坐标:`cigar_query_blocks` 把 CIGAR 展开为 (query_start,
   ref_start, len) 三元组(I/S 只推 query,D/N 只推 ref,H/P 都不推);
   `qpos_to_ref` 用 `searchsorted(q_starts, qpos, 'right') - 1` 定位所属块并做
   块内包含校验,落在 M/=/X 之外的位点丢弃——**等价**
   `pysam.get_aligned_pairs(matches_only=True)`,软剪/插入/缺失内的位点自然出局;
5. 标记计数一律按位点**包含**(`pos >= s0 and pos < e0`),不做重叠加权。

**步骤 4 — 小单元集累加(区域/阵列/窗)**

- 候选查找 `candidates(view, rs, re)`,两段下标并集:
  (a) start ∈ [rs, re) 的单元——starts 上两次 `searchsorted`;
  (b) start < rs 但可能跨过 rs 的长单元——`premax` 非降,首个 `premax > rs` 的下标
  即下界,范围内按 `ends > rs` 过滤。嵌套/重叠(长包短)靠 (b) 兜住,不漏检。
- 对每个候选单元:读段各块与 [s0, e0) 求交(`maximum/minimum + hit mask`),
  `aligned += Σ交长`;reads +1;`mapq_ok` 则 mapq +1;**纤维**判定:交长 ≥
  `SPAN_FRAC × min(单元长度, read_aln)` 则 fibers +1(SPAN_FRAC = 0.8;
  单元 ≫ 纤维时退化为"纤维落于单元",单元 ≤ 纤维时还原
  `modules/fibercluster` 原规则 overlap/单元长 ≥ 0.8);
- 覆盖广度分子:交叠片段喂 `CoverAcc`——每单元一个区间列表,长度超阈值(初始 64)
  就地合并、阈值翻倍(`max(64, 2×合并后长度)`),状态规模跟**覆盖并集大小**走
  而非片段数;`finish()` 末次合并求覆盖碱基数,breadth = covered / 单元长度。

**步骤 5 — TE 池累加**

- 互斥分段查找:每块两端点 `searchsorted(r_starts)` 定位 + **单邻居包含检查**
  (互斥前提下至多一个前驱跨块起点,查 `r_ends[j0-1] > b0` 即完备);块×分段交长
  按 pair id `np.bincount(weights=交长)` 累进 `aligned`;
- 读段计数:一条读段对它碰到的每个 (class, family) 池**计 1 次**
  (`bincount → flatnonzero` 取触及的池);
- 标记:位点先进 `MarkSink` 缓冲,累计 **40 万位点 flush 一次**
  (concatenate → `searchsorted('right')` 单包含定位 → 区间内校验 → bincount 到
  分段计数),contig 扫完末次 flush,分段计数再按 pair id `bincount` 到池;
  `nelem_marks_{mod}` = 池内 ≥1 个该通道标记的分段数(稀疏诊断)。

**步骤 6 — 汇总、判定、写表**

- verdict 优先级见 §2.4;密度 = marks/aligned×1e6(aligned = 0 → `NA`);
  log2FC = log2(mean_aged / mean_youth),任一 ≤ 0 → `NA`(**NA 不画、不入结论、不给替代值**);
- 写表全部临时文件 + `os.replace` 原子替换;密度 4 位小数、p 值 6 位有效数字;
  p 打印 `0` = 下溢 < 1e-300,不是"未算";
- 日志逐 (sample, contig) 回报读段数与各选中通道的标记数、耗时。

**复杂度与实测**:每读段 O(块数 + 候选单元数 + 标记数·log 分段数);全量 = 2 样本 ×
22 contig = 44 任务,8 worker,实测扫描 79 min(I/O 受限,单机 HDD ~213 MB/s,
峰值 RSS ≈ 2.4 GB,3 GB cgroup 上限内)。

### 2.4 测量准入四条与 MAPQ 依据

逐单元、**两样本同时满足**才判可比较（口径来源：`accessibility_comparability/README.md`
§4 四条，按探针窗实测操作化）：

1. 两样本比对读段均 ≥ `min_reads`（读段 = 至少 1 个比对碱基落在单元内的 primary 读段）；
2. 两样本 MAPQ≥`mapq_min` 读段均 ≥ `min_mapq_reads`；
3. 两样本覆盖广度（比对块并集 / 单元长度）均 ≥ `min_breadth`；
4. 两样本"进聚类纤维"均 ≥ `min_fibers`（>0）。

**MAPQ 依据**：`mapq_min=20` 取自 SAM 规范 `MAPQ = −10·log10 Pr{比对位置错误}`，
MAPQ≥20 即位置错误概率 ≤1%（SAMv1 规范；minimap2 的 MAPQ 语义见 Li 2018,
Bioinformatics 34:3094–3096）。重复区读段多重比对严重，MAPQ 是唯一能把
"位置可信的分子"与"随机落位的分子"分开的现成量，因此单列为一条准入，而**不**用于
过滤指标本身——过滤会把分母和分子同时砍掉、改变密度口径，故指标仍按全 primary
读段计算，MAPQ 只进 `n_reads_mapq20` 审计列与第 2 条判定。

**纤维定义**：读段在单元内的比对碱基数 ≥ `SPAN_FRAC × min(单元长度, 读段比对长度)`，
`SPAN_FRAC=0.8` 是 `modules/fibercluster` 的 `min_span_frac=0.8` 推广到任意长度单元
（单元 ≫ 纤维时退化为"纤维落在单元内"，单元 ≤ 纤维时还原原规则 `overlap/单元长度 ≥ 0.8`）；
原规则对 100 kb–17 Mb 大单元恒为 0，无法直接用。

**verdict 四态**（`verdict` 列，`admission_detail` 给逐条 pass/fail）：

| verdict | 判定 | 入结论 |
|---|---|---|
| `comparable` | 四条全过 | ✅ |
| `mappable_subset` | 仅第 2 条（MAPQ）失败 | ❌ 仅可比对子集 |
| `not_measurable` | 第 1/3/4 条任一失败（太少读段 / 太稀 / 无纤维） | ❌ |
| `not_audited` | 该 contig 本轮未扫（`--chroms` 冒烟模式） | ❌ |

严重度顺序取自 accessibility_comparability §4：探针缺失/过稀/无纤维 → 不可测；
只在 MAPQ 侧失效 → 仅可比对子集。家族层只用池化后的第 1、2 条（`admission_detail`
注明 `breadth:fiber:not applicable at family level`）：广度与纤维是单元几何判据，
对一组互斥分段无定义——**已声明的口径差异**。

### 2.5 统计量与检验

- **log2FC** = `log2(mean_aged / mean_youth)`（第二组/对照），**负值 = 第二组更低**。
- **大单元**（区域/阵列/窗）：先算每单元 `marks/aligned_bp×1e6`，再对两样本
  `aligned_bp>0`（quantifiable）的单元取算术平均得 `mean_*`/`log2fc`；
  **配对 Wilcoxon signed-rank 只在 comparable 单元上算**（`wilcoxon_p_comparable`），
  `*_comparable` 同时给出 comparable 口径的均值与 log2FC 供核对；
  `dir_youth_gt_aged / dir_n` = quantifiable 单元中对照更高的个数（`dir_comp_*` 为 comparable 子集）。
- **TE 池**：池化率比 `rate_ratio = (marks_a/aligned_a)/(marks_y/aligned_y)`（= 2^log2FC），
  暴露量 = 比对 bp；显著性为条件二项精确检验（= 精确 Poisson 率比检验）：给定总标记数
  `T`，`marks_y ~ Binomial(T, E_y/(E_y+E_a))`。`rate_ratio_p` 打印 `0` 表示
  p < 1e-300（下溢），不是"未算"。
- **通道间对照**：m6A（Hia5 可及性足迹）与 5mC/5hmC（内源修饰）共享同一
  `aligned_bp` 分母，因此当同一单元上 m6A 的 log2FC 显著偏离 0 而 5mC/5hmC 接近 0
  时，可排除深度/归一化假象（覆盖稀疏的类除外）；反之 5mC/5hmC 自身的 log2FC
  即内源胞嘧啶修饰的变化趋势（5hmC 措辞限于“特征位移”，不写“通路/程序激活”）。
- **显著才进结论**：Wilcoxon p<0.05（comparable 单元）或率比 p<0.05 才写入结论。

### 2.6 统计口径与适用条件、局限

- **n=1/组**（youth、aged 各 1 只动物，且为两个体）：Wilcoxon / 率比 p 只反映
  "方向在单元间是否一致"，**不是样本层显著性**；结论只能写"在可比对子集上观察到
  组水平趋势"，不作衰老因果表述。
- **6mA（Hia5 沉积）= 染色质可及性足迹**，不是内源 DNA 修饰；5mC / 5hmC 是内源
  胞嘧啶修饰（按 MM 标签代码位点计数，不做 ML 阈值二值化；ML 侧未参与计算）。
  `5mC+5hmC` 合并通道复现旧 telocen_norm mCpG 口径（锚点见下）。
- **可比对性**：重复区读段多为多重比对，`aligned_bp` 与标记只来自"能比对上"的分子；
  严格表述为"可比对部分的可及性下降"，不写"重复拷贝本身"。cen_core 等高度多重比对区
  的 MAPQ 准入最紧（见 verdict 计数）。
- **卫星阵列是跨度口径**（gap≤10 kb 聚类域，与 `repeatome/completeness_stats.tsv` 的
  `span_bp` 同源），基级真实卫星占比不可测。
- **家族层无广度/纤维**（见 §2.4）；家族层 `not_measurable` 只由池化读段数判定。
- **quantifiable 与 comparable 两个均值口径并存**：两者差异大的行以 comparable 口径下结论。
- **随机窗不排重复区**，因此它不是"单拷贝背景"，只是长度加权的基因组抽样基线。
- 引擎侧自检与等价性：`--selftest` 4/4 + 1b 通道拆分自检（MM 解析 vs telocen_norm
  `mm_positions` 407 条含边界用例、1b：`parse_mm_channels` 三通道 vs 独立参考实现 +
  合并通道 = 旧 mCpG 口径、候选区间检索 vs 暴力枚举 300 组、qpos→refpos vs
  `pysam.get_aligned_pairs(matches_only=True)`、覆盖并集 vs 暴力合并 300 组）；
  chr27 七区域 × 双样本的 `aligned_bp / m6a_marks / mcpg_marks` 与
  `fiberseq_analysis/telocen_norm/region_normalized.tsv` 逐字段相同（924 字段 0 处不一致）。
  m6A 与 `5mC+5hmC` 合并通道的标记计数与旧引擎逐字段对平（m6A = 旧 m6a_marks，
  5mC+5hmC = 旧 mcpg_marks，合成 BAM 双样本三单元表与 TE 池表核对全等）。
- 锚点复现（引擎交付 README §7，telocen_norm 原锚点为 youth/aged 口径、此处按本定义换算取反，容差 0.02，实测最大偏差 0.0005）：
  m6A 通道 cen_core −0.2477、cen_flank −0.1928、subtelomere −0.1294、telomere_core −0.6075；
  `5mC+5hmC` 合并通道 +0.0049 / +0.0220 / −0.0047 / −1.0564（telomere_core 覆盖稀疏判 not_measurable）。

### 2.7 生物学意义

重复区可及性下降究竟是衰老的普遍规律、还是卵巢/生殖道特异现象，是本模块要回答的
Q1 前提。6mA（Hia5 沉积）在重复组单元上的密度 = 该处染色质的可及性足迹，因此
`class_summary_m6A.tsv` 的 log2FC 直接对应"两个体之间重复区开放程度的组水平差异"：
在可比较范围内，端粒/着丝粒四类区域、5 个卫星类中的 4 个、随机窗与 108 个 TE 池
的绝大多数，m6A 均为 aged 侧更低（cen_flank −0.193、subtelomere −0.129、
otherSat −0.110、LINE −0.140、200 随机窗 −0.138），而旧 mCpG 合并对照 ≈0
（−0.005 ~ +0.022），说明该方向不是深度或归一化假象——与"重复区可及性随年龄下降"
的普遍预期同向、量级一致。

本模块同时给出 5mC 与 5hmC 两个内源胞嘧啶修饰通道的变化趋势
（`class_summary_5mC.tsv` / `class_summary_5hmC.tsv`）：同一批重复组单元、同一
`aligned_bp` 分母与同一套准入 verdict，类层 `log2fc` 即两组的修饰密度相对变化
（负值 = 第二组 aged 侧更低）。5hmC 的变化只表述为"特征位移 / 修饰密度相对变化"，
不作通路或程序激活的推断；5mC 与 5hmC 的趋势须逐通道看，并结合 `5mC+5hmC` 合并
口径核对与旧锚点的一致性。由于 n=1/组，这一步只能作为**个体间描述性趋势**；
它同时给出边界：telomere_core 覆盖稀疏、cen_core 可比对性最差，两者的"梯度最深"
候选措辞须等逐区域 MAPQ 全量审计（roadmap T1/T2）通过后才能升级为结论。

## 3. 图像结构与元件含义（怎么读）

产物 `fig_repeatome_mod_channels.{fmt}` 由 `repeatome_plot` 规则调用
`bin/plot_repeatome_mod_channels.py` 生成，是一张三面板对照图。统一视觉编码：
**颜色 = 修饰通道**（Hia5-m6A 蓝、5mC 橙、5hmC 绿，若启用 `5mC+5hmC` 合并通道为紫）；
面板 A/B 同一行里各通道沿纵向错位 ±0.3 行做 dodge，避免点重叠。通道由目录里存在的
`class_summary{tag}.tsv` / `te_family_quant{tag}.tsv` / `random_windows{tag}.tsv`
自动识别（`mod` 少选几个通道时图上就少几种颜色，不报错）；两组名称取自
`Params.repeatome.groups`（第一组 = 对照/分母，第二组 = 实验），轴标签写作
`log2(第二组 / 第一组)`。量的定义见 §2.5，图上每个点都是其表格原值。

### 3.1 面板 A：单元层 log2FC 图谱

- **行序（自上而下）**：`Random 5 kb windows`（genome-wide control）→
  `LINE`、`SINE`、`LTR`、`DNA`、`Unknown`（TE classes (pooled)）→ 本数据集存在的
  卫星阵列类（`otherSat`、`majorSat` 等）→ `subtelomere`、`cen_flank`、`cen_core`
  （telomere / centromere regions）。最左侧竖排文字是行所属组名。
- **横轴**：`log2(实验组/对照组)`，marks per aligned Mb；0 竖线 = 无差异，
  **左 = 实验组更低**（取值为 `class_summary{tag}.tsv` 的 `log2fc_comparable`）。
- **行来源与口径**：随机窗、卫星阵列、端粒/着丝粒区域行画 `log2fc_comparable`
  （comparable 单元的均值 log2FC，§2.5）；TE 类行画 `pooled_log2fc`（跨家族池化率比）。
  某一类在所有通道都没有 comparable 值（如某数据集 telomere_core comparable=0）时
  整行不画。
- **不画星号**：显著性在 `class_summary{tag}.tsv` 的 `wilcoxon_p_comparable`
  （单元层）与 `pooled_rate_ratio_p`（TE 类）里看，图上只表达效应方向与大小。

### 3.2 面板 B：显著 TE 家族散点

- **行的单元** = `class_id`（只画 `LINE` / `SINE` / `LTR` / `DNA` / `Unknown`）；
  **一个点** = `te_family_quant{tag}.tsv` 中 `verdict=comparable` 且
  `rate_ratio_p_{slug} < 0.05` 的一个 (class_id, family_id) 池；横轴为该行的
  `log2fc_{slug}`。点在行内的小抖动（固定种子 `20261213`）只为避让，无统计含义。
- **只画显著家族**：p ≥ 0.05 的家族不入图、不入结论；每通道画的家族数记在日志
  （`panel B families: m6A=.., 5mC=.., 5hmC=..`）。点的相对横向位置读该通道的家族层
  变化方向；同家族三色并列时做通道对照（§2.5），5hmC 只表述特征位移。

### 3.3 面板 C：随机 5 kb 窗 log2FC 分布

- 每通道一条阶梯直方图（bin 宽 0.075），单元 = `verdict=comparable` 的
  `random_window`；纵轴为窗数，横轴为逐窗 `log2(实验组 / 对照组)`（由各样本
  `{slug}_per_mb` 的组均值求比）。
- 读法：分布整体左/右移即基因组范围（不排重复区的长度加权抽样基线，§2.6）的位移；
  面板 A 的 `Random 5 kb windows` 行是该分布按 comparable 单元汇总后的单点，
  两者应同向。

### 3.4 交付自查

脚本把画图摘要写进 `logdir/repeatome/repeatome_plot.log`：渠道、两组名、
`panel A rows`（行数及每行三通道数值）、`panel B families`（每通道显著家族数）、
`panel C windows`（每通道窗数）与 `saved <path>`。自查时把这三组数字与
`class_summary{tag}.tsv` / `te_family_quant{tag}.tsv` / `random_windows{tag}.tsv`
对表即可；输出文件数 = `len(Params.repeatome.formats)`。

## 4. 参考文献

- Stergachis AB et al. Single-molecule regulatory architectures captured by
  nanometer-scale long-read sequencing. *Science* 360:eaaaz1646 (2020).
  DOI: 10.1126/science.aaz1646（Hia5 m6A 足迹 / Fiber-seq 方法）
- Li H. Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics* 34:3094–3096 (2018). DOI: 10.1093/bioinformatics/bty191
  （MAPQ 语义，准入第 2 条依据）
- SAM 规范 v1：`MAPQ = −10·log10 Pr{比对位置错误}`（SAMv1，BWA/minimap2 沿用）
- Wilcoxon signed-rank / 精确 Poisson 率比（条件二项）检验：scipy
  `scipy.stats.wilcoxon`、`scipy.stats.binomtest`（引擎实现 `paired_wilcoxon` /
  `rate_ratio_test`）
- 重复组区间集与口径：`/data/16T/luosg/output/luanchao_mulatta/Fiberseq/repeatome/README.md`
  （`repeat_universe.bed` 列定义、lift 率 0.9457、跨度口径）；测量准入四条与
  verdict 档次：`/data/16T/luosg/output/luanchao_mulatta/Fiberseq/accessibility_comparability/README.md`
  §4；本模块的参考实现与结果口径：`/data/16T/luosg/output/luanchao_mulatta/Fiberseq/fiberseq_analysis/repeatome/README.md`
- 参考注释：rheMac10 RepeatMasker 经 WGA liftover 投影到 Mmul_T2T
  （`/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/rheMac10_rmsk_TE.lifted.bed`，
  非 Mmul_T2T 官方注释）
