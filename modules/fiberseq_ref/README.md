# fiberseq_ref — Fiber-seq 下游分析的基因组级参考构建（端粒/着丝粒/卫星/重复组/面板）

把 `modules/fiberseq` 的 telocen_norm / repeatome / cen_read_level 所消费的
**基因组级参考产物**从「一次性手工脚本」收编为可复现的独立模块：给定参考基因组
fasta/fai、TE 注释 bed、RepeatMasker  Runs（模块内跑）、卫星类映射与物种参数，
一次产出 4 个参考文件并在 `genome.references.<genome>` 注册（`telocen_bed`、
`sat_arrays_bed`、`repeat_universe_bed`、`alphasat_panel`）。

生命周期是「每个基因组建一次、随注释变更才重建」，不接入任何样本 workflow 的
DAG（与 `modules/censatbuild` 同定位）；样本流程只读注册路径（缺参考时 node.py
跳过对应分析）。

## 1. 规则

| rule | 类型 | 输出（`<outdir>/`） |
|---|---|---|
| `fiberseq_ref_repeatmasker` | 全基因组 RepeatMasker（逐 contig、合并 .out；Dfam 4.0） | `{genome_name}.rm.out` |
| `fiberseq_ref_sat_arrays` | RepeatMasker 卫星命中按类聚类成阵列 | `{genome_name}.sat_arrays.bed` |
| `fiberseq_ref_telomere_ref_annot` / `fiberseq_ref_assembly_telomere_scan` | 复用 `modules/telomere/length`（参考基因组当作唯一 sample，`assembly_scan` 方法） | `telomere/length/ref_annot/*`、`telomere/length/assembly_scan/{genome_name}/{genome_name}_assembly_telomere.tsv` |
| `fiberseq_ref_telomere_regions` | 复用 `modules/telomere/regions` | `telomere/regions/{genome_name}/{genome_name}.telomere.bed` |
| `fiberseq_ref_cen_regions` | 每染色体主卫星阵列 + 侧翼 | `{genome_name}.cen_regions.bed` |
| `fiberseq_ref_telocen_regions` | 合并端粒/着丝粒两类 BED | `{genome_name}.telocen_regions.bed` |
| `fiberseq_ref_repeat_universe` | TE 元件 + 卫星阵列 → 6 列互斥分段 | `{genome_name}.repeat_universe.bed` |
| `fiberseq_ref_sat_panel` | 着丝粒卫星 k-mer 哈希面板 + 留出验收 | `{panel_name}_k{k}.npz`、`{panel_name}_validation.json` |
| `fiberseq_ref_result` | 聚合目标（同时声明上述全部输出） | 无新产物 |

## 2. 配置（`fiberseq_ref.json`）

```json
{
  "genome_name": "T2T_mhaESC_v1.5",
  "genome": {
    "fasta": "/path/ref.fa",
    "fai": "/path/ref.fa.fai",
    "te_bed": "/path/lifted_rmsk_TE.bed",
    "class_map": "/path/sat_class_map.tsv"
  },
  "Params": {"fiberseq_ref": {
    "repeatmasker": {"species": "Mus musculus",
                      "famdb_dir": "/path/famdb40_runtime",
                      "repeatmasker": "RepeatMasker", "threads": 64},
    "sat_arrays": {"rm_class": "Satellite", "gap": 10000, "other_class": "otherSat"},
    "telocen": {"subtelomere": 100000, "telomere_min_len": 1000,
                 "cen_array_class": "majorSat", "cen_flank": 100000,
                 "cen_min_len": 100000, "assembly_scan_length": 50000},
    "sat_panel": {"k": 17, "family_pattern": ["GSAT_MM", "SYNREP_MM"],
                   "panel_name": "majorsat_panel",
                   "val_locs": "[['chr1', pos, 15000], ...]",
                   "min_heldout_median": 0.10, "max_unique": 0.05,
                   "max_random": 0.005}
  }},
  "env": {"fiberseq_ref": "/data/16T/Database/env/<owner>/<owner>.sif",
          "telomere": "/data/16T/Database/env/telomere/telomere.sif"}
}
```

参数表（默认值）：

| 键 | 默认 | 说明 |
|---|---|---|
| `genome.fasta` / `genome.fai` | 必填 | 参考基因组与索引 |
| `genome.te_bed` | 必填（repeat_universe） | canonical 8 列 TE BED：表头 `#chrom start end subfamily_id score strand family_id class_id`（按列名解析；兼容旧 7 列 GENCODE 表头） |
| `genome.class_map` | 必填（sat_arrays） | 2 列 TSV：RepeatMasker repName 子串 → 卫星类（首个命中生效）；小鼠示例见 `classmaps/mouse.tsv` |
| `Params.fiberseq_ref.repeatmasker.species` | 必填 | RepeatMasker `-species` 术语（如 `Mus musculus`） |
| `...repeatmasker.famdb_dir` | 空 | FamDB runtime 目录（内含 `famdb.py` 与 `Libraries/famdb/*.h5`），作为 `FAMDB_DIR` 环境变量传给 RepeatMasker（RepeatMasker 4.2.4 + FamDB format 3.0 / Dfam 4.0 配套） |
| `...repeatmasker.repeatmasker` / `.threads` | `RepeatMasker` / 64 | 可执行名与 `-pa` |
| `...sat_arrays.rm_class` | `Satellite` | 只保留 RepeatMasker class 含该子串的命中；空串=全部 |
| `...sat_arrays.gap` / `.other_class` | 10000 / `otherSat` | 阵列聚类最大间隔 / 未匹配类的回退 |
| `...telocen.subtelomere` | 100000 | subtelomere 向内侧窗口 |
| `...telocen.telomere_min_len` | 1000 | 短于该长度的端粒束过滤 |
| `...telocen.cen_array_class` | `majorSat` | 作为 cen_core 的卫星阵列类 |
| `...telocen.cen_flank` / `.cen_min_len` | 100000 / 100000 | 主阵列两侧 flank / 主阵列最小长度（不足即跳过） |
| `...telocen.assembly_scan_length` | 50000 | 参考端粒扫描末端窗口 |
| `...sat_panel.k` | 17 | k-mer 长度 |
| `...sat_panel.family_pattern` | `[]` | RepeatMasker repName 子串列表（大小写不敏感，建面板的卫星家族） |
| `...sat_panel.panel_name` | `sat_panel` | 输出前缀 `<panel_name>_k<k>.npz` |
| `...sat_panel.val_locs` | 空 | JSON 字符串 `[[contig, pos, len], ...]` 唯一序列对照窗；contig 必须在该 ref 的 fai 中（空则用 Mmul_T2T 默认，非 Mmul 必须显式传） |
| `...sat_panel.min_heldout_median` / `.max_unique` / `.max_random` | 0.10 / 0.005 / 0.005 | 面板验收阈值（写入 validation json） |

## 3. 算法原理与生物学意义

### 3.1 为什么还要跑 RepeatMasker（为什么不用已有 TE GTF / GTF 为什么没有卫星）

本模块要建的是**卫星/着丝粒**类注释。参考基因组通常已有 TE 注释（如
`GRCm39_GENCODE_rmsk_TE.gtf` / 由它 liftover 得到的 `..._rmsk_TE.lifted.bed`），
但这类"TE GTF"替代不了卫星注释。

**(a) TE GTF / rmsk_TE 为什么一般不含（或不全含）卫星序列的注释**

1. **口径定义就是"转座元件"**：GENCODE / UCSC 的 `rmsk_TE` 产品是 RepeatMasker
   输出按 class 过滤后的转座子集合（SINE / LINE / LTR / DNA / RC / Retroposon
   等）；卫星（Satellite，串联重复）不是转座元件，被排除在这个产品口径之外。
   本机 `GRCm39_GENCODE_rmsk_TE.gtf`（585 MB）里的 Satellite 行是过滤残留，
   零星几个家族（GSAT_MM 91 行，无 mouse minor satellite、无着丝粒 majorSat
   阵列）。
2. **体量与格式目的**：小鼠着丝粒 satellite 阵列约占总基因组的 5–6%
   （本参考 majorSatellite 176.6 Mb）；串联阵列是 Mb 级连续块，不是一个个
   离散的"基因模型"。GTF 面向离散、有界的基因/元件模型（用于计数、浏览器
   展示），把百万级串联单体/阵列行塞进 TE GTF 会让文件膨胀且下游计数语义混乱
   （featureCounts / TE 表达分析要的是转座元件拷贝）。
3. **重复库的历史局限**：经典卫星序列曾被 RepBase 收录后移除，Dfam 里 curated
   小鼠卫星家族也很少（Dfam 4.0 curated 无名为 major/minor satellite 的家族）；
   用旧库跑出来的 RepeatMasker 输出本身就缺少 major satellite 模型，导出的
   TE GTF 自然没有这部分注释。
4. **坐标与可迁移性**：跨组装/跨版本的 TE GTF 多为 liftover 投影，高重复的
   串联阵列在 liftover 中易断裂/丢失（本参考的 lifted TE bed 来自 GRCm39
   rmsk_TE，Satellite 类只有 6 个家族共 2.9 万命中：GSAT_MM 54 条、
   SYNREP_MM 0 条、无 minor satellite；而本 T2T 参考原位 RepeatMasker 得到
   GSAT_MM 1263 条 + SYNREP_MM 671 条、176.6 Mb）。

**(b) 因此哪些产物不能从 TE GTF 得到，哪些可以**

| 产物 | 能否用 TE GTF/GFF 代替 RepeatMasker | 原因 |
|---|---|---|
| `sat_arrays.bed` | 不能 | 需要 Satellite 类、repName 级命中区间与 `--rm-class Satellite` 过滤；TE GTF 无 majorSat 阵列且为投影坐标 |
| `cen_core` / `telocen_regions.bed` 的着丝粒部分 | 不能 | 同上，cen_core 取每条染色体最长 majorSat 阵列 |
| 卫星 k-mer 面板 | 不能 | 面板取卫星家族（GSAT_MM/SYNREP_MM）逐命中区间建 k-mer；TE GTF 里无这些命中 |
| `repeat_universe.bed` 的 TE 部分 | 可以（需转换） | TE GTF 含 gene_id/family_id/class_id 属性，可转成 canonical 8 列 TE BED 喂 `--te-bed`；模块目前只收 BED，不直接读 GTF |
| 端粒 `telomere_core/subtelomere` | 无关 | 不用 TE 注释，来自参考基因组端粒扫描 |

**(c) 模块的做法与何时可以省掉 RepeatMasker**

`genome.te_bed` 只用于 `repeat_universe` 的 TE 部分；卫星部分一律由
`fiberseq_ref_repeatmasker` 重新扫描参考基因组（RepeatMasker 4.2.4 + Dfam 4.0，
`--rm-class Satellite` 只保留卫星类命中，TE 命中不参与下游）。若将来有一个
**在 T2T 参考上原位生成的、含卫星家族的完整 RepeatMasker 注释**（.out 或带
repName/repClass 的 GFF/GTF，非 liftover 投影），则 `sat_arrays`、`cen_core`、
卫星面板与 `repeat_universe` 的 TE 部分都可直接从它派生，无需重复扫基因组
（只剩端粒扫描还要读 fasta）。本模块的 `.out` 本身也可以保留 `-gff` 并转
GTF 存档，作为这种 T2T 原生注释复用。

### 3.2 sat_arrays：命中聚类

读 RepeatMasker `.out` 表（`repeatmasker_genome.py` 合并后的 11+ 列），按
`--rm-class`（默认 `Satellite`）过滤 repClass 含该子串的行；repName 经
`class_map` 首个子串命中定成类（未命中 → `other_class`）。按 `(contig, class)`
对命中区间排序后做一维聚类：相邻命中间隔 ≤ `--gap`（默认 10 kb）并入同一
阵列，阵列区间取 min(start)–max(end)；`other_class` 的散在小命中也会成阵列，
下游按类汇总。

### 3.3 telocen_regions：四类区域

- `telomere_core`：把参考基因组当唯一 sample 跑 `modules/telomere/length` 的
  `assembly_scan`（`scan_assembly_telomere.py`：contig 两端各 50 kb 窗口内
  以 TTAGGG/CCCTAA 富集判定端粒束，窗口自匹配阈值定位 tract），保留 tract
  长度 ≥ `telomere_min_len`（默认 1 kb）的末端。
- `subtelomere`：紧邻每个 telomere_core 内侧 `subtelomere` bp（默认 100 kb）。
- `cen_core`：每条染色体上长度最大的 `cen_array_class`（默认 `majorSat`）阵列，
  长度 < `cen_min_len`（默认 100 kb）跳过并在日志告警。
- `cen_flank`：cen_core 两侧各 `cen_flank` bp（默认 100 kb）；左侧越过 contig
  起点时跳过，右侧越过 contig 末端时由 `merge_telocen_bed.py` 用 fai 截断。
- 合并后同类区间不允许重叠（报错），不同类可重叠；输出按 fai contig 顺序、
  start 排序。

### 3.4 repeat_universe：扫描线互斥分区

输入 TE bed（canonical 8 列：subfamily_id / family_id / class_id）与 sat_arrays；对每条 contig 把所有
区间端点作为事件扫描线切分，每段 `[pos, next)` 依据"覆盖来源"定标签：
仅 TE → `te`（class_id=class_id, family_id=family_id）；仅卫星 → `sat`
（class_id=`sat:<class>`, family_id=`NA`）；两者共存 → `te+sat`（标签取 TE）。
同源区间重叠时"先起始者优先、同起点取更长"；相邻段标签相同则合并。输出 6 列
`#chrom start end source class_id family_id`，行间严格互斥（供 repeatome 的
`RepeatUniverse` 单点包含查找，避免同一碱基在 TE 与卫星两类里重复计数）。

### 3.5 卫星 k-mer 面板

1. 取 repName 命中 `family_pattern`（可多个子串）的 RepeatMasker 区间作为
   卫星序列母本；每 10 条留出 1 条（10%）做验收，其余参与建面板。
2. 对每条区间滚动计算 canonical k-mer（k=17）：4 进制编码的前向与反向互补值
   取小（旋转/链向归一）；过滤低复杂度——AT 碱基 ≥ 75% 或相邻相等对 ≥ 5
   （同聚物 ≥ 6）。所有 k 值取 `numpy.unique` 得面板（sorted uint64）。
3. 验收指标（`*_validation.json`）：
   - `heldout_monomer_median`：留出真单体序列中命中面板的 k-mer 比例中位数，
     须 ≥ `min_heldout_median`（默认 0.10）——面板灵敏度；
   - `unique_genome_max`：`val_locs` 指定的唯一序列对照窗内命中比例最大值，
     须 ≤ `max_unique`（默认 0.005）——面板污染/特异性；
   - `random_max`：3 条随机 15 kb 序列的命中比例最大值，须 ≤ `max_random`。
   任一不达标报错退出（保留 json 便于审计）。`max_unique` 需按物种校准：
   小鼠 major satellite 为 AT 富集（36% GC）重复，17-mer 在常染色质 15 kb 窗
   自带 0.7–2% 背景（阵列内 0.76–1.0、随机 0.0002），故 T2T_mhaESC_v1.5 用
   0.05 阈值（记录在验证 json 的 `thresholds`）。

### 3.6 生物学意义

端粒、着丝粒及核周卫星阵列属高度重复序列，短读段/长读段比对与组蛋白修饰、
m6A/m5CpG 密度量化都在这些区域受比对偏差影响。把四类端粒-着丝粒区域、
全基因组卫星阵列与互斥重复分区固定为**基因组级参考**后，`telocen_norm` /
`repeatome` / `cen_read_level` 才能在同一坐标口径下做两组样本间的
深度归一化比较、重复组修饰密度比较与无比对卫星读段筛查。本模块只是参考
注释构建，不产生样本结论；参考本身的证据边界（如小鼠 Dfam 家族名→类映射
依据 234 bp 周期）已在 `classmaps/mouse.tsv` 与本 README 写明，解读时须沿用。

## 4. 环境与依赖

- 本模块 `conda: "fiberseq_ref.yaml"`（python 3.11 + numpy + repeatmasker≥4.2.4）；
  端粒规则复用 `modules/telomere/length` 与 `modules/telomere/regions`
  （`../telomere.yaml`，env 映射 `telomere`）。`fiberseq_ref.yaml` 的 SIF 若尚未
  构建，可在 `env.fiberseq_ref` 映射到已验证的等价镜像（本机验证用
  `/data/16T/Database/env/centromere/centromere.sif`：RepeatMasker 4.2.4 +
  python + numpy）。
- FamDB：RepeatMasker 4.2.4 只读 FamDB format 3.0（Dfam 4.0）。`famdb_dir`
  需构造为 runtime 目录：拷贝 sif 内 `share/famdb-3.0.0/{famdb.py,famdb_*.py,famdb.conf}`
  并建 `Libraries/famdb/` 放 Dfam 4.0 的 h5（root `*.0.h5` + consensus 分区），
  规则把该路径经 `FAMDB_DIR` 环境变量交给 RepeatMasker。运行容器的
  `--singularity-args` 需 bind 该 famdb 目录（run_module.py 自动收集 config 路径）。

## 5. 测试

`module_test/fiberseq_ref_fiberseq_ref/`：用小鼠 T2T chr1 前 3 Mb 切片（含端粒
与 majorSat 阵列）+ 3 Mb 常染色质切片（含 TE 子集）跑全链路；环境映射复用
`centromere.sif`（fiberseq_ref）与 `telomere.sif`（telomere）。
切片验证时 `max_unique` 取 0.05（常染色质对照窗密度实测 0.00013），10 个 job
全部通过（2026-12-26）。本模块 snakefile 含 `module` / `use rule` 块（复用
telomere 模块），`run_module.py --dry-run` 的全局求值不解析这类语法，测试直接
用 snakemake 驱动 effective config：

```bash
python run_module.py --module fiberseq_ref \
  --config module_test/fiberseq_ref_fiberseq_ref/config.json --dry-run   # 生成 effective config
snakemake -s modules/fiberseq_ref/fiberseq_ref.smk \
  --configfile module_test/fiberseq_ref_fiberseq_ref/fiberseq_ref.config.json \
  --cores 8 --sdm apptainer --singularity-args "--bind /data/16T"
```

生产参考的验收见
`/data/16T/Database/Reference/mouse/NCBI/T2T_mhaESC_v1.5/REFERENCE_BUILD.md`：
用本模块脚本对同一输入重跑，`sat_arrays.bed` / `repeat_universe.bed` /
`telocen_regions.bed` 与注册文件文本一致，`majorsat_panel_k17.npz` md5 与
`_validation.json` 一致。

## 6. 已知限制 / Pitfalls

- 小鼠 Dfam 4.0 curated 没有名为 major/minor satellite 的家族：GSAT_MM /
  SYNREP_MM 按 234 bp 周期证据映射为 `majorSat`（`classmaps/mouse.tsv`）；
  小鼠 minor satellite 在此基因组（T2T_mhaESC_v1.5）仅 Dfam 的 MurSAT1 命中
  落在 chrX/chrY，未形成常染色体阵列。换物种须重新核验 class_map 依据。
- chrY 主阵列长度 < `cen_min_len` 时不出 cen_core（小鼠 T2T 为 95.8 kb），
  chrM 无卫星；这些由日志记录，不静默。
- RepeatMasker 每 contig 中间文件（`.cat.gz` 等）跑完即删，但若中断可在
  `RepeatMasker/<contig>/.done` 断点续跑。

## 7. 参考文献

- RepeatMasker 4.2.4 + Dfam 4.0（FamDB format 3.0）：https://www.repeatmasker.org/ 、https://www.dfam.org/
- 端粒参考扫描：`modules/telomere/length`（`scan_assembly_telomere.py`）
- 消费方模块：`modules/fiberseq/telocen_norm`、`repeatome`、`cen_read_level`
