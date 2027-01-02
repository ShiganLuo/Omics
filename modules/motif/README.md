# motif — 区域集 motif 扫描与位点合并（一级模块）

在任意物种的任意区域集合（启动子、FIRE 元件、TE 等 BED）上扫描 MEME 格式
motif，并把多个区域集的命中位点合并成一张统一位点表（BED6 + meta）。

模块只依赖 numpy + pysam（复用 fiberseq.sif），任何流程都可 `module motif` 引入。

## 1. 怎么跑

### 1.1 输入

| 输入 | 配置键 | 说明 |
|---|---|---|
| 区域集 BED | `regions` | `{set_name: BED(.gz)路径}`，每个 set 单独扫描；BED≥3 列，第 4 列作为 region name |
| 参考基因组 | `genome.fasta` | 需 .fai 索引（`genome.fai` 可选，给出时按 .fai 染色体顺序排序合并表） |
| motif 库 | `genome.motif_file` | MEME 格式（`MOTIF <matrix_id> <name>` + letter-probability matrix） |

### 1.2 输出

```
{outdir}/motif_scan/{set}/{set}.motif_sites.bed        # 每 set 的命中位点 BED6
{outdir}/motif_scan/motif_sites_combined.bed           # 合并 BED6（col4 = motif 显示名）
{outdir}/motif_scan/motif_sites_combined.meta.tsv      # + matrix / set 列
```

回执：`{outdir}/motif_scan/<rule>_<key>.sh` + `log/cmd/<rule>_<key>_<时间戳>.sh`
双写；日志 `{logdir}/{set}/motif_scan.log`、`{logdir}/motif/motif_sites.log`。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.motif.motif_scan.pwm_threshold` | `-t/--pwm-threshold` | 0.8 | 命中阈值 = 比例 × PWM 满分 |
| `Params.motif.motif_sites.names` | `-n/--names-json` | {} | matrix_id→显示名覆盖表（空则取 MEME 的 MOTIF 名） |
| `outdir` / `logdir` / `ROOT_DIR` | — | `motif_analysis` / `log` / `.` | 目录与仓库根 |
| `env.motif` | — | `/data/16T/Database/env/fiberseq/fiberseq.sif` | 环境映射（`sif("motif.yaml")` 按 yaml stem 查） |

资源键：`resources.motif_scan`（threads 8, mem 8000）、`resources.motif_sites`（1, 4000）。

### 1.4 实际运行（luanchao_mulatta 区域集复现）

```json
{
  "outdir": "/data/16T/luosg/.hermes/cache/scratch/motif_test/out",
  "logdir": "/data/16T/luosg/.hermes/cache/scratch/motif_test/log",
  "ROOT_DIR": "/data/16T/luosg/workflow/Omics",
  "regions": {
    "promoter_2kb": "/data/16T/luosg/output/luanchao_mulatta/Fiberseq/fiberhmm/analysis/regions/promoter_2kb.bed.gz",
    "fire_union": "/data/16T/luosg/output/luanchao_mulatta/Fiberseq/fiberhmm/analysis/regions/fire_union.bed.gz"
  },
  "Params": {"motif": {
    "motif_scan": {"pwm_threshold": 0.8},
    "motif_sites": {"names": {"MA0506.3": "NRF1", "MA0095.4": "YY1", "MA0037.5": "GATA3"}}
  }},
  "genome": {
    "fasta": "/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/GCF_049350105.2_T2T-MMU8v2.0_genomic.fa",
    "fai": "/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/GCF_049350105.2_T2T-MMU8v2.0_genomic.fa.fai",
    "motif_file": "/data/16T/luosg/output/luanchao_mulatta/Fiberseq/fiberhmm/analysis/nonuc/motif_scan/motif_panel.meme"
  },
  "env": {"motif": "/data/16T/Database/env/fiberseq/fiberseq.sif"}
}
```

```bash
cd /data/16T/luosg/workflow/Omics
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  snakemake -s modules/motif/motif.smk --configfile motif.config.json \
  --cores 16 motif_result
```

（直接命令见回执脚本与日志 `Executing:` 行。）

## 2. 怎么读

- `{set}.motif_sites.bed`：`chrom start end name score strand`，首行表头；
  `name` 形如 `{matrix_id}@{region_name}`。
- `motif_sites_combined.bed`：同列，`name` 换成 motif 显示名；`meta.tsv` 追加
  `matrix`（JASPAR 矩阵号）与 `set`（来源区域集）两列，同一物理位点跨 set 各占一行。

## 3. 怎么算

### 3.1 motif 扫描（`bin/motif_scan.py`）
MEME 位置概率矩阵 → log-odds PWM（`log2(p/0.25)`，伪计数 0.001；N 记 −2.0）；
正反两条链按窗口累加打分；得分 ≥ `pwm_threshold × Σ max_j(score_j)` 记一个命中，
输出位点 BED6。序列经 pysam 按区域取出，相邻区域用 N 分隔拼块后并行扫描。

### 3.2 合并（`bin/combine_motif_sites.py`）
逐 set 读入命中位点，矩阵号取 name 的 `@` 前半段，显示名按 MEME `MOTIF` 行解析，
`--names-json` 覆盖优先；按 `.fai` 染色体顺序（缺省按 chrom 名）+ start 排序，
写出 BED6 与含 `matrix`/`set` 的 meta 表。

### 3.3 生物学意义
区域集上的 motif 命中位点表回答“调控元件序列里有没有该 TF 的结合位点、在哪”，
是后续做位点级可及性/足迹（如 fiberhmm 模块的 fiberhmm-footprint）或富集分析的
输入；本模块不判断位点是否被实际占据。

## 4. 参考文献

1. MEME motif 格式与 PWM 扫描 https://meme-suite.org/meme/doc/meme-format.html
2. JASPAR 矩阵来源 https://jaspar.elixir.no/
