# fiberseq/nucpos — TSS 周围核小体定位/相位分析子模块

以 TSS(或 BED 锚点)为中心收集单纤维核小体中心,按「锚点上/下游第
i 个核小体」分槽,统计每槽偏移(中位数/均值/离散度),出表 + PDF。
属 fiberseq 家族(布局 C),共享父目录 `../fiberseq.yaml` 环境与
`bin/` 脚本;家族输入约定见 [fiberseq/README.md](../README.md)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir` (config) | 元素目录(默认 `common/4_elements`,家族唯一权威布局):`{indir}/{sample_id}/{sample_id}.nuc.bed.gz`(核小体 BED12,bgzip) |
| `genome.gtf` (config) | 基因注释,取每 gene 的 TSS 作锚点(**必填**,缺失报错) |
| `samples` (config) | 样本 ID 列表 |
| `outdir` / `logdir` / `ROOT_DIR` (config) | 输出(默认 `fiberseq_analysis/nucpos`)/日志/项目根 |

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.nuc_offset_per_anchor.tsv   # 每锚点 × 槽位偏移
{outdir}/{sample_id}/{sample_id}.nuc_offset_summary.tsv      # 槽位汇总(均值/离散度)
{outdir}/{sample_id}/{sample_id}.nucpos.<fmt>               # 相位图(formats 多格式,默认 pdf)
```

表列含义(图的读法见 §2):

`{sample}.nuc_offset_per_anchor.tsv` 每行 = 一个锚点的一个槽位:

| 列 | 含义 |
|---|---|
| `chrom` / `center` / `anchor` / `strand` | 锚点:TSS 所在染色体、坐标、基因名、链方向 |
| `slot` | 槽位编号,`±1` = 距锚点最近的上/下游核小体、绝对值向外递增(指派规则见 §3) |
| `n_fibers` | 该锚点保留的纤维数(同一锚点各行同值) |
| `n_obs` | 该锚点该槽位的观测数 = 指派到该槽的核小体中心个数 |
| `mean_offset` / `sd_offset` | 该锚点该槽位偏移的均值/标准差(bp) |
| `sd_full` | 该锚点该槽位完整纤维偏移的标准差(完整纤维口径见 §3;无完整纤维时 NA) |

`{sample}.nuc_offset_summary.tsv` 每行 = 一个槽位,跨全部锚点、全部纤维合并:

| 列 | 含义 |
|---|---|
| `slot` / `n_obs` | 槽位与合并后总观测数(远槽因窗口截断逐槽递减,见 §3) |
| `mean_offset` / `median_offset` / `sd_offset` | 该槽全部偏移观测的均值/中位数/标准差(bp) |
| `n_full` / `sd_full` | 完整纤维侧观测数与偏移标准差(右图曲线取数;同侧各槽恒定,口径见 §3) |

回执:`{outdir}/{sample_id}/fiberseq_nucpos_run_{sample_id}.sh`(另有
`{logdir}/cmd/...` 时间戳历史,见父 README);日志
`{logdir}/{sample_id}/fiberseq_nucpos_run.log`。`fiberseq_nucpos_result`
聚合全部样本 summary。

### 1.3 参数

config 位于 `Params.fiberseq_nucpos` 下:

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `genome.gtf` | `-g` | — | TSS 锚点来源,必填 |
| (anchor) | `--anchor` | `tss` | 锚点语义(tss/bed,规则固定 tss) |
| `indir` | `-u` | `common/4_elements` | 核小体 BED12 |
| `Params.fiberseq_nucpos.upstream_nucs` | `-5` | 5 | 上游核小体槽数 |
| `Params.fiberseq_nucpos.downstream_nucs` | `-3` | 5 | 下游核小体槽数 |
| `Params.fiberseq_nucpos.min_fibers` | `-i` | 10 | 每锚点最少纤维数,不足剔除 |
| `Params.fiberseq_nucpos.formats` | `-f/--format`(可重复) | ["pdf"] | 相位图输出格式(多种同时输出),合法值 png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba |
| (threads) | — | 4 | `rule_res("fiberseq_nucpos")` 可覆盖 |
| (mem_mb) | — | 6000 | 资源声明 |

直接调用示例(引擎命令,与规则生成的回执一致):

```bash
python modules/fiberseq/bin/nucpos.py \
    -g genes.gtf --anchor tss \
    -u common/4_elements/s1/s1.nuc.bed.gz \
    -o fiberseq_analysis/nucpos/s1 --sample s1 \
    -5 5 -3 5 -i 10 -l log/s1/fiberseq_nucpos_run.log
```

## 2. 图像结构与元件含义(怎么读图)

本节只回答「图上画的是什么」:整体布局、每个视觉元件的呈现与含义、看图
要点;偏移/标准差等数值怎么算一律在 §3,本节不重复。图 1 行 2 面板,
左 = 定位面板,右 = phasing decay 面板。

### 2.1 整体布局

```
┌ 左:{sample} nucleosome positioning ─┐ ┌ 右:phasing decay ──────────┐
│ 标题 = 样本名 + nucleosome positioning │ │ 标题 = phasing decay           │
│ y: median offset from anchor (bp)     │ │ y: offset SD (bp, complete)    │
│ x: slot -5..-1, 1..5                  │ │ x: |slot| 1..5                 │
│ 深蓝中位曲线 + 每槽箱线 + y=0 灰虚线   │ │ 上/下游两条离散度曲线(带图例) │
└───────────────────────────────────────┘ └────────────────────────────────┘
```

### 2.2 左面板元件(核小体定位)

| 元件 | 视觉呈现 | 含义 |
|---|---|---|
| x 轴槽位 | `-5..-1`、`1..5` 整数刻度,无 0 槽 | 相对锚点的槽位:`±1` = 距锚点最近的上/下游核小体,绝对值向外递增(指派规则见 §3)。轴标签 "(0 = anchor, ±1 = nearest)" 同义 |
| y 轴 | bp 刻度,含负值 | 核小体中心相对锚点的偏移:负 = 锚点上游,正 = 下游 |
| 灰色水平虚线 | y=0,`--` | 锚点(TSS)参考线 |
| 深蓝折线 `#2c3e50`,"o-" | 每槽一个圆点 + 连线 | 各槽偏移中位数,左图主读数 |
| 箱线 + 红色中线 `#c0392b` | 每槽一个箱线图,不画离群点 | 箱体 = 该槽全部偏移观测的 Q1–Q3(合并口径见 §3),红线 = 中位数(与蓝线同值);须 = 1.5×IQR 范围内的最远观测,长尾被截断不显示 |

### 2.3 右面板元件(phasing decay)

| 元件 | 视觉呈现 | 含义 |
|---|---|---|
| x 轴 | `1..5` | 槽位到锚点的距离(\|slot\|),上游、下游各占一条曲线 |
| y 轴 | bp 刻度 | 该槽偏移的标准差(仅完整纤维,全部锚点合并,口径见 §3) |
| 紫色实线 `#8e44ad`,"o-" | 每 x 一个圆点,图例 downstream | 下游槽位(`1..5`)的离散度曲线 |
| 橙色虚线 `#e67e22`,"s--" | 每 x 一个方点,图例 upstream | 上游槽位(`-1..-5`,按 \|slot\| 作图)的离散度曲线 |

### 2.4 看图要点

- 左图先看深蓝中位曲线:过原点、上下游对称、相邻槽步长近似恒定 →
  锚点两侧规则相位阵列;相邻槽中位数之差即该样本的核小体间距读数。
- 再看 `±1` 槽位置:中位偏移约百余 bp(核小体中心到锚点距离)即锚点
  两侧核小体缺失区(NDR)格局;若 `±1` 落在 ±200 bp 以外,提示该处
  无清晰 NDR。
- `mean_offset` 与 `median_offset` 明显分叉(均值远大于中位数)说明该槽
  有长尾:部分纤维/锚点的「第 k 近核小体」离锚点很远。
- 箱体即该槽 pooled 偏移分布(§2.2);须按 1.5×IQR 截断、离群点不画,
  长尾看不到——尾部信息看 summary 表 `mean_offset` 与 `median_offset`
  是否分叉,或 `sd_offset`。
- 右图纵轴是位置不确定度,不是「相位强度」:SD 与核小体间距同量级时,
  规则阵列只是跨锚点平均出来的规律,单基因/单纤维层面定位并不紧;
  基因级结论必须回 per_anchor 表逐锚点看,不能拿汇总曲线代读。
- 右图 SD 随 |slot| 增大 = 定位散布向外累积(经典相位随距离衰减),方向
  可解读;但曲线集合是「窗内该侧核小体数 ≥ 槽数」的完整纤维(§3,同侧
  各槽为同一批纤维),疏松纤维不参与——结论只覆盖该群体,不反向解读为
  「越远定位越准」。
- 样本间比较:左图比中位曲线步长、上下游对称性与 `±1` 位置,右图比
  完整纤维 SD 水平;两样本曲线几乎重合即无系统性定位差异。

## 3. 算法原理

`nucpos.py` 沿 Cell Rep Methods 2024 的核小体定位分析,各量推导:

1. 锚点:从 GTF 提取每 gene 的 TSS(链方向校正)作锚点;
2. 槽位指派:以锚点为中心开 ±(槽数+1)×300 bp 窗口(默认 ±1800 bp),
   收集窗口内每条纤维的核小体中心(BED12 blocks 中点),逐纤维按坐标
   排序,取距锚点最近的上游 ≤`upstream_nucs` 个、下游 ≤
   `downstream_nucs` 个,依次记槽位 `-1..-5` / `1..5`(`-5`/`-3` 控制范围);
3. 偏移:offset = 核小体中心 − 锚点坐标(bp,负 = 上游,正 = 下游);
4. 汇总:每槽偏移的全部观测(所有保留锚点 × 所有纤维)合并(pooled)
   后取均值/中位数/标准差 → summary 表;逐锚点均值/标准差 →
   per_anchor 表。是合并口径,不是逐锚点统计量的再平均;
5. 完整纤维口径(右图统计量):只保留窗内该侧核小体数 ≥ 该侧槽数的
   纤维侧,每槽偏移在该集合上取标准差 → summary `sd_full`,逐锚点
   同口径 → per_anchor `sd_full`;`n_full` = 该集合观测数,同侧各槽
   恒定(每条完整纤维侧每槽恰一个观测)。操作化选择:同一批纤维覆盖
   所有槽位,消除「远槽只由密集纤维贡献」的槽间选择差与窗口截断的
   槽间不可比,使离散度随距离的方向可解读;代价是结论只覆盖窗内该侧
   排布完整的纤维。方法出处见 §4,完整纤维口径为本模块操作化定义。
6. `min_fibers` 过滤低覆盖锚点,保证偏移估计可靠;窗口截断使远槽
   `n_obs` 逐槽递减,属预期现象(偏移口径,左图与表主列)。

生物学意义:核小体定位是转录可及性的物理基础——TSS 周围
相位清晰度反映染色质状态(活跃基因 +1 紧凑、上游有序;沉默基因
相位模糊),样本间对比可观察衰老/处理对染色质组织的影响。

## 4. 参考文献

1. Peter CJ et al. *Single chromatin fiber profiling and nucleosome
   position mapping in the human brain*. Cell Reports Methods 4(12):100911,
   2024. DOI: 10.1016/j.crmeth.2024.100911(方法出处)。
2. 家族其余方法来源见 [fiberseq/README.md](../README.md) Sources:
   DOI: 10.1101/gr.279095.124、DOI: 10.1038/s41588-025-02324-w。
