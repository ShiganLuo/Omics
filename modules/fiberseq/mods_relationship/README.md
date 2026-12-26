# mods_relationship — 5mC/5hmC 关系与两组差异

对 Fiber-seq 比对 BAM 中 jasmine 调用的胞嘧啶修饰(MM/ML)按 CpG 二联体聚合,
产出 **5mC 与 5hmC 的关系指标**(全局组成、窗口层关系、单分子共现、上下文分布)
以及两组样本(如 youth vs aged)的差异;图件全部通过墨迹级排版门后落盘。

**数据边界**:jasmine(PacBio)只提供 5mC(CpG dyad 级)与 5hmC(链特异)两个模型,
交付 BAM 的 MM/ML 中没有 5fC(C+f)/5caC(C+g)调用(两样本各 3 万条 reads 普查为 0),
因此本模块不分析 5fC/5caC;6mA(A+a/T-a,开放性标记)也不在本模块口径内。

**读法地图**:看懂图上的数字 → §2;逐图读法与星号含义 → §3;统计设计(星号为什么
这样算)→ §4;坐标映射/注释/墨迹门等实现细节 → §5;局限与生物学依据 → §6。

## 1. 怎么跑

### 输入

| 输入 | 来源(config 键) | 说明 |
|---|---|---|
| 比对 BAM(带 jasmine MM/ML) | `inputs.mods_relationship.bam`(sample→路径) | 由 subworkflow 传入 `common/3_align_bam/<s>/<s>.fiberseq.fire.sorted.bam`;MAPQ<`min_mapq` 与 secondary 比对跳过,supplementary 保留 |
| 参考基因组 | `genome.fasta` + `genome.fai_index` | 提取阶段需按染色体读取序列判 CpG 上下文 |
| 基因 TSS 表(可选) | `genome.tss_bed` | 8 列 `genes_tss.bed`;缺失则跳过 genic 上下文分析 |
| TE 注释(可选) | `genome.repeat_bed` | canonical TE BED,第 8 列为 class_id;缺失则跳过 TE 上下文分析 |

### 输出(`{outdir}/fiberseq_analysis/mods_relationship/`)

| 文件 | 内容 |
|---|---|
| `summary/global_stats.tsv` | 全局计数:own-strand 观察数、5mC/5hmC 调用数、概率加权负荷、partner 链 5hmC |
| `summary/window_rates.tsv` | 每 `win` 窗口(默认 10 kb)× 每样本:计数、加权、单分子纤维统计 |
| `summary/context_stats_long.tsv` | 每染色体 × 每样本 × 上下文类(genic/TE)聚合(无注释时仅表头) |
| `summary/stats_summary.tsv` | 全部统计检验行(与图中星号一一对应);`holm_family`/`p_holm` 为按主张分族的 Holm step-down 校正后 p(透明列,星号仍按原始 p) |
| `data_manifest.tsv` + `data/<sample>/<sample>.<chrom>.{dyad,window}.npz` | 逐二联体计数与逐窗口单分子统计(可复用、可重画) |
| `conclusion_figures/fig1-fig6.<fmt>` | 六张结论图(过墨迹门) |

### 运行

单模块(run_module):
```bash
cd /data/16T/luosg/workflow/Omics
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py \
  --snakefile modules/fiberseq/mods_relationship/mods_relationship.smk \
  --config module_test/fiberseq_mods_relationship_mods_relationship/config.json \
  -o <outdir> --sdm apptainer
```
子流程(Fiberseq 工作流)里由 `run.py -w Fiberseq` 驱动;`Params.mods_relationship.groups`
为空时 node.py 从 meta 的单一 contrast 派生(对照组在前、实验组在后,该顺序定义差异方向),
派生不到则警告并跳过该分析。

本项目(猕猴卵巢,luanchao-21310 youth / luanchao-11236 aged)实际使用的 config:
```json
"mods_relationship": {
  "enabled": true, "groups": {"youth": ["luanchao-21310"], "aged": ["luanchao-11236"]},
  "threads": 8, "tau": 0.5, "min_mapq": 20, "win": 10000,
  "min_obs": 50, "min_fibers": 20, "formats": ["png", "pdf"], "dpi": 200,
  "force_rerun": false
}
```

### 参数表(config 旋钮 ↔ 引擎 CLI)

| config 键(Params.mods_relationship.*) | CLI | 默认 | 含义 |
|---|---|---|---|
| enabled | —(node.py 门) | true | 关闭则跳过该分析 |
| groups | `-g/--groups` | 派生 | 两组设计 `{label:[samples]}`,对照组在前 |
| threads | `-j/--threads` | 4 | 提取阶段 (样本,染色体) 并行 worker 数 |
| tau | `-a/--tau` | 0.5 | ML 概率的单通道调用阈值(独立作用于 m/h) |
| min_mapq | `-m/--min-mapq` | 20 | 比对 MAPQ 下限 |
| win | run `-w/--win`; fig `-w/--win` | 10000 | 窗口大小(bp),贯穿窗口层聚合与图面窗口标注;fig 只用它决定轴上写法,窗口本身由 run 的产物决定。改小窗口(如 1 kb)时 min_obs 要按每窗口观测数重估(1 kb 中位数约 253,min_obs=50 仍过 88% 窗口),min_fibers 因 read 跨多个窗口只小幅下降(1 kb 中位数 38/41 vs 10 kb 59/62) |
| min_obs | `-n/--min-obs` | 50 | 窗口进入窗口层分析的 own-strand 观察数下限 |
| min_fibers | run `-F` / fig `-b` | 20 | 单分子统计的窗口纤维数下限 |
| min_cond_fibers | fig `--min-cond-fibers` | 10 | fig6 条件概率面板的每组纤维数下限(条件组/补集各自);小窗口下补集组(P(5hmC≥1|5mC=0))窗口数急剧减少(33@10 kb → 1@1 kb),阈值调低也无法恢复可解释性 |
| formats | fig `-F/--format`(可重复) | [png] | 图件格式 |
| dpi | fig `-D/--dpi` | 200 | 图件 dpi |
| force_rerun | run `-x/--force-rerun` | false | 已有 npz 也重提 |

## 2. 核心口径:从 BAM 到图上的一个数

图轴标签 **"modified calls / own-strand observations"** 就是本节的
$\mathrm{rate}_{5mC}$ 或 $\mathrm{rate}_{5hmC}$(公式见第 6 步)。整条计算链六步:

1. **调用**:jasmine 把逐碱基修饰调用写进 BAM 的 MM/ML 标签——MM 条目给出修饰碱基在
   read 上的位置,ML 给出该调用的概率 $p = \mathrm{ML}/255$。`C+m` 是 5mC 通道,`C+h` 是 5hmC
   通道,均指分子**自身链**(own-strand)的胞嘧啶:MM 首字母 'C' 表示调用发生在 read
   自己的那个 C 上;'G' 开头(如 `G-h`)是对互补链胞嘧啶的读出(partner-strand),见 §5.2。
2. **定坐标**:每个调用经 CIGAR 块映射回参考坐标(§5.1)。
3. **归 CpG**:只有落在参考序列 CpG 二联体(CG)上的 own-strand 胞嘧啶进入分析,
   非 CpG 调用只做噪声审计。每个 own-strand 观察**同时携带两个独立通道的读数**
   p(5mC) 与 p(5hmC)——这是选它当唯一分母的原因:两通道分母相同,5mC/5hmC rate 才
   可直接比较;partner 调用只有 5hmC 通道、没有 5mC 通道,混入会让两率分母不同而失去
   可比性,故只进参考量 `n_h_part/sum_ph_part`。约 4% 的链上 CpG 胞嘧啶未被 MM 列出
   (无法区分"未修饰"与"未调用"),不计入任何分子分母。
4. **过阈成调用**:m、h 两通道各自独立与 `tau`(默认 0.5)比较,$p \ge \tau$ 记 1 次
   modified call;同一观察可在两通道各计一次(双调用率约 0.1%,modkit 惯例)。
5. **聚合**:逐二联体计数后,分别按全局 / `win` 窗口(默认 10 kb)/ 染色体 × 上下文求和,得每样本
   一套 `(n_obs, n_m, n_h, sum_pm, sum_ph)`;多样本组取组内均值。落
   `global_stats.tsv`、`window_rates.tsv`、`context_stats_long.tsv`。
6. **符号与成率**(图上 y 轴)。设 $i$ 遍历一个聚合单元内的 own-strand 观察:
$n_{\mathrm{obs}}$ = 观察数,$n_m$/$n_h$ = 过阈调用数,$S_m$/$S_h$ = 加权负荷
(表字段 `sum_pm`/`sum_ph`,即通道概率之和 $S_m = \sum_i p_m^{(i)}$、$S_h = \sum_i p_h^{(i)}$):

5mC rate(过阈 5mC 调用数 / own-strand 观察数):
$$\mathrm{rate}_{5mC} = \frac{n_m}{n_{\mathrm{obs}}}$$

5hmC rate(同上,5hmC 通道):
$$\mathrm{rate}_{5hmC} = \frac{n_h}{n_{\mathrm{obs}}}$$

加权 rate(概率直接求和,不受 tau 影响,组间比较首选):
$$\mathrm{rate}^{w}_{5mC} = \frac{S_m}{n_{\mathrm{obs}}},
\qquad \mathrm{rate}^{w}_{5hmC} = \frac{S_h}{n_{\mathrm{obs}}}$$

氧化分数(5hmC 占两种修饰概率总量的比例):
$$f_{\mathrm{ox}} = \frac{S_h}{S_m + S_h}$$

**单观察示例**:某 read 覆盖一个 CpG 二联体的正链胞嘧啶,MM 列出该位点,5mC 通道
ML=230($p=0.90$),5hmC 通道 ML=13($p=0.05$)——该观察计入 $n_{\mathrm{obs}}+1$;
5mC 过阈($n_m+1$),5hmC 不过阈($n_h+0$);加权负荷 $S_m+0.90$、$S_h+0.05$。
1 万个这样的观察中若 6 千个过 5mC 阈,该窗口 $\mathrm{rate}_{5mC} = 0.6$。

## 3. 图怎么读

- fig1:全局三量——5mC rate、5hmC rate、**氧化分数**(公式见 §2 第 6 步)。
- fig2:窗口 5mC rate 与 5hmC rate 的分箱关系(两组同轴),看 5hmC 是否富集于部分甲基化窗口。
- fig3:两组间的窗口层**变化**(每窗口 $\Delta$ = 实验组−对照组,两面板回答两个问题)。
  左图回答"变化是否协同":每个窗口(默认 10 kb)的 Δ5mC 对 Δ5hmC 散点,若失去 5mC 的窗口
  同时获得 5hmC(左上象限集中),提示 TET 氧化介导的去甲基化方向;象限计数给出
  5mC↓5hmC↑ / 5mC↑5hmC↓ / 同升 / 同降 四类窗口的构成,Spearman $\rho$ 为两 $\Delta$ 的协同强度。
  右图回答"变化发生在哪里":Δ5hmC 按对照组基线 5mC rate 分箱(均值±sem),若 5hmC
  增益集中在中等甲基化窗口,则与 fig2 的静态关系(部分甲基化区域是氧化中间体栖息地)
  在变化层面复现。
- fig4/fig5:5mC/5hmC rate 按 genic(promoter/gene_body/intergenic)与
  TE(SINE/LINE/LTR/DNA/nonTE)上下文的分布与组间差异(率的定义见 §2)。
- fig6:单分子共现——$P(\mathrm{5hmC}\ge 1 \mid \mathrm{5mC}\ge 1)$ = 同一窗口(默认 10 kb)内含过阈 5mC 调用的纤维中
  再含过阈 5hmC 调用的比例;$P(\mathrm{5hmC}\ge 1 \mid \mathrm{5mC}=0)$ 同理取无 5mC 调用的纤维;第三个面板为
  每纤维 5hmC 调用数(负荷)。
- 星号 = **染色体层面一致性**(paired Wilcoxon signed-rank,双侧,染色体级配对差 $D_c$ = 实验组−对照组,
  $n=22$ 条染色体,效应量=配对差中位数)。原假设 $H_0$:各染色体的 $D_c$ 独立同分布且**关于 0 对称**
  (任一染色体上实验组>对照组与<对照组的概率各 $1/2$,与差的大小无关);拒绝 $H_0$ 只买到
  "存在跨染色体一致的系统差及其方向"——不含差异大小($W=0$ 时 $p = 2/2^{22}$,与效应量无关)、
  不含差异来源(年龄/个体/批次/调用校准在 $n=1$ 时不可分离)、不可外推群体。
  不显著($p \ge 0.05$)的比较不画括号、不入结论,数值仍在 stats_summary.tsv。
  `p_holm` = 同一主张(5mC / 5hmC / 单分子)族内 Holm step-down(FWER)校正后 p,供核对多重性;
  星号当前仍按原始 p 画。$H_0$ 的推导链路见 §4。

## 4. 统计设计

### 4.1 检验设计的推导链(星号口径的由来,五步)

① 主张:两组(对照 vs 实验)5mC/5hmC 特征是否位移;
② 数据结构:每组 n=1 个体,每样本各 22 条染色体一套率值——reads/调用不是独立
生物学单元(同一文库名下的分子高度相关,以其为检验单元是伪重复),窗口间亦存在
染色质域级自相关(28 万窗口的名义自由度不可用),故唯一无伪重复的可交换配对
单元是染色体;
③ 检验对象由此定为 22 对染色体级配对差 $D_c$ = 实验组 − 对照组(第 c 条染色体),方法选
paired Wilcoxon signed-rank(双侧)而非配对 t:率差跨染色体偏态、须容忍个别
异常染色体,且其精确零分布只依赖 H0 下的对称性,不依赖正态;
④ H0 由此确定:各 D_c 独立同分布且关于 0 对称(操作化:"两样本逐染色体谱无
系统差");
⑤ 结论边界随之封顶:拒绝只买到跨染色体一致的系统差及方向(§3 星号条目),
个体/批次/年龄在 n=1 下不可分离,不外推群体;效应量由配对差中位数另报;
窗口层只做描述性关系(Spearman 进表、不配星号)。

### 4.2 执行细节

- 组间差异:每染色体一个配对值(多样本组取组内均值),paired Wilcoxon signed-rank,
  效应量=配对差中位数;窗口层关系:Spearman。差异方向一律 实验组−对照组。
- 多重性:同一主张被重复探测(5mC:global+context;5hmC:global+oxidation+context;单分子),
  stats_summary.tsv 的 `holm_family`/`p_holm` 按主张分族做 Holm step-down(FWER,对 p 值任意
  相关结构有效;族大小 m=族内有限 p 的 Wilcoxon 行数),Spearman 行不进族;校正列只作透明核对,
  不改变星号规则(星号按原始 p)。
- fig2 分箱:窗口按 5mC rate 20 箱,箱内均值±sem(箱内窗口数≥30 才出点)。
- 数值标签接近时纵向错位(≥0.07×top),显著括号只画 p<0.05 的对比,pad 与坐标范围成比例。

## 5. 实现细节

### 5.1 调用解析与坐标映射

jasmine 以 MM/ML 写出逐碱基调用:`C+m`=5mC(CpG dyad 级模型)、`C+h`=5hmC(链特异,
分子自身链)、`G-h`=5hmC(互补链,聚合酶动力学对 partner 胞嘧啶的读出)。每个调用经
CIGAR 块映射(`cigar_q2r_blocks`:M/=/X 块内 `ref = r_start + (q - q_start) + reference_start`,
插入/软剪切块只推进查询坐标)回参考坐标;I/D/N 块内的调用丢弃。

### 5.2 CpG 二联体归属与链判定

参考序列上 `ref[p]=='C' 且 ref[p+1]=='G'` 定义二联体 p:正链胞嘧啶在 p、负链胞嘧啶在 p+1。
调用落点在 C 且构成 CG → 归正链胞嘧啶;落在 G 且前一位是 C → 归 p 的负链胞嘧啶。
MM 条目首字母 'C' 表示分子自身胞嘧啶(own-strand),'G' 表示互补链胞嘧啶(partner-strand);
每个二联体胞嘧啶的 own-strand 分子同时提供 5mC 与 5hmC 两个通道,partner 只提供 5hmC 通道。
非 CpG 上下文的调用只做噪声审计计数(不入任何分析)。

### 5.3 状态判定与聚合

同一胞嘧啶上 $p(\mathrm{5mC}) = \mathrm{ML}/255$ 与 $p(\mathrm{5hmC}) = \mathrm{ML}/255$ 是**独立通道**(可同时 $\ge 0.5$,双调用率≈0.1%),
按 modkit 惯例独立过阈(§2 第 4 步)。分母 n_obs = own-strand 条目数(约 96% 的链上
CpG 胞嘧啶会被列出,未列出者无法与"未修饰"区分,不计入分母)。逐二联体计数落
`<chrom>.dyad.npz`;每窗口(默认 10 kb)按 (读段,窗口) 聚合单分子统计——同窗口内
有无 ≥1 个 m/h 调用、调用计数及其平方和(供方差计算),落 `<chrom>.window.npz`。
拆分比对(supplementary)不去重,call 计数按记录累计(约 1.4% 的分子会被重复计数,
两组同等影响)。

### 5.4 上下文注释

promoter = TSS±2 kb(genes_tss.bed;负链取 tss_end);gene body = min(tss,tes)..max(tss,tes)
去掉 promoter(promoter 优先);其余为 intergenic。TE 类别取 canonical TE BED 第 8 列 class_id('?'
后缀剥离,Unknown/Unspecified/Retroposon 归并 otherTE),类间优先级为
SINE>LTR>LINE>DNA>Satellite>RC>otherTE,先占先得,未被任何 TE 覆盖的二联体记 nonTE;
genic 与 TE 两套注释相互独立。区间先合并再做覆盖判定(`covered_mask`:排序起点 +
searchsorted,任意嵌套下正确)。

### 5.5 图面墨迹门(强制)

`assert_no_text_overlaps(fig)`:对每个文本元素(标题/轴标签/刻度/图例/标注)做
**开/关差分渲染**——全图布局不动,仅切换该文本自身可见性,两次渲染相减得该字形墨迹掩码;
两元素掩码相交=真重叠,掩码触画布边=越界,直接 raise 让规则失败,不出图。
不能用"隔离渲染"(隐藏其他元素后单独渲染):matplotlib 每次 draw 都按刻度标签实际宽度
重新定位轴标签,隐藏刻度后标签会挪进刻度区,制造出真实图中不存在的假重叠(本模块开发中
实测)。差分掩码还天然抵消抗锯齿尾巴与静态背景墨迹。

## 6. 局限与生物学意义

### 6.1 适用条件与局限

- 每组 n=1 个体时,所有星号只是染色体层面一致性,个体差异、年龄、测序批次不可分离,
  结论措辞用"样本间差异/特征位移",不写"通路激活",不外推群体效应。
- 5hmC 绝对水平依赖 jasmine 模型校准;跨项目比较需同版本调用。
- unlisted 胞嘧啶(~4%)与 partner 链的分母口径见 §2 第 3 步;5mC/5hmC 的绝对率以
  own-strand 观察为分母。

### 6.2 生物学意义

5hmC 是 TET(Ten-eleven translocation)家族逐步氧化 5mC 的第一个中间体
(Tahiliani et al., Science 2009;Kriaucionis & Heintz, Science 2009),
在发育与神经组织富集,被视为活跃去甲基化中间态的标志。5mC 与 5hmC 在窗口层的
弱反向关系、以及 5hmC 在中等甲基化窗口的富集,符合"部分甲基化区域是氧化中间体
主要栖息地"的图景;单分子上 5hmC 与 5mC 的共现(而非在无 5mC 分子上增加)对应
TET 作用于甲基化底物的生化顺序。本模块把上述关系操作化为可复算的表格与图件,
用于两组样本(如衰老 vs 年轻)的描述性比较;生物学结论须结合独立生物学重复与
外部证据链论证。

## 7. 参考文献

- PacificBiosciences/jasmine(Call select base modifications in HiFi reads;5mC CpG-dyad
  模型、5hmC 链特异两阶段模型): https://github.com/PacificBiosciences/jasmine
- SAM tags 规范 MM/ML(Base modification): https://samtools.github.io/hts-specs/SAMtags.pdf
- modkit(逐修饰独立阈值/独立分母惯例): https://github.com/nanoporetech/modkit
- Tahiliani et al. Science 2009(5mC 氧化为 5hmC);Kriaucionis & Heintz, Science 2009
  (5hmC 在脑内丰度)。
