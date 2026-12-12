# fiberseq/rnap — RNA 聚合酶足迹分类与转录耦联子模块

C 形态子模块(规则 `rnap_footprint`(单样本)+
`rnap_coupling`(群组)+ `rnap_result`)。
实现 Tullius et al., Mol Cell 2024 的计算层:按尺寸+位置规则把
保护区间分类为核小体 / PPP(暂停 Pol II)/ PIC / TF / 延伸 Pol II /
Pol III(tRNA、5S)足迹,给出启动子可及性与 +1 移位核小体判定,
±1 核小体 GMM 分割,并对 TSS 距离 <10kb 的基因对做同纤维共占据
耦联检验。足迹调用本身:论文自建 FiberHMM(hmmlearn),本模块
消费 fibertools MSP 通道的「跨度−MSP」保护区间。已接入 Fiberseq.smk
(群组规则 `Fiberseq_rnap_footprint`/`Fiberseq_rnap_coupling`/
`Fiberseq_rnap_result`)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `{indir}/{sample_id}/{sample_id}.msp.bed.gz` | 逐纤维 MSP BED12 |
| `Params.fiberseq_rnap.genes_bed` | subworkflow 注入(来源 genome.references.<版本>.genes_bed 或自动生成的 genes_tss.bed);基因 BED:chrom, tss_start, tss_end, gene, score, strand[, tes_start, tes_end](col7/8 给出基因体才启用延伸 Pol II 规则) |
| `Params.fiberseq_rnap.pro_peaks` | 可选,PRO-seq 峰 BED(PPP 判定) |
| `Params.fiberseq_rnap.cage_peaks` | 可选,CAGE 峰 BED(PIC 判定) |
| `Params.fiberseq_rnap.tf_peaks` | 可选,TF ChIP summit BED(col4=TF 名) |
| `Params.fiberseq_rnap.trna_bed` | 可选,tRNA/5S BED(col4=基因名) |
| `Params.fiberseq_rnap.tads_bed` | 可选,TAD BED(coupling 分层) |

注:项目 config 键为 `Params.rnap.*`,subworkflow 映射为模块的 `Params.fiberseq_rnap`。
注:基因 BED 由 `genome.references.<版本>.genes_bed` 提供(subworkflow 注入模块的
`Params.fiberseq_rnap.genes_bed`);该值无效(缺失/文件不存在)时自动生成——
`Fiberseq_genome_genes_bed` 规则(modules/genome)从该版本 GTF 产出
`{outdir}/genome/genes_tss.bed` 并作为输入;两者都没有时 node.py 告警跳过、
Fiberseq.smk 不注册规则。

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.rnap_footprints.tsv   # 逐足迹分类
{outdir}/{sample_id}/{sample_id}.rnap_gene_reads.tsv   # 逐读×基因特征位
{outdir}/{sample_id}/{sample_id}.rnap_nuc_gmm.tsv      # ±1 核小体 GMM
{outdir}/{sample_id}/{sample_id}.rnap_summary.tsv      # 汇总计数
{outdir}/coupling/rnap_pair_coupling.<feature>.tsv     # 基因对耦联
{outdir}/coupling/rnap_binned_or.<feature>.tsv         # 距离分箱 OR
{outdir}/coupling/rnap_coupling.<feature>.<fmt>        # 分箱 OR 图
```

`rnap_gene_reads.tsv` 列:`sample gene fiber promoter_accessible ppp
pic n_tf n_pol2_elongating n_pol3 shifted_plus1`;
`rnap_pair_coupling` 列:`gene_i gene_j chrom tss_distance within_tad
n_reads_both_promoters n_both n_only_i n_only_j n_neither odds_ratio
p_value q_bh significantly_coordinated`。

### 1.3 参数(`Params.fiberseq_rnap.*`)

`rnap_footprint` 子段(全部对应论文 STAR Methods 阈值):

| 参数 | CLI | 默认 | 论文值 |
|---|---|---|---|
| `nuc_min_len` | `--nuc-min-len` | 90 | 核小体 >90bp |
| `ppp_lo`/`ppp_hi` | `--ppp-lo/--ppp-hi` | 40/60 | PPP 40–60bp |
| `ppp_pos` | `--ppp-pos` | 100 | PRO 峰在 TSS +0..+100 |
| `pic_lo`/`pic_hi` | `--pic-lo/--pic-hi` | 60/80 | PIC 60–80bp |
| `cage_pos` | `--cage-pos` | 50 | CAGE 峰在 TSS ±50 |
| `peak_mid_frac` | `--peak-mid-frac` | 0.70 | 峰须覆盖足迹中部 70% |
| `tf_lo`/`tf_hi` | `--tf-lo/--tf-hi` | 20/60 | TF 20–60bp |
| `elong_lo`/`elong_hi` | `--elong-lo/--elong-hi` | 40/60 | 延伸 Pol II 40–60bp |
| `elong_tss_excl` | `--elong-tss-excl` | 300 | 距任一 TSS >300bp |
| `pol3_lo`/`pol3_max` | `--pol3-lo/--pol3-max` | 30/140 | tRNA 30–140bp |
| `pol3_up_lo`/`pol3_up_hi` | `--pol3-up-lo/--pol3-up-hi` | 45/55 | 足迹起点在 tRNA TSS 上游 45–55bp |
| `fiveS_max` | `--fiveS-max` | 160 | 5S 上限 |
| `promoter_acc` | `--promoter-acc` | 10 | 启动子可及 = TSS±10 无核小体 |
| `shifted_lo`/`shifted_hi` | `--shifted-lo/--shifted-hi` | 70/150 | +1 移位起点 |
| `gmm_components`/`gmm_min_reads`/`gmm_seeds` | `--gmm-*` | 2/100/50 | GMM 状态数/门槛/平衡抽样次数 |
| `flank_tss` | `--flank-tss` | 400 | 扫窗 |

`rnap_coupling` 子段:`feature`(ppp/pic/pol3/
shifted_plus1/accessible)、`max_distance` 10000、`n_bins` 8、
`n_boot` 1000、`seed` 0、`formats`、`dpi`。

直接调用示例:

```bash
python modules/fiberseq/rnap/bin/rnap_footprint.py \
  -s common/4_elements/S1/S1.msp.bed.gz -g genes.bed \
  --pro-peaks pro.bed --cage-peaks cage.bed -o out/ --sample S1
python modules/fiberseq/rnap/bin/rnap_coupling.py \
  -r out/S1.rnap_gene_reads.tsv -g genes.bed -F ppp -o out/coupling/
```

## 2. 结果解读(怎么读)

- **rnap_summary**:ppp/pic 读数与启动子可及读数是全局活性量;
  triptolide 类扰动下 PPP 占据下降而 PIC 不变,即可复现论文 Fig.1e
  的判读。
- **rnap_nuc_gmm**:PPP+ 与 PPP− 两组各自 ±1 核小体位置的 GMM
  分量均值±95% 区间;两组 +1 位置差即「暂停重塑下游核小体」
  (论文 Fig.2d);shifted_plus1 读数比例升高 = +1 移位证据。
- **coupling 图**:分箱 OR 随 TSS 距离衰减,<1kb 最强;OR > 1 =
  同一纤维上两基因的 feature 共占据超过独立期望(论文 Fig.4b:
  ≤7.5kb 显著)。within_tad 列对照同/跨 TAD 的差异。
- **per-locus**:`significantly_coordinated = yes`(OR>1 且 p<0.05,
  论文判据,论文未做多重校正;q_bh 列仅作参考)。

## 3. 算法原理(怎么算)

1. **足迹图谱**:纤维跨度 − MSP 并集 = 保护区间(20–400bp)。
2. **分类级联**(优先级:尺寸超限→核小体;PPP;PIC;TF;延伸;
   未知):PPP = 40–60bp 且某 PRO 峰中点落于链方向 [TSS, TSS+100]
   且峰覆盖足迹中部 70%;PIC = 60–80bp 且 CAGE 峰在 TSS±50 且覆盖
   中部 70%;TF = 20–60bp 与 ChIP summit 重叠(以 TF 名标注);
   延伸 Pol II = 40–60bp 且在基因体内(链方向 TSS+300 至 TES)且
   距任一 TSS >300bp;Pol III = 30–140bp(5S 上限 160)起点在
   tRNA TSS 上游 45–55bp。
3. **启动子可及**:该读在 TSS±promoter_acc 内无核小体足迹。
4. **GMM**:每个基因把可及启动子读按 PPP 有/无分组,抽到小组
   规模(平衡抽样,`gmm_seeds` 次重复累计);±1 距离 = 最近上下游
   核小体边界到 TSS 的链方向距离;sklearn GaussianMixture 拟合,
   分量均值 ± 1.96σ 报 95% 区间(论文用 GMM+bootstrap CI)。
5. **耦联**:基因对(TSS<max_distance);读 = 同时出现在两基因
   行集且两启动子均「可及」的纤维;2×2 列联
   [[both, only_i], [only_j, neither]] → Fisher OR;距离分箱按
   「每箱 simultaneous 数量大致相等」(分位数装箱);每箱 bootstrap
   (`n_boot`,论文 10000×)出 95% CI;TAD 分层给出层内/层外 OR。

与论文的偏差:论文的 FiberHMM 由 fibertools MSP 通道替代;±11bp
移位增强等属于 ChAI-Net(见 chainet 模块);论文的 50 seeds 平衡
抽样在 GMM 池化累计中体现;无多重校正(与论文一致)。

生物学意义:RNA 聚合酶的启动子占据与染色质组织直接相连——暂停
Pol II 重塑下游 +1 核小体,启动子可及性反映转录起始状态;同纤维
耦联检验读出相邻基因的转录机器是否在单条染色质纤维上协同占据,
是 cis 层面转录协调的直接读数。样本间对比可观察处理/衰老对聚合酶
占据格局与染色质结构的影响。

## 4. 参考文献

1. Tullius TW, Isaac RS, Dubocanin D, et al. RNA polymerases reshape
   chromatin architecture and couple transcription on individual
   fibers. Molecular Cell 84:3209–3222, 2024.
   DOI: 10.1016/j.molcel.2024.08.013(数据 GSE249742;FiberHMM
   10.5281/zenodo.13259799)
2. 家族输入契约:见 `modules/fiberseq/README.md`
