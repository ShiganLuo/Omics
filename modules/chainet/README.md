# chainet — ChAI-Net 染色质共可及调控码模块

顶层模块(布局 B:规则 `chainet_data` + `chainet_train` +
`chainet_predict` + `chainet_perturb` + `chainet_result`)。
实现 Lee et al., bioRxiv 2026 的 ChAI-Net:Akita 架构改造的
CNN,从 2,048bp 序列预测 128×128 共可及矩阵(16bp bin),配套
平均可及性基线模型、观测共可及分数与 in silico motif 扰动。
输入为 fibertools MSP 通道(bin 级可及性为通道等价量)+ 参考序列。
依赖 pytorch:引擎在 scanpy 栈 SIF 内验证(已探明
/data/16T/Database/env/scanpy/scanpy.sif 含 torch);接线时在
workflow config 的 `env` 段显式映射 `"chainet": scanpy.sif`。
当前未接入任何 subworkflow。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `inputs.chainet.msp` | {sample: MSP BED12 路径} 字典(多样本合并纤维池) |
| `genome.fasta` | 参考序列(须有 .fai;`samtools faidx`) |
| `Params.chainet.windows_bed` | 训练窗口 BED(2048bp 窗,步长自定;不足 8 纤维跨满全窗的窗自动跳过) |
| `Params.chainet.chainet_perturb.motif_fasta` / `.backgrounds` | 扰动规则用:motif 共识 FASTA + GC 匹配背景窗 FASTA |

### 1.2 输出

```
<outdir>/chainet.train.npz / .val.npz / .test.npz   # 每折数据(X_seq, Y_obs, Y_track, n_fibers, meta)
<outdir>/chainet.summary.tsv                        # 各折保留/跳过窗数
<outdir>/chainet_best.pt / chainet_baseline_best.pt # 检查点
<outdir>/chainet_history.tsv / chainet_metrics.json # 训练曲线与指标
<outdir>/chainet_window_scores.test.tsv             # 每窗 MSE/r/共可及分数
<outdir>/chainet_perturbation.tsv                   # 插入/消融/翻转效应(1−r)
```

折划分按染色体 md5 哈希确定性 80/10/10(论文的 virtual contigs)。

### 1.3 参数(`Params.chainet.*`)

| 子段.参数 | CLI | 默认 | 论文值 |
|---|---|---|---|
| `chainet_data.seq_len` | `--seq-len` | 2048 | 2048 |
| `chainet_data.bin_size` | `--bin-size` | 16 | 16 |
| `chainet_data.bin_cov_min` | `--bin-cov-min` | 0.5 | bin 可及判据(通道适配) |
| `chainet_data.min_fibers` | `--min-fibers` | 8 | ≥8 纤维跨满全窗 |
| `chainet_train.lr` | `--lr` | 0.0065 | 0.0065(论文最优) |
| `chainet_train.batch_size` | `--batch-size` | 16 | 16 |
| `chainet_train.epochs` | `--epochs` | 60 | ~60 |
| `chainet_train.patience` | `--patience` | 12 | 早停 12 epoch |
| `chainet_train.shift_bins` | `--shift-bins` | 1 | 移位增强(论文 ±11bp) |
| `chainet_train.seed` | `--seed` | 8 | 8 |
| `chainet_predict.fold` | `--fold` | test | 评分折 |
| `chainet_perturb.insert_offset` | `--insert-offset` | 1024 | 插入位置 |

直接调用示例:

```bash
python modules/chainet/bin/chainet_data.py -s C1=C1.msp.bed.gz \
  -f mm10.fa -w windows.bed -o out/chainet
python modules/chainet/bin/chainet_train.py -d out/chainet/chainet \
  -o out/train --epochs 60 --with-baseline
python modules/chainet/bin/chainet_predict.py windows \
  -d out/chainet/chainet -c out/train/chainet_best.pt -o out/pred
python modules/chainet/bin/chainet_predict.py perturb \
  -c out/train/chainet_best.pt -b backgrounds.fa -m motifs.fa -o out/pred
```

## 2. 结果解读(怎么读)

- **chainet_metrics.json**:test MSE 与 Pearson r(论文报 0.0079 /
  0.46;按调控元件分层时高共可及窗 median r > 0.8)。基线模型的
  val_mse 对照:共可及头显著优于平均可及头 =「协同信息」存在的
  证据(论文 Fig.2–3 的核心论证)。
- **window_scores**:observed_score 高且 predicted_score 也高的窗
  = 强远端共可及区(观测分:去对角 ±2 bin、8×8 滑窗均值的最大值)。
- **perturbation 表**:effect_1_minus_r 大 = 该 motif 的插入/消融
  改变预测图(论文用 1−r 作效应量;翻转 motif 方向的效应 = 朝向
  依赖性证据)。

## 3. 算法原理(怎么算)

1. **共可及矩阵**:窗内每 16bp bin,在跨满全窗的纤维上二值可及
   (bin 被 MSP 覆盖 ≥ bin_cov_min);O[i,j] = 两 bin 同时可及的
   纤维比例(128×128 对称)。论文为逐碱基 HMM>0.5 二值化,本实现
   以 bin 级 MSP 覆盖为等价量。
2. **归一化防泄漏**:target = O − 该折全部窗的逐 bin 均值(期望
   矩阵),train/val/test 各自独立计算(论文原文规则);基线
   target(平均可及 track)不归一化。
3. **模型**:trunk = 1D 卷积塔(4→64ch,k17s2 + 3×(k9s2) + k9s1,
   2048→128);head = 位置对特征(f_i+f_j、|f_i−f_j| 广播成
   2×32ch 的 128×128 张量)→ 3 个膨胀残差 2D 卷积块(dil
   1/2/4)→ 1×1 conv → 对称化 (Y+Yᵀ)/2;MSE 取上三角。基线
   = 同 trunk + 1D head 出 128 track。
4. **训练**:SGD momentum 0.9、lr 0.0065、batch 16、≤60 epoch、
   val MSE 早停(patience 12)、保最优检查点;增强 = 反向互补
   (target 行列同步翻转)+ 随机 1 bin 移位(零填充;论文 ±11bp
   为亚 bin 移位,取整为 1 bin)。
5. **观测共可及分数**:|i−j|≤2 的格子置零 → 8×8 滑窗均值 → 取
   最大值(论文原文定义)。
6. **扰动**:向背景窗的 insert_offset 处插入 motif(或以 N 消融
   /反向互补翻转),预测前后两张图的上三角 Pearson r,效应 =
   1−r(论文的 1−r 效应量)。

与论文的偏差:DeepLIFT/TF-MoDISco-lite/Fi-NeMo/TOMTOM 解释链与
BiasAway GC 匹配背景生成不在本模块(解释工具链独立、背景由用户
提供);±11bp 移位取整为 ±1 bin;模型为论文架构的忠实轻量重实现
(非逐参数复刻,参数量运行时打印)。

## 4. 参考文献

1. Lee J, Zhang K, Shurberg E, Ramani V, Pollard KS. ChAI-Net learns
   a regulatory code for chromatin co-accessibility. bioRxiv, 2026.
   DOI: 10.64898/2026.10.29.762938(代码 github.com/jlee-86/ChAI-Net;
   数据 GEO GSE245558)
2. Fudenberg G, Imakaev M, Lajoie BR, et al. Prediction of
   chromatin architecture from sequence(Akita 架构出处)
3. fibertools 通道语义:`modules/fiberseq/README.md`
