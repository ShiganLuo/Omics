# ProteinConsequence — 截短型体细胞变异的阅读框与结构后果

对 `variantmap` 程序基因后果表中的**截短型事件**（`nonsense` / `stop_gained` 与
经典剪接位点 `splice_acceptor_variant` / `splice_donor_variant`）给出两类后果：
转录本/阅读框层面（外显子、终止位置、NMD、跳读肽链）与蛋白结构层面
（AlphaFold 模型上保留/缺失区段）。产出论文 3.2 节「图 13」对应的两张图与
逐事件明细表。引擎为本模块自研脚本 `bin/proteinconsequence.py`
（`analyze` 仅标准库；`figures` 需 matplotlib，结构面板需 pymol / AlphaFold 模型）。

## 规则链

```
proteinconsequence_analyze   逐事件后果表(外显子/终止位置/NMD/跳读肽链)
        │
proteinconsequence_figures   密码子级阅读框图 + AlphaFold 结构后果图
        │
proteinconsequence_result    聚合全部产出
```

## 输入文件

| 文件 | 来源 | 说明 |
|---|---|---|
| `program_variant` | `variantmap` 模块输出 `variantmap_program_variant.tsv` | 程序基因的体细胞 SNV 后果表；本模块从中挑截短型事件 |
| `sample_vep_vcf_dict` | burden 模块 `<sample>.vep.vcf`（node.py 自动派生） | 取 CSQ 的转录本、`Protein_position`、`HGVSc`/`HGVSp`、`SWISSPROT` |
| `gtf` | genome 参考 `gtf`（GENCODE basic，含 CDS） | 外显子/编码区结构，蛋白长度 = CDS 长度 / 3 |
| `genome.fasta` + `.fai` | genome 参考 `fasta` | 重建跳读转录本序列并翻译 |
| `structures_dir`（可选） | AlphaFold 模型目录，文件名 `<GENE>.pdb` | 配置则画结构后果图；留空跳过该图 |

## 输出（`{outdir}/` 下）

```
variant_consequence_detail.tsv          逐事件后果表(列定义见下表)
variant_readingframe_consequence.png    剪接事件的密码子级阅读框图
structure_<GENE>.png                    每个截短基因一张(需 structures_dir):左=野生型模型(灰=保留、
                                        半透明红=缺失/移码改变),右=变化后产物模型(仅保留段,青色);
                                        移码另注新 C 端氨基酸序列
structure_figures.tsv                   结构图清单(gene / file / label / cutoff_aa / protein_aa /
                                        sequence_change / variants),作为 figures 规则该图的声明输出
proteinconsequence_analyze.sh           回执副本
proteinconsequence_figures.sh           回执副本
```

`variant_consequence_detail.tsv` 列定义：

| 列 | 含义 |
|---|---|
| `sample` / `gene` / `variant` / `consequence` / `display_class` | 事件标识（来自 program_variant 表） |
| `transcript` | 所用转录本：VEP CSQ 的 canonical/MANE 转录本在 GENCODE 中按基础 ID 匹配；缺失时取该基因 `Ensembl_canonical`，再退化为最长 CDS 转录本 |
| `protein_aa` | 野生型蛋白长度（GENCODE CDS 长度 / 3，CDS 不含终止密码子） |
| `exon_total` / `affected_exon` | 外显子总数 / 受累外显子序号（5'→3'） |
| `protein_pos` | `stop_gained` 的终止密码子位置（VEP `Protein_position`） |
| `retained_frac` | `protein_pos / protein_aa` |
| `jul_dist_bp` | 终止密码子到末次外显子-外显子连接的碱基数（转录方向） |
| `nmd` | 间距 > 55 nt 记 `prone`，末次外显子或 ≤ 55 nt 记 `escape` |
| `affected_exon_len` | 剪接变异受累外显子长度（bp） |
| `frame` | 外显子跳读假设下：长度能否被 3 整除（`in-frame` / `frameshift`） |
| `skip_peptide_aa` / `skip_stop_aa` | 跳读转录本（基因组序列按外显子重建、从 CDS 起点翻译）肽链长度 / 首个终止密码子的 0-based 密码子序号 |
| `skip_shared_aa` | 跳读肽链与野生型一致的 N 端残基数 |
| `skip_alt_peptide` | 移码时跳读肽链与野生型不同的 C 端序列（1 aa 字母串；in-frame 为空） |
| `cds_hgvsc` / `hgvsp` | VEP HGVSc / HGVSp |
| `exon_codon_start` / `exon_codon_end` | 受累外显子覆盖的密码子范围（1-based） |
| `hu_protein` | VEP `SWISSPROT`/`TREMBL` 的 UniProt 登录号（去掉版本） |

## 参数（`Params.ProteinConsequence`）

| 参数 | 默认 | 说明 |
|---|---|---|
| `enabled` | `true` | 节点注册开关（node.py 消费） |
| `program_variant` | 自动（`variantmap` 的 `variantmap_program_variant.tsv`） | 输入后果表路径 |
| `structures_dir` | 空 | AlphaFold 模型目录（`<GENE>.pdb`）；留空不画结构图 |
| `dpi` | `300` | 图像分辨率 |

## 判读口径与局限

- 剪接后果按**外显子跳读**假设预测（基因组序列重建转录本并翻译）；真实产物还可能是
  内含子保留或隐蔽剪接位点激活，需 RT-PCR / 测序验证。
- `nmd` 只是 50–55 nt 序列规则，不等于已测定的 NMD 降解。
- 结构面板的灰/红区分表示「终止前保留 / 终止后缺失（移码为被替换的 C 端）」，
  不是折叠被破坏的实验证据；AlphaFold 模型中卷曲螺旋/无序段置信度低（尤其
  Cep131、Cep250），无模型的长蛋白（>3000 aa，如 Herc2、Ranbp2）不出面板。
- 每个蛋白右图「产物模型」是把野生型模型截到 1..cutoff 的保留段，不是重新预测的
  突变体结构；移码产生的新 C 端没有结构模型，只在图注与 `structure_figures.tsv`
  给出其氨基酸序列。
- `display_class=splice` 表类含大量 `splice_region` 弱注释；本模块只取经典
  `splice_acceptor_variant` / `splice_donor_variant`（±1/±2 位点）。

## 直接调用示例

```bash
python3 bin/proteinconsequence.py analyze \
  --program-variant variantmap_program_variant.tsv \
  --vcf-map proteinconsequence_vcf_map.tsv \
  --gtf GRCm39.gtf --fasta GRCm39.fa --outdir out

python3 bin/proteinconsequence.py figures \
  --detail out/variant_consequence_detail.tsv \
  --gtf GRCm39.gtf --fasta GRCm39.fa \
  --structures-dir /data/16T/Database/Reference/mouse/AlphaFold \
  --outdir out
```
