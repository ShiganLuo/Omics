# vep 模块

Ensembl VEP 独立注释能力模块:把一个 VCF 注释为带 VEP CSQ 的 VCF 或
VEP tab 表,供 burden、variantmap、ProteinConsequence、sv 等下游按文件
接口消费。离线 cache 缺失(或缺少对应 assembly 的版本目录)时自动用
`vep_install -a cf` 下载;自定义基因组可走 VEP `--gtf`/`--fasta` 模式绕过 cache。

## 输入输出与参数

### 输入

| 输入 | 来源 | 说明 |
| --- | --- | --- |
| `unit_vcf_dict` | config | unit ID → 输入 VCF(样本 VCF 或比较特异 SV VCF) |

### 输出

```
{outdir}/{unit}/{unit}.vep.vcf    # VEP 注释 VCF(--fmt vcf)
{outdir}/{unit}/{unit}.vep.tab    # VEP 注释表(--fmt tab)
```

### 参数

| config 键 | 默认 | 说明 |
| --- | --- | --- |
| `Params.vep.vep_cache` | `/data/16T/Database/.vep` | VEP cache 根目录 |
| `Params.vep.species` | `mus_musculus` | VEP 物种名(GENOME_VEP_SPECIES 映射:GRCh38→homo_sapiens、GRCm39→mus_musculus、Mmul_10→macaca_mulatta) |
| `Params.vep.assembly` | `GRCm39` | VEP assembly 名 |
| `Params.vep.custom_gtf` | null | 自定义基因组 GTF/GFF(bgzip+tabix);设置后走 `--gtf` 模式,绕过 Ensembl cache |
| `Params.vep.custom_fasta` | null | 与 custom_gtf 配套的 FASTA |
| `Params.vep.formats` | `["vcf"]` | `vep_result` 汇总的格式列表(vcf/tab) |

无 VEP 资源时(无 species/assembly 且无 custom_gtf/custom_fasta)模块不报错:
解析期给出 warning 并停用注释(不构建 unit 目标),node.py 同步跳过注册
`Params.vep.unit_vcf_dict` 与 VEP 相关输出(vep.tab、sv_go_kegg、sv_oncoprint 等)。

## 算法原理与能力

模块把「VCF → VEP 注释」做成单个原子步骤:

- **cache 模式**(默认):调用 `vep --cache --dir_cache <vep_cache> --species <species>
  --assembly <assembly> --format vcf --{vcf|tab} --force_overwrite --everything
  --pick --per_gene --offline`。运行前检查 `<vep_cache>/<species>/` 下是否存在
  `*_<assembly>` 版本目录;缺失时调用 `vep_install -a cf -s <species> -y <assembly>
  -c <vep_cache>` 自动下载,装完仍缺则报明确错误。
- **custom GTF 模式**:设置 `custom_gtf` 和 `custom_fasta` 后改用
  `vep --gtf <gtf> --fasta <fasta> --format vcf --{vcf|tab} --force_overwrite
  --everything --pick --per_gene`,完全不依赖 Ensembl cache,适用于 T2T 等
  无 Ensembl cache 的自定义组装。
- 输出格式由输出文件名后缀 `{fmt}` 决定:`vcf` 或 `tab`。

## 配置键

| 键 | 含义 |
| --- | --- |
| `unit_vcf_dict` | `{unit_id: VCF}`;unit_id 即输出目录名 |
| `outdir` / `logdir` / `logdir_combine` | 模块输出/日志目录 |
| `Params.vep.*` | 见上表 |
| `env.vep` | vep 规则的容器镜像(需含 `vep`/`vep_install`) |

## 独立 CLI

```bash
python modules/vep/bin/vep.py -i in.vcf -o out.vep.vcf -f vcf \
    -c /data/16T/Database/.vep -s mus_musculus -y GRCm39 -w
python modules/vep/bin/vep.py -i sv.vcf -o sv.vep.tab -f tab \
    --custom-gtf genome.sorted.gtf.gz --custom-fasta genome.fa -w
```

## 环境

Conda 环境 `vep.yaml`(`ensembl-vep>=110`);SIF 可复用现有含 ensembl-vep 116.3
的镜像(经 `env.vep` 显式映射,如 `/data/16T/Database/env/burden/burden.sif`)。
