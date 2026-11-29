# 临时空间清理与并发安全改造方案

[← 返回 README](../README.md)

**一句话**:临时写入的 run 归属目前只在命名上做到(且没做到全覆盖),清理上没做到——本方案把两者统一到 run 命名空间,清理只删自己名下的目录,共享路径不再整目录扫。

**状态**:已实施(2026-11-29 落地,全部待确认问题按推荐执行)。验证:28 项清理语义/护栏单测全过(含跨 run 隔离与篡改 raw.json 拒删)、`run.py -w all --test` 18/18、Mutation `--test shell` 回执核对 `--tmp-dir`/`--TMP_DIR` 落在命名空间。实施中发现并修复两处:护栏缺 `tmp_root="/"` 拒绝项(单测抓出);gatk_somatic 改读派生值后被 Mutation.smk 的 Params 转发裁剪静默丢掉 `--tmp-dir`,规则侧改为 `派生值 or tmp_dir_root()` 兜底(gatk_prepare 既有形态)。

**二次收口(2026-11-29,用户拍板)**:遗留共享目录(`/tmp/star_align` 等)当日清退、共享目录扫描代码一并移除(`--clean-temp` 保留 per-run 旧布局清理,覆盖在途旧 run);gatk 全家 22 处 `tmp-dir` 读取补 `or tmp_dir_root()` 兜底;raw.json 的 `tmp_dir` 转发补进 40 个消费方模块配置字典(10 个 subworkflow,含 star 多实例、DR 的 `rna_` 前缀模块、deepvariant)。终验:`run.py -w all --test` 18/18,RNAseq/DR/Mutation `--test shell` 回执中 STAR `--outTmpDir`、GATK `--tmp-dir`/`--TMP_DIR` 全部落在命名空间,零字面 `/tmp`。

---

## 1. 现状(代码事实)

临时空间机制是资源平衡设计 §9(docs/resource-balancing-proposal.md §9,2026-11-27/28 落地)的组成部分,写入与清理两侧各有单点入口,但两侧对"归属"的理解不一致:写入侧按 job 命名,清理侧按共享目录名收。

### 1.1 写入侧

- 中央解析:node.py `_init_raw_json`(node.py:858-874)把 `tmp_dir`(用户显式配置值,缺省 `/tmp`)写进 raw.json,并预建 `<tmp_dir>/gatk`;`_GATK_TMP_RULES`(node.py:840-848)给每个 GATK 规则派生 `Params.gatk.<rule>.tmp-dir = <tmp_dir>/gatk`,显式 per-rule 值优先。
- 规则侧统一分配:common.smk 的 `tmp_dir_root()`(common.smk:119-125)与 `job_tmp_dir()`(common.smk:127-138)。`job_tmp_dir` 把绝对路径打平成目录名生成 `<tmp>/<subdir>/<flat>`,flat 含完整 outdir 路径,跨 run 不撞名。STAR 的 outTmpDir 走它(star.smk:41、203;polygenomes star.smk:53、230)——这是 2026-11-28 修过的坑:按 `{sample_id}` 命名的共享路径在同一样本多实例间互踩(设计 §9 行 396 记录了该修正)。
- 容器可见性:run.py `_merge_singularity_args`(run.py:480-485)绑定 `tmp_dir` 自身加 `tmp_dir:/tmp`(显式模式),或 `/tmp`(默认模式),规则写的绝对路径容器内同名可见。
- 没走统一分配的写入点:
  - samtools sort 前缀 `tmp_dir_root() + "/bam_sort/{sample_id}"`(samtools/sort/samtools_sort.smk:32,polygenomes 同款)——不含 run 或 job 唯一性,是 STAR 修掉的同款问题在 samtools 侧的漏网;
  - gatk_somatic 的 Mutect2/filterMutectCalls 直接用顶层 `tmp_dir` 当 `--tmp-dir`(gatk_somatic.smk:69、225),不消费 node.py 给它们派生的 `Params.gatk.<rule>.tmp-dir`——两个规则在 `_GATK_TMP_RULES` 名单里,派生值形同虚设,与设计 §9 行 452 的"统一派生 `<tmp_dir>/gatk`"不符;
  - deepvariant/fibertools `export TMPDIR=<tmp 根>`(deepvariant.smk:11、80;fibertools_analysis.smk:146、183、306),工具按 TMPDIR 惯例写字面意义的"随便什么临时文件",落在 tmp 根、四个子目录之外。

### 1.2 清理侧(run.py)

- `clean_run_temp`(run.py:1082-1134):显式 tmp_dir 模式整体清空该目录;默认 /tmp 模式只清四个固定名共享子目录 `/tmp/{star_align,star_index,bam_sort,gatk}`、遗留 `<outdir>/tmp` 和 `/tmp/star_index_*` 前缀目录(`_run_tmp_paths` run.py:1032-1056,含 `realpath != "/tmp"` 护栏)。
- 触发点:全部 workflow 成功后自动清(run.py:1554-1556);手动 `--clean-temp`(run.py:313-314、1649-1653),附带删输出根下 `.cache/.config/.keras/.parallel/.RepeatMaskerCache` 与 `.local`(tidk 库除外;run.py:1010-1011、1110-1133)。
- 启动时 `report_temp_residue` 报残留(run.py:1222);落 tmp 前 `_check_tmp_free_space` 只告警不拦截(run.py:146-157,阈值 50 GB,仅 workflow 启动时查一次)——这是 §9 明示的取舍(tmp 盘满走 `--restart-times` 重试)。
- run_module.py 不在这套机制里:`_merge_singularity_args` 调用不传 tmp_dir(run_module.py:597-599),无空间检查、无清理入口。

## 2. 问题清单

| # | 问题 | 证据 | 后果 | 严重度 |
|---|---|---|---|---|
| P1 | 默认 /tmp 模式清理对象是全局固定名共享子目录,整目录清空不看归属 | run.py:1032-1056、1097-1107 | 两个 run.py 进程并发时(不同项目,或 run.py + run_module.py),先结束的成功 run 删掉后一个正在写的临时文件,STAR 报 `could not make temporary directory` 或排序临时文件丢失 | 高 |
| P2 | samtools sort 前缀 `/tmp/bam_sort/{sample_id}` 无唯一性 | samtools/sort/samtools_sort.smk:32 | 同名样本的并发排序共用 `prefix.NNNN.bam` 互相覆盖;同 run 内多实例同撞(即 STAR 2026-11-28 修掉的场景) | 高 |
| P3 | 部分临时写入落在 tmp 根,不在清理口径内 | deepvariant.smk:80、fibertools_analysis.smk:183/306(TMPDIR=根);gatk_somatic.smk:69/225(绕过派生值) | 残留永不被清、不被报告;失败后持续占盘 | 中 |
| P4 | 显式 tmp_dir 整体清空,仅挡了 `realpath == "/tmp"` | run.py:1086-1087、1040 | tmp_dir 配成共享 scratch 时,任一 run 成功即删光其他人文件;raw.json 丢失时 `_run_tmp_dir` 回退共享目录扫描,把别人的当自己的清(run.py:1021-1028) | 中 |
| P5 | 空间检查只告警、仅启动时一次 | run.py:146-157 | 长跑中途 tmp 盘(根分区,与系统共用)被并发 STAR(单 job ~17 GB)写满无预警,波及整机;当前用量低,近期没事 | 低 |
| P6 | 失败/中断的 run 不自动清残留 | run.py:1554 | 反复失败持续占盘,靠下次启动提示或手动 `--clean-temp` | 低 |
| P7 | run_module.py 与 run.py 临时行为不一致 | run_module.py:597-599 | 缺 `tmp_dir:/tmp` 映射,工具内置写 /tmp 的临时落宿主 /tmp 而非分流目标;无空间检查、无清理入口 | 低 |
| P8 | gatk_population 生成脚本 `rm -rf ` + workspace 未加引号 | gatk_population.smk:127(polygenomes :137) | outdir 含空格/通配符时行为不可控 | 低 |

## 3. 备选方案

三个方案共享一个判断:问题的根子是"清理无法回答哪些临时文件属于我"。回答方式有三种。

**方案 A:run 命名空间制(推荐)。** node.py 在生成 raw.json 时给本次 run 派生一个命名空间目录 `tmp_run_dir = <tmp 根>/run_<sha1(outdir)[:8]>`,把 raw.json 的 `tmp_dir` 键直接指到它(原值存 `tmp_root` 留作护栏与空间检查)。因为所有消费方(STAR outTmpDir、node.py 的 gatk 派生、subworkflow 默认值传递、deepvariant/fibertools 的 TMPDIR 导出、容器 `tmp_dir:/tmp` 映射)读的都是同一个 `tmp_dir` 键,单点改写即全覆盖——工具往容器 /tmp 里随手写的文件也落进命名空间。清理 = 删掉自己的命名空间目录,不需要知道里面有什么。

**方案 B:清单制。** 写入端逐条把临时路径记进清单(raw.json 或 log 下),清理按清单删,写入端保持现状只补 samtools 唯一化。改动最小,但归属靠记录不靠结构:崩溃时清单缺条目就漏删,清单误记共享路径就误删,并发写清单还要防互踩。安全属性是"尽量对",而命名空间是"结构上对"。

**方案 C:前缀过滤最小修补。** 保持现有布局,清理端只删 flat 名前缀匹配本次 run 的条目,同时把 samtools/gatk_somatic/TMPDIR 几个写入点补成 job 唯一命名。改动最少、不动 raw.json 形状;但留下两个结构性弱点:flat 是把 `/` 打平成 `_`,嵌套 outdir(`/x/proj` 与 `/x/proj/sub`)会前缀碰撞;raw.json 丢失时回退扫描仍有 P4 的误删面。

| | 改动面 | 消掉的问题 | 残余风险 |
|---|---|---|---|
| A 命名空间 | node.py 单点 + run.py 清理函数重写 + samtools/gatk_somatic 两处对齐 | P1-P4 全消 | 命名空间命名需防碰撞(哈希 8 位,可忽略);旧布局需过渡清理 |
| B 清单 | 写入端逐点记录 + 清理端按清单 | P1、P2 | P3/P4 部分残留;清单自身可靠性 |
| C 前缀过滤 | run.py 清理过滤 + 写入点补唯一 | P1(常规场景)、P2 | 嵌套 outdir 碰撞;raw.json 丢失误删面 |

## 4. 推荐方案(A)与分阶段计划

命名空间的具体形状:`run_ns = "run_" + sha1(os.path.abspath(outdir)).hexdigest()[:8]`,`tmp_run_dir = <tmp_root>/<run_ns>`。用 outdir 哈希而不是 uuid:同一 outdir 重跑得到同一命名空间,多次中断的残留归并在一处,一次清理收干净;uuid 每次注册换名会把残留分裂成多个孤儿目录。`tmp_root` 仍是用户 `tmp_dir` 配置值或 `/tmp`。

清理护栏:`clean_run_temp` 只删满足全部三个条件的路径——raw.json 里记录的 `tmp_run_dir`;等于 `join(tmp_root, run_ns)` 的纯派生重算值;且 `run_ns` 形如 `run_[0-9a-f]{8}`、父级就是 tmp_root。任一不满足就拒删只报错。宁可留残留,不冒误删。

**阶段 1(安全语义落地,核心)**

1. node.py `_init_raw_json`:派生 `run_ns`/`tmp_run_dir`,raw.json 写 `tmp_dir`(=命名空间)与 `tmp_root`(=原值);gatk 派生改 `<tmp_run_dir>/gatk`。
2. run.py:清理函数改"删命名空间 + 护栏";自动清理切过去;`_merge_singularity_args`/`build_snakemake_cmd` 的绑定与 `_check_tmp_free_space` 读新键(tmp_root 查空间,命名空间落文件);`report_temp_residue` 报命名空间大小。
3. samtools sort 前缀改 `job_tmp_dir("bam_sort", outdir, sample_id)` 下的文件前缀(两个 polygenomes/单基因组副本同改)。
4. gatk_somatic 两个规则改读 `Params.gatk.<rule>.tmp-dir`(与 gatk_germline 同款),node.py 派生值真正被消费。
5. gatk_population 两处 `rm -rf` 加引号。

阶段 1 落地后:P1/P2/P4 由结构消除,P3 由命名空间吸收(tmp 根的随手写就是命名空间内的随手写,自动被清)。

**阶段 2(兼容与收口)**

6. 遗留布局(`/tmp/star_align` 等四子目录、`/tmp/star_index_*`、`<outdir>/tmp`)从自动清理移除。**2026-11-29 追加决策:立即清退,不设过渡期**——共享子目录已删除(新代码不再产生),`--clean-temp` 的 legacy 分支只保留 per-run 旧布局处理(old-shape raw.json 显式 tmp_dir、`<outdir>/tmp`),覆盖在途旧 run(如 results/22/DR)的收尾。
7. run_module.py 对齐:tmp_dir 传入 `_merge_singularity_args`(补 `tmp_dir:/tmp` 映射),模块配置同样派生命名空间,`--clean-temp` 可用。
8. 旧 raw.json(无新键)走 legacy 清理路径,保证在途老 run 可收尾。

**阶段 3(文档与验证收尾)**

9. 设计 §9 状态表更新(行 451-452 的清理口径改述);deepvariant README 默认值勘误(写 `{outdir}/tmp`,代码是 `/tmp`);各模块 README 的 tmp 参数描述核对。
10. 并发压测 + 回归全绿(见下)。

**验证计划**

- 并发互不清场:两个 run.py(不同 outdir、同名样本)并发跑合成 fixture,断言各自临时文件全程存活、成功后各自命名空间被删、`/tmp` 共享路径零残留。
- 写入收敛:跑一轮含 STAR/samtools/GATK/deepvariant 的 DAG,断言全部临时写入落在命名空间内(含工具随手写 /tmp 的文件)。
- 失败路径:中途杀 job,断言命名空间残留保留、`report_temp_residue` 数字正确、`--clean-temp` 收干净。
- 护栏:伪造 raw.json(tmp_run_dir=/、tmp_run_dir=/tmp 等),断言清理拒删。
- 回归:`run.py -w <受影响 workflow> --test` 全过;config-gated 分支照例翻开关做 dry-run。

## 5. 待确认问题

1. 显式 tmp_dir 的"整体清空"改为"只删本 run 命名空间",是否接受?这是对 §9 既有决策的反转。**推荐:改。** 共享 scratch 是真实用法,误删别人的文件比少清几个字节严重得多;run 自有目录场景下效果等价(命名空间是目录里唯一的内容)。
2. 命名空间命名用 `run_<sha1(outdir)[:8]>`?**推荐:是。** 同 outdir 重跑残留归并;uuid 备选会造成孤儿目录分裂。
3. 遗留布局清理何时退役?**推荐:自动路径随阶段 1 立即停用,legacy 分支在 `--clean-temp` 保留一个版本周期再删。** 不确定有没有人手跑脚本依赖 `/tmp/star_align` 这类路径。→ **已决(2026-11-29):不设过渡期,立即清退**——共享目录当场删除,legacy 分支收窄为 per-run 旧布局清理。
4. 失败 run 的残留维持不自动清?**推荐:维持。** 调试价值大于空间成本,下次启动有报告,`--clean-temp` 兜底。
5. 空间检查维持"只告警、启动一次"?**推荐:维持**(§9 已决,失败走重试;阈值 50 GB 标注待校准)。可选零风险加项:顺带在 `report_temp_residue` 里报 tmp 盘剩余空间。
6. run_module.py 是否纳入本次改造?**推荐:纳入阶段 2 的最小对齐**(映射 + 命名空间 + 清理入口),不扩scope。
7. deepvariant README 的默认值勘误走"改文档对齐代码"还是"改代码对齐文档"?**推荐:改 README。** `{outdir}/tmp` 是被 §9 弃用的旧落点,代码行为正确。
