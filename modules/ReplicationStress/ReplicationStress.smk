include: "../common/common.smk"

outdir = config.get("outdir", "output")
logdir = config.get("logdir", "log")
logdir_combine = config.get("logdir_combine") or logdir
samples = config.get("samples", [])

ReplicationStress = config.get("Params", {}).get("ReplicationStress", {})
basename = ReplicationStress.get("basename") or "replication_stress_overview"
heatmap_columns = ReplicationStress.get("heatmap_columns") or "samples"
formats = ReplicationStress.get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]
# 引擎只在 heatmap_columns=groups 时写三张 group 级表,输出声明随配置展开
metrics_tsvs = ["module_scores.tsv", "robustness.tsv"] + (
    ["module_scores_group_mean.tsv", "module_scores_by_group.tsv",
     "te_reads_fraction.tsv"] if heatmap_columns == "groups" else [])


def replicationstress_inputs(wildcards):
    """声明全部输入文件:计数矩阵两表、分组 TSV、两个 geneset GMT;建图期即校验存在。"""
    return {
        "counts_name_tsv": ReplicationStress.get("counts_name_tsv"),
        "counts_tsv": ReplicationStress.get("counts_tsv"),
        "groups_tsv": ReplicationStress.get("groups_tsv"),
        "geneset_mouse": ReplicationStress.get("geneset_mouse"),
        "geneset_human": ReplicationStress.get("geneset_human"),
    }


rule replicationstress_figure:
    input:
        unpack(replicationstress_inputs)
    output:
        plots = [outdir + "/" + basename + "." + fmt for fmt in formats],
        metrics = [outdir + "/" + f for f in metrics_tsvs],
    log:
        logdir_combine + "/ReplicationStress/replicationstress_figure.log"
    benchmark:
        logdir_combine + "/ReplicationStress/replicationstress_figure.benchmark.tsv"
    threads:
        rule_res("replicationstress_figure").get("threads", 4)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "replicationstress_figure", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "ReplicationStress.yaml"
    container:
        sif("ReplicationStress.yaml", "replicationstress_figure")
    params:
        python = config.get("Procedure", {}).get("python") or "python3",
        script = os.path.join(ROOT_DIR, "modules", "ReplicationStress", "bin",
                              "replication_stress_figure.py"),
        counts_dir = os.path.dirname(os.path.dirname(
            str(ReplicationStress.get("counts_name_tsv")))),
        out_dir = outdir,
        basename = basename,
        species = ReplicationStress.get("species") or [],
        exclude = ReplicationStress.get("exclude") or [],
        heatmap_columns = heatmap_columns,
        dpi = ReplicationStress.get("dpi") or 300,
        root = ReplicationStress.get("root"),
        formats = formats,
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("replicationstress_figure", log_file=log_path)
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start replication stress figure at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"replicationstress_figure_{current_time}.sh")
            plain_script = os.path.join(outdir, "replicationstress_figure.sh")
            cmd = [
                params.python, params.script,
                "-c", params.counts_dir,
                "--geneset-mouse", str(input.geneset_mouse),
                "--geneset-human", str(input.geneset_human),
                "-s", ",".join(str(x) for x in params.species),
                "-m", str(input.groups_tsv),
                "-e", ",".join(str(x) for x in params.exclude),
                "-o", params.out_dir,
                "-b", params.basename,
                "-f", *[str(x) for x in params.formats],
                "-d", str(params.dpi),
                "-H", params.heatmap_columns,
            ]
            if params.root:
                cmd += ["-r", str(params.root)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
                f.write('echo "replication stress figure was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during replication stress figure: {e}\n")
            raise RuntimeError(f"Error occurred during replication stress figure: {e}, you can check the log file {log_path} for more details.\n")


rule replicationstress_result:
    input:
        plots = [outdir + "/" + basename + "." + fmt for fmt in formats],
        metrics = [outdir + "/" + f for f in metrics_tsvs],
