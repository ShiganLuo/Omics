include: "../common/common.smk"
import json  # noqa: E402  (common.smk 未导入而本模块需要的包)

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

basename = (config.get("Params", {}).get("ReplicationStress", {}).get("basename")
            or "replication_stress_overview")
formats = config.get("Params", {}).get("ReplicationStress", {}).get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]
metrics_tsvs = ["module_scores.tsv", "robustness.tsv"] + (
    ["module_scores_group_mean.tsv", "module_scores_by_group.tsv",
     "te_reads_fraction.tsv"]
    if (config.get("Params", {}).get("ReplicationStress", {}).get("heatmap_columns")
        or "samples") == "groups" else [])


def replicationstress_inputs(wildcards):
    """声明全部输入文件:各物种计数矩阵两表、两个 geneset GMT;建图期即校验存在。"""
    counts_dir = config.get("counts_dir") or ""
    species = config.get("Params", {}).get("ReplicationStress", {}).get("species") or []
    files = {
        "geneset_mouse": config.get("Params", {}).get("ReplicationStress", {}).get("geneset_mouse"),
        "geneset_human": config.get("Params", {}).get("ReplicationStress", {}).get("geneset_human"),
    }
    for sp in species:
        files[f"counts_name_{sp}"] = f"{counts_dir}/{sp}/{sp}_TEcount_name.tsv"
        files[f"counts_{sp}"] = f"{counts_dir}/{sp}/{sp}_TEcount.tsv"
    return files


rule replicationstress_figure:
    input:
        unpack(replicationstress_inputs)
    output:
        plots = [outdir + "/" + basename + "." + fmt for fmt in formats],
        metrics = [outdir + "/" + f for f in metrics_tsvs],
    log:
        logdir + "/ReplicationStress/replicationstress_figure.log"
    benchmark:
        logdir + "/ReplicationStress/replicationstress_figure.benchmark.tsv"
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
        # lambda-wrapped: free-text config values (group names, JSON, paths with
        # braces) must NOT be wildcard-expanded by snakemake's params scanner
        counts_dir = lambda wildcards: config.get("counts_dir"),
        basename = lambda wildcards: basename,
        species = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("species") or [],
        sample_groups = lambda wildcards: config.get("sample_groups") or {},
        exclude = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("exclude") or [],
        column_order = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("column_order") or [],
        font_size = config.get("Params", {}).get("ReplicationStress", {}).get("font_size") or 15.0,
        sample_source = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("sample_source") or {},
        group_colors = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("group_colors") or {},
        heatmap_columns = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("heatmap_columns") or "samples",
        dpi = config.get("Params", {}).get("ReplicationStress", {}).get("dpi") or 300,
        root = lambda wildcards: config.get("Params", {}).get("ReplicationStress", {}).get("root"),
        formats = formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("replicationstress_figure", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start replication stress figure at {current_time}")
            out_root = os.path.dirname(str(output.metrics[0]))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(f"replicationstress_figure_{current_time}.sh")
            plain_script = os.path.join(out_root, "replicationstress_figure.sh")
            cmd = [
                params.python, params.script,
                "-c", params.counts_dir,
                "--geneset-mouse", str(input.geneset_mouse),
                "--geneset-human", str(input.geneset_human),
                "-s", *[str(x) for x in params.species],
                "--group-samples", json.dumps(params.sample_groups),
                "-e", *[str(x) for x in params.exclude],
                "-R", *[str(x) for x in params.column_order],
                "-z", str(params.font_size),
                "--sample-source", json.dumps(params.sample_source, ensure_ascii=False),
                "-C", json.dumps(params.group_colors, ensure_ascii=False),
                "-o", out_root,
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
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during replication stress figure: {e}\n")
            raise RuntimeError(f"Error occurred during replication stress figure: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"replication stress figure finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule replicationstress_result:
    input:
        plots = [outdir + "/" + basename + "." + fmt for fmt in formats],
        metrics = [outdir + "/" + f for f in metrics_tsvs],
