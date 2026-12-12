include: "../common/common.smk"
import json  # noqa: E402  (common.smk 未导入而本模块需要的包)

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

basename = (config.get("Params", {}).get("Deconvolution", {}).get("basename")
            or "deconvolution")
formats = config.get("Params", {}).get("Deconvolution", {}).get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]
table_names = ["fractions.tsv", "state_expression.tsv", "state_group_expression.tsv",
               "state_contrast.tsv", "state_group_contrast.tsv"]
figure_names = ["fractions", "state_heatmap", "markers"]


def deconvolution_inputs(wildcards):
    """声明全部输入文件:计数矩阵、签名(TSV/GMT 二选一)、可选基因名映射;建图期即校验存在。"""
    counts_matrix = _require(config.get("counts_matrix"), "counts_matrix", "Deconvolution")
    files = {"counts": counts_matrix}
    signature = config.get("Params", {}).get("Deconvolution", {}).get("signature")
    signature_gmt = config.get("Params", {}).get("Deconvolution", {}).get("signature_gmt")
    if not signature and not signature_gmt:
        raise ValueError("Params.Deconvolution.signature or Params.Deconvolution."
                         "signature_gmt must be set (exactly one)")
    if signature:
        files["signature"] = signature
    if signature_gmt:
        files["signature_gmt"] = signature_gmt
    gene_names = config.get("Params", {}).get("Deconvolution", {}).get("gene_names")
    if gene_names:
        files["gene_names"] = gene_names
    return files

rule deconvolution_run:
    input:
        unpack(deconvolution_inputs)
    output:
        tables = [outdir + "/" + f for f in table_names],
        plots = [outdir + "/" + basename + "_" + f + "." + fmt
                 for f in figure_names for fmt in formats],
    log:
        logdir + "/Deconvolution/deconvolution_run.log"
    benchmark:
        logdir + "/Deconvolution/deconvolution_run.benchmark.tsv"
    threads:
        rule_res("deconvolution_run").get("threads", 4)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "deconvolution_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "Deconvolution.yaml"
    container:
        sif("Deconvolution.yaml", "deconvolution_run")
    params:
        python = config.get("Procedure", {}).get("python") or "python3",
        script = os.path.join(ROOT_DIR, "modules", "Deconvolution", "bin",
                              "expression_deconvolution.py"),
        sample_groups = config.get("sample_groups") or {},
        exclude = config.get("Params", {}).get("Deconvolution", {}).get("exclude") or [],
        normalize = config.get("Params", {}).get("Deconvolution", {}).get("normalize"),
        min_expression = config.get("Params", {}).get("Deconvolution", {}).get("min_expression"),
        min_samples = config.get("Params", {}).get("Deconvolution", {}).get("min_samples"),
        permutations = config.get("Params", {}).get("Deconvolution", {}).get("permutations"),
        seed = config.get("Params", {}).get("Deconvolution", {}).get("seed"),
        top_genes = config.get("Params", {}).get("Deconvolution", {}).get("top_genes") or 25,
        min_fit_r2 = config.get("Params", {}).get("Deconvolution", {}).get("min_fit_r2"),
        basename = basename,
        formats = formats,
        dpi = config.get("Params", {}).get("Deconvolution", {}).get("dpi") or 300,
        font_size = config.get("Params", {}).get("Deconvolution", {}).get("font_size") or 15.0,
        group_colors = config.get("Params", {}).get("Deconvolution", {}).get("group_colors") or {},
        state_colors = config.get("Params", {}).get("Deconvolution", {}).get("state_colors") or {},
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("deconvolution_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start expression deconvolution at {current_time}")
            out_root = os.path.dirname(str(output.tables[0]))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(f"deconvolution_run_{current_time}.sh")
            plain_script = os.path.join(out_root, "deconvolution_run.sh")
            cmd = [
                params.python, params.script,
                "-c", str(input.counts),
                "-s", json.dumps(params.sample_groups),
                "-q", str(params.normalize),
                "-m", str(params.min_expression),
                "-n", str(params.min_samples),
                "-p", str(params.permutations),
                "-x", str(params.seed),
                "-k", str(params.top_genes),
                "-o", out_root,
                "-b", params.basename,
                "-f", *[str(x) for x in params.formats],
                "-d", str(params.dpi),
                "-z", str(params.font_size),
                "-e", *[str(x) for x in params.exclude],
            ]
            if params.min_fit_r2 is not None:
                cmd += ["-r", str(params.min_fit_r2)]
            if getattr(input, "signature", ""):
                cmd += ["-g", str(input.signature)]
            if getattr(input, "signature_gmt", ""):
                cmd += ["-G", str(input.signature_gmt)]
            if getattr(input, "gene_names", ""):
                cmd += ["-N", str(input.gene_names)]
            if params.group_colors:
                cmd += ["-C", json.dumps(params.group_colors, ensure_ascii=False)]
            if params.state_colors:
                cmd += ["-S", json.dumps(params.state_colors, ensure_ascii=False)]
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
            rule_logger.error(f"Error occurred during expression deconvolution: {e}\n")
            raise RuntimeError(f"Error occurred during expression deconvolution: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"expression deconvolution finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule deconvolution_result:
    input:
        tables = [outdir + "/" + f for f in table_names],
        plots = [outdir + "/" + basename + "_" + f + "." + fmt
                 for f in figure_names for fmt in formats],
