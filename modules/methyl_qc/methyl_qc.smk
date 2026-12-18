include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
cov_dir = config.get("cov_dir") or ""
cov_suffix = config.get("cov_suffix") or ""
chh_suffix = config.get("chh_suffix") or ""
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."

_formats = config.get("Params", {}).get("methyl_qc", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]

def _methyl_qc_inputs(wildcards):
    """Declare all per-sample cov files for DAG-time validation.

    CpG coverage files are always required; CHH files are included only
    when chh_suffix is configured (absent CHH yields an NA column in the
    output, never a hard failure).
    """
    files = {}
    for s in samples:
        files[f"cov_{s}"] = f"{cov_dir}/{s}/{s}{cov_suffix}"
        if chh_suffix:
            files[f"chh_{s}"] = f"{cov_dir}/{s}/{s}{chh_suffix}"
    return files

rule methyl_qc:
    """Aggregate per-sample Bismark coverage files into QC metrics and figures."""
    input:
        unpack(_methyl_qc_inputs),
    output:
        tsv = outdir + "/methyl_qc.tsv",
        plots = [outdir + "/methyl_qc." + fmt for fmt in _formats],
    log:
        logdir + "/methyl_qc/methyl_qc.log"
    benchmark: logdir + "/methyl_qc/methyl_qc.benchmark.tsv",
    threads: rule_res("methyl_qc").get("threads", 1)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "methyl_qc", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "methyl_qc.yaml"
    container:
        sif("methyl_qc.yaml", "methyl_qc")
    params:
        script = os.path.join(ROOT_DIR, "modules/methyl_qc/bin/methyl_qc.py"),
        samples = samples,
        formats = _formats,
        dpi = config.get("Params", {}).get("methyl_qc", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("methyl_qc", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start methyl_qc at {current_time}")
            sample_outdir = os.path.dirname(str(output.tsv))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"methyl_qc_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "methyl_qc.sh")
            cov_files = [str(input[f"cov_{s}"]) for s in params.samples]
            chh_files = [str(input[f"chh_{s}"]) for s in params.samples] if chh_suffix else []
            cmd = [
                "python", params.script,
                "--samples", *params.samples,
                "--cov-files", *cov_files,
                "--outdir", sample_outdir,
                "--dpi", str(params.dpi),
            ]
            if chh_files:
                cmd += ["--chh-files", *chh_files]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during methyl_qc: {e}")
            raise RuntimeError(f"Error occurred during methyl_qc: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"methyl_qc finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")

rule methyl_qc_result:
    """Result aggregation rule for subworkflow use rule import."""
    input:
        tsv = outdir + "/methyl_qc.tsv",
        plots = [outdir + "/methyl_qc." + fmt for fmt in _formats],
