include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
cov_dir = config.get("cov_dir") or ""
cov_suffix = config.get("cov_suffix") or ""
samples = config.get("samples", [])
comparisons = config.get("comparisons", [])
ROOT_DIR = config.get("ROOT_DIR") or "."

_formats = config.get("Params", {}).get("dmr", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]

def _dmr_inputs(wildcards):
    """Declare per-sample cov files for the contrast's control and experimental samples.

    Raises ValueError when the contrast is not registered in comparisons.
    """
    contrast = wildcards.contrast
    if contrast not in comparisons:
        raise ValueError(
            f"Contrast '{contrast}' not found in comparisons configuration. "
            f"Available contrasts: {sorted(comparisons.keys())}")
    entry = comparisons[contrast]
    files = {}
    for s in entry.get("control_samples", []):
        files[f"ctrl_{s}"] = f"{cov_dir}/{s}/{s}{cov_suffix}"
    for s in entry.get("experimental_samples", []):
        files[f"exp_{s}"] = f"{cov_dir}/{s}/{s}{cov_suffix}"
    return files

rule dmr:
    """Call differentially methylated regions for one contrast (DSS or methylKit)."""
    input:
        unpack(_dmr_inputs),
    output:
        dmc = outdir + "/{contrast}/dmc.tsv",
        dmr = outdir + "/{contrast}/dmr.tsv",
        volcano = [outdir + "/{contrast}/{contrast}.volcano." + fmt for fmt in _formats],
        dmr_summary = [outdir + "/{contrast}/{contrast}.dmr_summary." + fmt for fmt in _formats],
    log:
        logdir + "/dmr/{contrast}.log"
    benchmark: logdir + "/dmr/{contrast}.benchmark.tsv",
    threads: rule_res("dmr").get("threads", 4)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "dmr", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "dmr.yaml"
    container:
        sif("dmr.yaml", "dmr")
    params:
        script = os.path.join(ROOT_DIR, "modules/dmr/bin/dmr_call.R"),
        engine = config.get("Params", {}).get("dmr", {}).get("engine", "dss"),
        min_cov = config.get("Params", {}).get("dmr", {}).get("min_cov", 10),
        padj_cut = config.get("Params", {}).get("dmr", {}).get("padj_cut", 0.05),
        dss_minlen = config.get("Params", {}).get("dmr", {}).get("dss", {}).get("minlen", 100),
        dss_mincpg = config.get("Params", {}).get("dmr", {}).get("dss", {}).get("mincpg", 3),
        dss_pct_sig = config.get("Params", {}).get("dmr", {}).get("dss", {}).get("pct_sig", 0.8),
        methylkit_correction = config.get("Params", {}).get("dmr", {}).get("methylkit", {}).get("correction", "SLIM"),
        methylkit_tiling = config.get("Params", {}).get("dmr", {}).get("methylkit", {}).get("tiling", False),
        formats = _formats,
        dpi = config.get("Params", {}).get("dmr", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("dmr", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start dmr for contrast {wildcards.contrast} at {current_time}")
            sample_outdir = os.path.dirname(str(output.dmc))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"dmr_{wildcards.contrast}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"dmr_{wildcards.contrast}.sh")
            entry = comparisons[wildcards.contrast]
            control_samples = entry.get("control_samples", [])
            experimental_samples = entry.get("experimental_samples", [])
            control_group_name = entry.get("control_group_name", "control")
            experimental_group_name = entry.get("experimental_group_name", "experimental")
            control_cov_files = [str(input[f"ctrl_{s}"]) for s in control_samples]
            experimental_cov_files = [str(input[f"exp_{s}"]) for s in experimental_samples]
            cmd = [
                "Rscript", params.script,
                "--contrast", wildcards.contrast,
                "--control-samples", ",".join(control_samples),
                "--experimental-samples", ",".join(experimental_samples),
                "--control-group", control_group_name,
                "--experimental-group", experimental_group_name,
                "--control-cov-files", ",".join(control_cov_files),
                "--experimental-cov-files", ",".join(experimental_cov_files),
                "--outdir", sample_outdir,
                "--engine", str(params.engine),
                "--min-cov", str(params.min_cov),
                "--padj-cut", str(params.padj_cut),
                "--dss-minlen", str(params.dss_minlen),
                "--dss-mincpg", str(params.dss_mincpg),
                "--dss-pct-sig", str(params.dss_pct_sig),
                "--methylkit-correction", str(params.methylkit_correction),
                "--methylkit-tiling", str(params.methylkit_tiling).lower(),
                "--formats", ",".join(str(f) for f in params.formats),
                "--dpi", str(params.dpi),
            ]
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
            rule_logger.error(f"Error occurred during dmr for contrast {wildcards.contrast}: {e}")
            raise RuntimeError(f"Error occurred during dmr for contrast {wildcards.contrast}: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"dmr for contrast {wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")

rule dmr_result:
    """Result aggregation rule for subworkflow use rule import."""
    input:
        dmc = expand(outdir + "/{contrast}/dmc.tsv", contrast=list(comparisons.keys())),
        dmr = expand(outdir + "/{contrast}/dmr.tsv", contrast=list(comparisons.keys())),
        volcano = expand(outdir + "/{contrast}/{contrast}.volcano.{fmt}",
                         contrast=list(comparisons.keys()), fmt=_formats),
        dmr_summary = expand(outdir + "/{contrast}/{contrast}.dmr_summary.{fmt}",
                             contrast=list(comparisons.keys()), fmt=_formats),
