include: "../../common/common.smk"


ROOT_DIR = config.get("ROOT_DIR") or "."
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

_plot_formats_mimseq_coverage = config.get("Params", {}).get("mimseq", {}).get("mimseq_coverage", {}).get("formats") or ["pdf"]
if isinstance(_plot_formats_mimseq_coverage, str):
    _plot_formats_mimseq_coverage = [_plot_formats_mimseq_coverage]
_dpi_mimseq_coverage = int(config.get("Params", {}).get("mimseq", {}).get("mimseq_coverage", {}).get("dpi") or 300)

rule mimseq_coverage:
    """Calculate coverage and generate plots."""
    input:
        mods_done = outdir + "/mods.done",
    output:
        coverage_done = touch(outdir + "/coverage.done"),
    log:
        logdir + "/mimseq_coverage.log"
    params:
        script = os.path.join(ROOT_DIR, "modules", "mimseq", "bin", "coverage", "run.py"),
        control_cond = config.get("Params", {}).get("mimseq", {}).get("mimseq_coverage", {}).get("control_cond", ""),
        mito_trnas = config.get("genome", {}).get("mito_trnas", ""),
        misinc_thresh = config.get("Params", {}).get("mimseq", {}).get("mimseq_coverage", {}).get("misinc_thresh", 0.1),
        formats = _plot_formats_mimseq_coverage,
        dpi = _dpi_mimseq_coverage,
    threads: rule_res("mimseq_coverage").get("threads", 4)
    benchmark: logdir + "/mimseq_coverage.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mimseq_coverage", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../mimseq.yaml"
    container:
        sif("../mimseq.yaml", "mimseq_coverage")
    run:
        log_path = str(log)
        rule_logger = setup_logger("mimseq_coverage", log_file=log_path)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            script_path = receipt_script(f"mimseq_coverage_{current_time}.sh")
            plain_script = os.path.join(outdir, f"mimseq_coverage.sh")

            cmd = [
                "python", params.script,
                "--out", outdir + "/",
                "--misinc-thresh", str(params.misinc_thresh),
            ]
            if params.control_cond:
                cmd += ["--control-cond", params.control_cond]
            if params.mito_trnas:
                cmd += ["--mito-trnas", params.mito_trnas]
            if not config.get("Params", {}).get("mimseq", {}).get("mimseq_coverage", {}).get("no_cca", False):
                cmd += ["--cca"]
            if config.get("Params", {}).get("mimseq", {}).get("mimseq_coverage", {}).get("double_cca", False):
                cmd += ["--double-cca"]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]

            with open(script_path, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"mimseq_coverage finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule mimseq_coverage_result:
    """Result rule for coverage module."""
    input:
        coverage_done = outdir + "/coverage.done",
