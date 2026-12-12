include: "../../common/common.smk"

ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

_plot_formats_mimseq_align = config.get("Params", {}).get("mimseq", {}).get("mimseq_align", {}).get("formats") or ["pdf"]
if isinstance(_plot_formats_mimseq_align, str):
    _plot_formats_mimseq_align = [_plot_formats_mimseq_align]
_dpi_mimseq_align = int(config.get("Params", {}).get("mimseq", {}).get("mimseq_align", {}).get("dpi") or 300)

rule mimseq_align:
    """Align reads using GSNAP."""
    input:
        sample_data = outdir + "/sample_data.tsv",
        state_dir = outdir + "/state",
    output:
        align_done = touch(outdir + "/align.done"),
    log:
        logdir + "/mimseq_align.log"
    params:
        script = os.path.join(ROOT_DIR, "modules", "mimseq", "bin", "align", "run.py"),
        name = config.get("Params", {}).get("mimseq", {}).get("mimseq_align", {}).get("name", "tRNAseq"),
        mismatches = config.get("Params", {}).get("mimseq", {}).get("mimseq_align", {}).get("max_mismatches", 0.075),
        remap = config.get("Params", {}).get("mimseq", {}).get("mimseq_align", {}).get("remap", True),
        keep_temp = config.get("Params", {}).get("mimseq", {}).get("mimseq_align", {}).get("keep_temp", False),
        formats = _plot_formats_mimseq_align,
        dpi = _dpi_mimseq_align,
    threads: rule_res("mimseq_align").get("threads", 10)
    benchmark: logdir + "/mimseq_align.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mimseq_align", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../mimseq.yaml"
    container:
        sif("../mimseq.yaml", "mimseq_align")
    run:
        log_path = str(log)
        rule_logger = setup_logger("mimseq_align", log_file=log_path)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            script_path = receipt_script(f"mimseq_align_{current_time}.sh")
            plain_script = os.path.join(outdir, f"mimseq_align.sh")

            cmd = [
                "python", params.script,
                "--sample-data", input.sample_data,
                "--name", params.name,
                "--out", outdir + "/",
                "--threads", str(threads),
                "--mismatches", str(params.mismatches),
            ]
            if params.remap:
                cmd += ["--remap"]
            if params.keep_temp:
                cmd += ["--keep-temp"]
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
            rule_logger.info(f"mimseq_align finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule mimseq_align_result:
    """Result rule for align module."""
    input:
        align_done = outdir + "/align.done",
