include: "../common/common.smk"

indir = config.get("indir") or "data"
outdir = config.get("outdir") or "results"
logdir = config.get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."
genome1_samples = config.get("genome1_samples", [])
genome2_samples = config.get("genome2_samples", [])
genome1, genome2 = config.get("genome_pairs", ["genome1", "genome2"])
_formats = config.get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi = config.get("dpi", 300)
_plot_bases = []
if genome1_samples:
    _plot_bases.append(genome1 + "_2_" + genome2)
if genome2_samples:
    _plot_bases.append(genome2 + "_2_" + genome1)
# need for test
rule HRT:
    input:
        genome1_count = indir + "/" + genome1 + "/all_TEcount_name.tsv",
        genome2_count = indir + "/" + genome2 + "/all_TEcount_name.tsv"
    output:
        report = outdir + "/CoCulture_report/CoCulture_report.html",
        plots = [outdir + "/CoCulture_report/" + base + "." + fmt
                 for base in _plot_bases for fmt in _formats],
    log:
        logdir + "/CoCulture_report/CoCulture_report.log"
    benchmark: logdir + "/CoCulture_report/CoCulture_report.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "HRT", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        genome1 = genome1,
        genome2 = genome2,
        genome1_samples = genome1_samples,
        genome2_samples = genome2_samples,
        formats = _formats,
        dpi = _dpi,
        HTR_script = ROOT_DIR + "/modules/CoCulture_report/bin/HRT.py"
    conda:
        "CoCulture_report.yaml"
    container:
        sif("CoCulture_report.yaml", "HRT")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="HRT_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start HRT run at {current_time}")
            script = receipt_script(f"HRT_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"HRT.sh")
            cmd = ["python", params.HTR_script,
                   "--genome1_count", input.genome1_count,
                   "--genome2_count", input.genome2_count,
                   "--genome1", params.genome1,
                   "--genome2", params.genome2,
                   "--genome1_samples", ' '.join(params.genome1_samples),
                   "--genome2_samples", ' '.join(params.genome2_samples),
                   "--output", output.report]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            with open(script, 'w') as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            with open(log_path, 'a') as f:
                f.write(f"Error: {e}\n")
            raise RuntimeError(f"Error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"HRT finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
