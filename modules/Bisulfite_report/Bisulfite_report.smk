include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])

methyl_qc_dir = config.get("methyl_qc_dir") or outdir + "/QC/methyl_qc"
sexcheck_dir = config.get("sexcheck_dir") or outdir + "/QC/sexcheck"
qc_summary_dir = config.get("qc_summary_dir") or outdir + "/QC/qc_summary"
dmr_dir = config.get("dmr_dir") or outdir + "/results/dmr"
methylation_call_dir = config.get("methylation_call_dir") or outdir + "/results/methylation_call"

_formats = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("dpi", 300)

REPORT_SCRIPT = os.path.join(ROOT_DIR, "modules", "Bisulfite_report", "bin", "generate_report.py")


def _report_inputs(wildcards):
    """Declare existing upstream dirs for DAG tracking; absent dirs are skipped."""
    files = {}
    for key, d in [("methyl_qc", methyl_qc_dir), ("sexcheck", sexcheck_dir),
                   ("qc_summary", qc_summary_dir), ("dmr", dmr_dir),
                   ("methylation_call", methylation_call_dir)]:
        if d and os.path.isdir(d):
            files[key] = d
    return files


rule generate_report:
    """
    Generate Bisulfite-seq Report (PPT + Excel).
    All content is parameterized via config — no hardcoded sample names or species.
    """
    input:
        unpack(_report_inputs),
    output:
        report = outdir + "/Bisulfite_report.pptx",
        excel = outdir + "/Bisulfite_report.xlsx",
        figures_manifest = outdir + "/figures/manifest.tsv",
    log:
        logdir + "/Bisulfite_report.log"
    threads: rule_res("generate_report").get("threads", 1)
    benchmark: logdir + "/Bisulfite_report.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "generate_report", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "Bisulfite_report.yaml"
    container:
        sif("Bisulfite_report.yaml", "generate_report")
    params:
        script = REPORT_SCRIPT,
        title = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("title") or "Bisulfite-seq Methylation Report",
        subtitle = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("subtitle") or "",
        pipeline = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("pipeline") or "",
        genome = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("genome") or "",
        date = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("date") or "",
        top_n = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("top_n") or 5,
        padj_cut = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("padj_cut") or 0.05,
        samples = samples,
        methyl_qc_dir = methyl_qc_dir,
        sexcheck_dir = sexcheck_dir,
        qc_summary_dir = qc_summary_dir,
        dmr_dir = dmr_dir,
        methylation_call_dir = methylation_call_dir,
        formats = _formats,
        dpi = _dpi,
        img_dir = outdir + "/figures",
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("generate_report", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start generate_report at {current_time}")
            report_dir = os.path.dirname(str(output.report))
            os.makedirs(report_dir, exist_ok=True)

            cmd = [
                "python3", params.script,
            ]
            for s in params.samples:
                cmd += ["--samples", s]
            cmd += [
                "--methyl-qc-dir", params.methyl_qc_dir,
                "--sexcheck-dir", params.sexcheck_dir,
                "--qc-summary-dir", params.qc_summary_dir,
                "--dmr-dir", params.dmr_dir,
                "--methylation-call-dir", params.methylation_call_dir,
                "--img-dir", params.img_dir,
                "--output", output.report,
                "--excel-output", output.excel,
                "--log", log_path,
                "--title", params.title,
                "--subtitle", params.subtitle,
                "--pipeline", params.pipeline,
                "--genome", params.genome,
                "--date", params.date,
                "--top-n", str(params.top_n),
                "--padj-cut", str(params.padj_cut),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]

            script = receipt_script(f"generate_report_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(report_dir, f"generate_report.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during generate_report: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"generate_report finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule report_result:
    """Result aggregation rule for subworkflow use rule import."""
    input:
        report = outdir + "/Bisulfite_report.pptx",
        excel = outdir + "/Bisulfite_report.xlsx",
        figures_manifest = outdir + "/figures/manifest.tsv",
