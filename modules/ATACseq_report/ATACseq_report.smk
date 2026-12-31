include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", []) or []
outfiles = config.get("outfiles") or []

qc_dir = config.get("qc_dir") or os.path.join(outdir, "QC", "3_frip_score")
tssenrich_dir = config.get("tssenrich_dir") or os.path.join(outdir, "QC", "tssenrich")
fragment_dir = config.get("fragment_dir") or os.path.join(outdir, "QC", "fragment_size")
sexcheck_dir = config.get("sexcheck_dir") or os.path.join(outdir, "QC", "sexcheck")
qc_summary_dir = config.get("qc_summary_dir") or os.path.join(outdir, "QC", "qc_summary")
peaks_dir = config.get("peaks_dir") or os.path.join(outdir, "results", "peaks")
annotation_dir = config.get("annotation_dir") or os.path.join(outdir, "results", "annotation")

_formats = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("dpi", 300)

REPORT_SCRIPT = os.path.join(ROOT_DIR, "modules", "ATACseq_report", "bin", "generate_report.py")


def _report_anchors():
    """Registered outputs under the consumed dirs -> DAG anchor files.

    The report renders everything it finds under these directories (FRiP,
    TSSe, fragment size, sex check, QC summary, peaks, annotation);
    anchoring on their registered outputs both orders this rule after the
    producers and invalidates the report when any of them is regenerated.
    Only registered outputs enter the list, so optional stages that never
    ran cannot raise MissingInputException.
    """
    dirs = [d for d in (qc_dir, tssenrich_dir, fragment_dir, sexcheck_dir,
                        qc_summary_dir, peaks_dir, annotation_dir) if d]
    return [f for f in outfiles
            if any(str(f).startswith(str(d).rstrip("/") + "/") for d in dirs)]


rule generate_report:
    """Generate ATAC-seq QC Report (PPT + Excel).

    All content is parameterized via config — no hardcoded sample names or
    species. Optional inputs skip gracefully when absent.
    """
    input:
        anchors = _report_anchors(),
    output:
        report = outdir + "/ATACseq_report.pptx",
        excel = outdir + "/ATACseq_report.xlsx",
        figures_manifest = outdir + "/figures/manifest.tsv",
    log:
        logdir + "/ATACseq_report/generate_report.log"
    threads: rule_res("generate_report").get("threads", 1)
    benchmark: logdir + "/ATACseq_report/generate_report.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "generate_report", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "ATACseq_report.yaml"
    container:
        sif("ATACseq_report.yaml", "generate_report")
    params:
        script = REPORT_SCRIPT,
        title = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("title") or "ATAC-seq QC Report",
        subtitle = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("subtitle") or "",
        pipeline = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("pipeline") or "",
        genome = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("genome") or "",
        date = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("date") or "",
        top_n = config.get("Params", {}).get("report", {}).get("generate_report", {}).get("top_n") or 5,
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
            for s in samples:
                cmd += ["--samples", s]
            cmd += [
                "--qc-dir", qc_dir,
                "--tssenrich-dir", tssenrich_dir,
                "--fragment-dir", fragment_dir,
                "--sexcheck-dir", sexcheck_dir,
                "--qc-summary-dir", qc_summary_dir,
                "--peaks-dir", peaks_dir,
                "--annotation-dir", annotation_dir,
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
        report = outdir + "/ATACseq_report.pptx",
        excel = outdir + "/ATACseq_report.xlsx",
        figures_manifest = outdir + "/figures/manifest.tsv",
