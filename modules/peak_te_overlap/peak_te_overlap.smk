include: "../common/common.smk"


outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
peaks_indir = config.get("peaks_indir", "peaks")
bam_indir = config.get("bam_indir", "")
samples = config.get("samples", [])
sample_ip_input_map = config.get("sample_ip_input_map", {})
te_gtf = config.get("genome", {}).get("te_gtf")
MODULE_DIR = os.path.join(config.get("ROOT_DIR") or ".", "modules", "peak_te_overlap")
CHART_SCRIPT = os.path.join(MODULE_DIR, "bin", "plot_te_overlap.py")

_formats_peak_te_overlap_fig = config.get("Params", {}).get("peak_te_overlap", {}).get("peak_te_overlap_fig", {}).get("formats") or ["png"]
if isinstance(_formats_peak_te_overlap_fig, str):
    _formats_peak_te_overlap_fig = [_formats_peak_te_overlap_fig]
_formats_peak_te_overlap_result = config.get("Params", {}).get("peak_te_overlap", {}).get("peak_te_overlap_fig", {}).get("formats") or ["png"]
if isinstance(_formats_peak_te_overlap_result, str):
    _formats_peak_te_overlap_result = [_formats_peak_te_overlap_result]

if not te_gtf:
    raise ValueError(
        "peak_te_overlap module requires 'genome.te_gtf' in config. "
        "Please provide a valid TE annotation GTF path."
    )

def get_input_bam(wildcards):
    """Get the matched Input BAM for an IP sample."""
    input_sample = sample_ip_input_map.get(wildcards.sample_id)
    if input_sample and bam_indir:
        return bam_indir + f"/{input_sample}/{input_sample}.sorted_markdup.bam"
    return ""

rule peak_te_overlap:
    """
    Find overlaps between narrowPeak and TE annotation using bedtools.
    Produces per-sample overlap BED + overlap count TSV per TE class.
    Also counts reads from IP and Input BAMs in overlap regions.
    """
    input:
        peak = peaks_indir + "/{sample_id}/{sample_id}_peaks.narrowPeak",
        ip_bam = bam_indir + "/{sample_id}/{sample_id}.sorted_markdup.bam" if bam_indir else [],
        input_bam = get_input_bam,
    output:
        overlap_bed = outdir + "/{sample_id}/{sample_id}_peak_te_overlap.bed",
        subfamily_tsv = outdir + "/{sample_id}/{sample_id}_te_subfamily_overlap.tsv",
    log:
        logdir + "/{sample_id}/peak_te_overlap.log"
    threads: rule_res("peak_te_overlap").get("threads", 1)
    benchmark: logdir + "/{sample_id}/peak_te_overlap.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "peak_te_overlap", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "peak_te_overlap.yaml"
    container:
        sif("peak_te_overlap.yaml", "peak_te_overlap")
    params:
        bedtools = config.get("Procedure", {}).get("bedtools") or "bedtools",
        te_gtf = te_gtf,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("peak_te_overlap", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start peak-TE overlap for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.overlap_bed))
            os.makedirs(sample_outdir, exist_ok=True)

            cmd = [
                "python", os.path.join(MODULE_DIR, "bin", "intersect_te.py"),
                "--peak", input.peak,
                "--te-gtf", params.te_gtf,
                "--bedtools", params.bedtools,
                "--overlap-bed", output.overlap_bed,
                "--subfamily-tsv", output.subfamily_tsv,
                "--sample-id", wildcards.sample_id,
            ]
            if input.ip_bam:
                cmd += ["--ip-bam", input.ip_bam]
            if input.input_bam:
                cmd += ["--input-bam", input.input_bam]

            script = receipt_script(f"peak_te_overlap_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"peak_te_overlap.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during peak-TE overlap for {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"peak-TE overlap for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule peak_centric_overlap:
    """
    Peak-centric TE overlap analysis.
    For each peak: TE count, TE types, TE coverage fraction.
    Useful for experimental validation — identify which peaks contain TEs.
    """
    input:
        peak = peaks_indir + "/{sample_id}/{sample_id}_peaks.narrowPeak",
    output:
        tsv = outdir + "/{sample_id}/{sample_id}_peak_centric_te.tsv",
    log:
        logdir + "/{sample_id}/peak_centric_overlap.log"
    threads: rule_res("peak_centric_overlap").get("threads", 1)
    benchmark: logdir + "/{sample_id}/peak_centric_overlap.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "peak_centric_overlap", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "peak_te_overlap.yaml"
    container:
        sif("peak_te_overlap.yaml", "peak_centric_overlap")
    params:
        bedtools = config.get("Procedure", {}).get("bedtools") or "bedtools",
        te_gtf = te_gtf,
        script = os.path.join(MODULE_DIR, "bin", "peak_centric_overlap.py"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("peak_centric_overlap", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start peak-centric TE overlap for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.tsv))
            os.makedirs(sample_outdir, exist_ok=True)

            cmd = [
                "python3", params.script,
                "--peak", input.peak,
                "--te-gtf", params.te_gtf,
                "--output", output.tsv,
                "--bedtools", params.bedtools,
                "--sample-id", wildcards.sample_id,
            ]

            script = receipt_script(f"peak_centric_overlap_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"peak_centric_overlap.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during peak-centric TE overlap for {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"peak-centric TE overlap for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule peak_te_overlap_fig:
    """
    Aggregate per-sample TE subfamily overlap data and generate enrichment plots.
    Default: separate plot per IP:Input pair.
    With Params.peak_te_overlap.combine=true: single combined plot.
    """
    input:
        tsvs = expand(outdir + "/{sid}/{sid}_te_subfamily_overlap.tsv", sid=samples),
    output:
        charts = [outdir + "/te_subfamily_overlap_combined." + fmt for fmt in _formats_peak_te_overlap_fig],
        combined_tsv = outdir + "/te_subfamily_overlap_combined.tsv",
        pair_charts = ([] if (config.get("Params", {}).get("peak_te_overlap", {}).get("combine", False)
                             or not config.get("sample_ip_input_map"))
                       else [outdir + f"/{ip}_vs_{inp}_enrichment." + fmt
                             for ip, inp in config.get("sample_ip_input_map", {}).items()
                             for fmt in _formats_peak_te_overlap_fig]),
        done = touch(outdir + "/.peak_te_overlap_fig.done"),
    log:
        logdir + "/../group/peak_te_overlap/peak_te_overlap.log"
    threads: rule_res("peak_te_overlap_fig").get("threads", 1)
    benchmark: logdir + "/../group/peak_te_overlap/peak_te_overlap.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "peak_te_overlap_fig", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "peak_te_overlap.yaml"
    container:
        sif("peak_te_overlap.yaml", "peak_te_overlap_fig")
    params:
        sample_ip_input_map = config.get("sample_ip_input_map", {}),
        method = config.get("Params", {}).get("peak_te_overlap", {}).get("method", "count"),
        sort_by = config.get("Params", {}).get("peak_te_overlap", {}).get("sort_by", "te_length"),
        top_n = config.get("Params", {}).get("peak_te_overlap", {}).get("top_n", 30),
        combine = config.get("Params", {}).get("peak_te_overlap", {}).get("combine", False),
        formats = _formats_peak_te_overlap_fig,
        dpi = config.get("Params", {}).get("peak_te_overlap", {}).get("peak_te_overlap_fig", {}).get("dpi", 300),
        chart_base = outdir + "/te_subfamily_overlap_combined",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("peak_te_overlap_chart", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start peak-TE overlap chart generation at {current_time}")

            chart_dir = os.path.dirname(str(output.charts[0]))
            os.makedirs(chart_dir, exist_ok=True)

            if params.combine:
                output_target = params.chart_base
            else:
                output_target = chart_dir

            cmd = [
                "python", CHART_SCRIPT,
                "--tsvs", ",".join(input.tsvs),
                "--output", output_target,
                "--combined-tsv", output.combined_tsv,
                "--method", params.method,
                "--sort-by", params.sort_by,
                "--top-n", str(params.top_n),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            if params.combine:
                cmd += ["--combine"]
            if params.sample_ip_input_map:
                pairs = ";".join(f"{ip}:{inp}" for ip, inp in params.sample_ip_input_map.items())
                cmd += ["--ip-input-pairs", pairs]

            script_path = receipt_script(f"peak_te_overlap_chart_{current_time}.sh")
            plain_script = os.path.join(chart_dir, f"peak_te_overlap_chart.sh")
            with open(script_path, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            if not params.combine and params.sample_ip_input_map:
                first_ip = list(params.sample_ip_input_map.keys())[0]
                first_inp = params.sample_ip_input_map[first_ip]
                for fmt, chart_out in zip(params.formats, output.charts):
                    first_chart = os.path.join(chart_dir, f"{first_ip}_vs_{first_inp}_enrichment.{fmt}")
                    if os.path.exists(first_chart) and not os.path.exists(chart_out):
                        os.symlink(first_chart, chart_out)
        except Exception as e:
            rule_logger.error(f"Error during peak-TE overlap chart: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"peak-TE overlap chart generation finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule peak_te_overlap_result:
    """
    Result aggregation rule for subworkflow use rule import.
    """
    input:
        charts = [outdir + "/te_subfamily_overlap_combined." + fmt for fmt in _formats_peak_te_overlap_result],
        peak_centric = expand(outdir + "/{sid}/{sid}_peak_centric_te.tsv", sid=samples),
