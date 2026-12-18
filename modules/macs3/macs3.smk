include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
indir = config.get("indir") or "input"
ip_samples = config.get("ip_samples", [])
input_samples = config.get("input_samples", [])
sample_ip_input_map = config.get("sample_ip_input_map", {})
bam_substring = config.get("bam_substring", "sorted_markdup.bam")
MODULE_DIR = os.path.join(config.get("ROOT_DIR") or ".", "modules", "macs3")
CUTOFF_SCRIPT = os.path.join(MODULE_DIR, "bin", "plot_cutoff_analysis.py")

_formats_macs3_cutoff_plot = config.get("Params", {}).get("macs3", {}).get("macs3_cutoff_plot", {}).get("formats") or ["png"]
if isinstance(_formats_macs3_cutoff_plot, str):
    _formats_macs3_cutoff_plot = [_formats_macs3_cutoff_plot]
_formats_macs3_result = config.get("Params", {}).get("macs3", {}).get("macs3_cutoff_plot", {}).get("formats") or ["png"]
if isinstance(_formats_macs3_result, str):
    _formats_macs3_result = [_formats_macs3_result]

def get_macs3_input(wildcards):
    """
    Get treatment (IP) and optional control (Input) BAM files for MACS3.
    sample_ip_input_map: dict mapping IP sample_id -> input sample_id (or None)
    """
    bam_treatment = os.path.join(indir,f"{wildcards.sample_id}/{wildcards.sample_id}.{bam_substring}")
    
    input_sample = sample_ip_input_map.get(wildcards.sample_id)
    if input_sample:
        bam_control = os.path.join(indir,f"{input_sample}/{input_sample}.{bam_substring}")
        return {
            "bam_treatment": bam_treatment,
            "bam_control": bam_control
        }
    
    return {"bam_treatment": bam_treatment}

rule macs3_callpeak:
    """
    MACS3 peak calling for ChIP-seq/DIP-seq data.
    Supports both with-control and without-control modes.
    """
    input:
        unpack(get_macs3_input)
    output:
        narrow_peak = outdir + "/{sample_id}/{sample_id}_peaks.narrowPeak",
        summits = outdir + "/{sample_id}/{sample_id}_summits.bed",
        narrow_xls = outdir + "/{sample_id}/{sample_id}_peaks.xls",
        narrow_cutoff = outdir + "/{sample_id}/{sample_id}_cutoff_analysis.txt",
        broad_peak = outdir + "/{sample_id}/{sample_id}_broad_peaks.broadPeak",
        broad_xls = outdir + "/{sample_id}/{sample_id}_broad_peaks.xls",
        broad_cutoff = outdir + "/{sample_id}/{sample_id}_broad_cutoff_analysis.txt"
    log:
        logdir + "/{sample_id}/macs3.log"
    threads: rule_res("macs3_callpeak").get("threads", 4)
    benchmark: logdir + "/{sample_id}/macs3.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "macs3_callpeak", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "macs3.yaml"
    container:
        sif("macs3.yaml", "macs3_callpeak")
    params:
        macs3 = config.get("Procedure", {}).get("macs3") or "macs3",
        name = lambda wildcards: wildcards.sample_id,
        bw = config.get("Params", {}).get("macs3", {}).get("bw") or 200,
        pvalue = config.get("Params", {}).get("macs3", {}).get("pvalue") or "1e-5",
        genome_size = config.get("Params", {}).get("macs3", {}).get("genome_size") or "mm",
        seed = 2346,
        broad_cutoff = config.get("Params",{}).get("macs3", {}).get("broad_cutoff") or "0.1",
        nomodel = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("nomodel", False),
        shift = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("shift", None),
        extsize = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("extsize", None),
        format = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("format", None),
        keep_dup = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("keep_dup", None),
        call_summits = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("call_summits", False),
        spmr = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("spmr", False),
        no_model_bw = config.get("Params", {}).get("macs3", {}).get("macs3_callpeak", {}).get("no_model_bw", False)
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("macs3_callpeak",log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start macs3 call peak for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.narrow_peak))
            script = receipt_script(f"macs3_callpeak_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"macs3_callpeak.sh")
            cmd = [params.macs3, "callpeak"]
            if not (params.nomodel and params.no_model_bw):
                cmd += ["--bw", str(params.bw)]
            cmd += [
                "-p", str(params.pvalue),
                "-g", str(params.genome_size),
                "--outdir", sample_outdir,
                "--name", params.name,
                "--seed", str(params.seed),
                "-t", input.bam_treatment
            ]
            if hasattr(input, "bam_control") and input.bam_control:
                rule_logger.info(f"Using control BAM: {input.bam_control}")
                cmd += ["-c", input.bam_control]
            cmd.append("--cutoff-analysis")
            if params.nomodel:
                cmd.append("--nomodel")
            if params.shift is not None:
                cmd += ["--shift", str(params.shift)]
            if params.extsize is not None:
                cmd += ["--extsize", str(params.extsize)]
            if params.format is not None:
                cmd += ["-f", str(params.format)]
            if params.keep_dup is not None:
                cmd += ["--keep-dup", str(params.keep_dup)]
            if params.call_summits:
                cmd.append("--call-summits")
            if params.spmr:
                cmd.append("--SPMR")
            broad_name = f"{params.name}_broad"
            broad_cmd = [
                params.macs3, "callpeak",
                "--broad", "--broad-cutoff", str(params.broad_cutoff),
                "--bw", str(params.bw),
                "-p", str(params.pvalue),
                "-g", str(params.genome_size),
                "--outdir", sample_outdir,
                "--name", broad_name,
                "--seed", str(params.seed),
                "-t", input.bam_treatment
            ]
            if hasattr(input, "bam_control") and input.bam_control:
                broad_cmd += ["-c", input.bam_control]
            broad_cmd.append("--cutoff-analysis")
            if params.format is not None:
                broad_cmd += ["-f", str(params.format)]
            if params.keep_dup is not None:
                broad_cmd += ["--keep-dup", str(params.keep_dup)]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write("set -e\n")
                f.write(" ".join(cmd) + "\n")
                f.write(" ".join(broad_cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during macs3 for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred during macs3 for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"macs3 call peak for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule macs3_cutoff_plot:
    """
    Plot combined MACS3 cutoff analysis curve for all IP samples.
    """
    input:
        cutoffs = expand(outdir + "/{sample_id}/{sample_id}_cutoff_analysis.txt", sample_id=ip_samples),
    output:
        plots = [outdir + "/cutoff_analysis." + fmt for fmt in _formats_macs3_cutoff_plot],
    log:
        logdir + "/../group/macs3/macs3_cutoff_plot.log"
    threads: rule_res("macs3_cutoff_plot").get("threads", 1)
    benchmark: logdir + "/../group/macs3/macs3_cutoff_plot.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "macs3_cutoff_plot", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "macs3.yaml"
    container:
        sif("macs3.yaml", "macs3_cutoff_plot")
    params:
        formats = _formats_macs3_cutoff_plot,
        dpi = config.get("Params", {}).get("macs3", {}).get("macs3_cutoff_plot", {}).get("dpi", 300),
        out_base = outdir + "/cutoff_analysis",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("macs3_cutoff_plot", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cutoff plot for {ip_samples} at {current_time}")

            cmd = ["python", CUTOFF_SCRIPT]
            for path, name in zip(input.cutoffs, ip_samples):
                cmd += ["--input-files", path, "--sample-names", name]
            cmd += ["--output", params.out_base]
            cmd += ["--dpi", str(params.dpi)]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]

            plot_dir = os.path.dirname(str(output.plots[0]))
            os.makedirs(plot_dir, exist_ok=True)
            script = receipt_script(f"plot_cutoff_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(plot_dir, f"plot_cutoff.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during cutoff plot: {e}")
            raise RuntimeError(f"Error during macs3 cutoff plot: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cutoff plot for {ip_samples} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule macs3_result:
    """
    Result aggregation rule for subworkflow use rule import.
    """
    input:
        narrow_peak = outdir + "/{sample_id}/{sample_id}_peaks.narrowPeak",
        summits = outdir + "/{sample_id}/{sample_id}_summits.bed",
        narrow_xls = outdir + "/{sample_id}/{sample_id}_peaks.xls",
        narrow_cutoff = outdir + "/{sample_id}/{sample_id}_cutoff_analysis.txt",
        broad_peak = outdir + "/{sample_id}/{sample_id}_broad_peaks.broadPeak",
        broad_xls = outdir + "/{sample_id}/{sample_id}_broad_peaks.xls",
        broad_cutoff = outdir + "/{sample_id}/{sample_id}_broad_cutoff_analysis.txt",
        plots = [outdir + "/cutoff_analysis." + fmt for fmt in _formats_macs3_result]
