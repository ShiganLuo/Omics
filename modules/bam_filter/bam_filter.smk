include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
bam_suffix = config.get("bam_suffix", "")
ROOT_DIR = config.get("ROOT_DIR") or "."


def _bam_filter_inputs(wildcards):
    """Declare the input BAM and, when present, its .bai sidecar."""
    bam = indir + f"/{wildcards.sample_id}/{wildcards.sample_id}" + bam_suffix + ".bam"
    files = {"bam": bam}
    bai = bam + ".bai"
    if os.path.exists(bai):
        files["bai"] = bai
    return files


rule bam_filter:
    """Filter a BAM with samtools view (MAPQ + flags + contig keep-list),
    sort and index the result, and append a mapped-read stats line."""
    input:
        unpack(_bam_filter_inputs),
    output:
        bam = outdir + "/{sample_id}/{sample_id}" + config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("out_suffix", ".filtered") + ".bam",
        bai = outdir + "/{sample_id}/{sample_id}" + config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("out_suffix", ".filtered") + ".bam.bai",
    log:
        logdir + "/{sample_id}/bam_filter.log"
    threads: rule_res("bam_filter").get("threads", 4)
    benchmark: logdir + "/{sample_id}/bam_filter.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bam_filter", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "bam_filter.yaml"
    container:
        sif("samtools.yaml", "bam_filter")
    params:
        script = os.path.join(ROOT_DIR, "modules", "bam_filter", "bin", "bam_filter.py"),
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        filters = config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("filters", "-F 1804 -f 2"),
        mapq = config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("mapq", 30),
        remove_chrs = config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("remove_chrs", ["chrM", "MT"]),
        stats = outdir + "/filter_stats.tsv",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bam_filter", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bam_filter for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bam_filter_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bam_filter_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "--bam", str(input.bam),
                "--out", str(output.bam),
                "--stats", params.stats,
                "--sample-id", wildcards.sample_id,
                "--filters", params.filters,
                "--mapq", str(params.mapq),
                "--samtools", params.samtools,
                "--threads", str(threads),
            ]
            if params.remove_chrs:
                cmd += ["--remove-chrs"] + [str(c) for c in params.remove_chrs]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bam_filter for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during bam_filter for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bam_filter for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bam_filter_result:
    """Result aggregation rule for subworkflow use rule import."""
    input:
        bams = expand(outdir + "/{sample_id}/{sample_id}" + config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("out_suffix", ".filtered") + ".bam", sample_id=samples),
        bais = expand(outdir + "/{sample_id}/{sample_id}" + config.get("Params", {}).get("bam_filter", {}).get("bam_filter", {}).get("out_suffix", ".filtered") + ".bam.bai", sample_id=samples),
    output:
        stats = outdir + "/filter_stats.tsv",
    run:
        if not os.path.exists(output.stats) or os.path.getsize(output.stats) == 0:
            with open(output.stats, "w") as fh:
                fh.write("sample_id\tmapped_before\tmapped_after\n")
