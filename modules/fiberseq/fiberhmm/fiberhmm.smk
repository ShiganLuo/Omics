include: "../../common/common.smk"

outdir = config.get("outdir") or "fiberseq_analysis/fiberhmm"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."

params_fh = config.get("Params", {}).get("fiberseq_fiberhmm", {}) or {}
call_p = params_fh.get("fiberhmm_call", {}) or {}
extract_p = params_fh.get("fiberhmm_extract", {}) or {}

TRACK_TYPES = ("nucleosome", "msp", "tf", "m6a")
TRACK_FLAGS = {
    "nucleosome": "--nucleosome",
    "msp": "--msp",
    "tf": "--tf",
    "m6a": "--m6a",
}


def _fiberhmm_bam(wildcards):
    """Aligned Fiber-seq BAM for one sample (config inputs.fiberhmm.bam)."""
    bams = config.get("inputs", {}).get("fiberhmm", {}).get("bam", {}) or {}
    bam = bams.get(wildcards.sample_id)
    return _require(bam, "inputs.fiberhmm.bam." + wildcards.sample_id,
                    tool="fiberhmm")


rule fiberhmm_call:
    """FiberHMM per-read footprint calling (HMM + nuc/TF recall) on the
    aligned Fiber-seq BAM, with the bounded QC report."""
    input:
        bam = _fiberhmm_bam,
    output:
        bam = outdir + "/{sample_id}/{sample_id}.fiberhmm.bam",
        bai = outdir + "/{sample_id}/{sample_id}.fiberhmm.bam.bai",
        qc_tsv = outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.tsv",
        qc_json = outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.json",
        qc_curves = outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.curves.json",
        qc_png = outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.png",
        qc_pdf = outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.pdf",
    log:
        logdir + "/{sample_id}/fiberhmm_call.log"
    threads: rule_res("fiberhmm_call").get("threads", 16)
    benchmark: logdir + "/{sample_id}/fiberhmm_call.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberhmm_call", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "fiberhmm.yaml"
    container:
        sif("fiberhmm.yaml", "fiberhmm_call")
    params:
        p = call_p,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberhmm_call", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start FiberHMM call for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberhmm_call_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"fiberhmm_call_{wildcards.sample_id}.sh")
            p = params.p
            cmd = [
                "fiberhmm-call",
                "-i", str(input.bam),
                "-o", str(output.bam),
                "--enzyme", str(p.get("enzyme", "hia5")),
                "--seq", str(p.get("seq", "pacbio")),
                "-c", str(threads),
                "--min-read-length", str(p.get("min_read_length", 1000)),
                "--min-mapq", str(p.get("min_mapq", 0)),
            ]
            if p.get("region_parallel", True):
                cmd += ["--region-parallel",
                        "--region-size", str(p.get("region_size", 10000000))]
            if p.get("skip_scaffolds", False):
                cmd += ["--skip-scaffolds"]
            if p.get("prob_threshold") is not None:
                cmd += ["--prob-threshold", str(p.get("prob_threshold"))]
            if p.get("legacy_tags", False):
                cmd += ["--legacy-tags"]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write("export FIBERHMM_NO_UPDATE_CHECK=1\n")
                f.write(f"export NUMBA_CACHE_DIR=\"${{TMPDIR:-/tmp}}/fiberhmm_numba_{wildcards.sample_id}\"\n")
                f.write(f"export MPLCONFIGDIR=\"${{TMPDIR:-/tmp}}/fiberhmm_mpl_{wildcards.sample_id}\"\n")
                f.write("mkdir -p \"$NUMBA_CACHE_DIR\" \"$MPLCONFIGDIR\"\n")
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
            rule_logger.error(f"Error occurred during fiberhmm_call for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberhmm_call for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FiberHMM call for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule fiberhmm_extract:
    """Per-feature BED12 tracks (nucleosome / msp / tf / m6a) from the
    FiberHMM-called BAM, bgzipped; one file per feature type."""
    input:
        bam = outdir + "/{sample_id}/{sample_id}.fiberhmm.bam",
        bai = outdir + "/{sample_id}/{sample_id}.fiberhmm.bam.bai",
    output:
        nuc = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_nucleosome.bed.gz",
        msp = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_msp.bed.gz",
        tf = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_tf.bed.gz",
        m6a = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_m6a.bed.gz",
    log:
        logdir + "/{sample_id}/fiberhmm_extract.log"
    threads: rule_res("fiberhmm_extract").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fiberhmm_extract.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberhmm_extract", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "fiberhmm.yaml"
    container:
        sif("fiberhmm.yaml", "fiberhmm_extract")
    params:
        p = extract_p,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberhmm_extract", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start FiberHMM extract for sample {wildcards.sample_id} at {current_time}")
            tracks_dir = os.path.dirname(str(output.nuc))
            os.makedirs(tracks_dir, exist_ok=True)
            script = receipt_script(f"fiberhmm_extract_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(tracks_dir, f"fiberhmm_extract_{wildcards.sample_id}.sh")
            p = params.p
            cmd = [
                "fiberhmm-extract",
                "-i", str(input.bam),
                "-o", tracks_dir,
                "-c", str(threads),
                "--bed-only",
                "--min-tq", str(p.get("min_tq", 50)),
                "--min-mapq", str(p.get("min_mapq", 0)),
            ]
            for track in TRACK_TYPES:
                cmd.append(TRACK_FLAGS[track])
            if p.get("prob_threshold") is not None:
                cmd += ["--prob-threshold", str(p.get("prob_threshold"))]
            if p.get("block_scores", False):
                cmd += ["--block-scores"]
            stem = f"{wildcards.sample_id}.fiberhmm"
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write("export FIBERHMM_NO_UPDATE_CHECK=1\n")
                f.write(f"export NUMBA_CACHE_DIR=\"${{TMPDIR:-/tmp}}/fiberhmm_numba_{wildcards.sample_id}\"\n")
                f.write(f"export MPLCONFIGDIR=\"${{TMPDIR:-/tmp}}/fiberhmm_mpl_{wildcards.sample_id}\"\n")
                f.write("mkdir -p \"$NUMBA_CACHE_DIR\" \"$MPLCONFIGDIR\"\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
                f.write("for t in " + " ".join(TRACK_TYPES) + "; do\n")
                f.write(f"  bed=\"{tracks_dir}/{stem}_${{t}}.bed\"\n")
                f.write(f"  gz=\"{tracks_dir}/{stem}_${{t}}.bed.gz\"\n")
                f.write("  if [ -s \"$bed\" ]; then\n")
                f.write(f"    bgzip -@ {threads} -f -c \"$bed\" > \"$gz\"\n")
                f.write("    rm -f \"$bed\"\n")
                f.write("  else\n")
                f.write("    bgzip -f -c /dev/null > \"$gz\"\n")
                f.write("  fi\n")
                f.write("done\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during fiberhmm_extract for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberhmm_extract for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FiberHMM extract for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule fiberhmm_result:
    input:
        bams = expand(
            outdir + "/{sample_id}/{sample_id}.fiberhmm.bam", sample_id=samples),
        bais = expand(
            outdir + "/{sample_id}/{sample_id}.fiberhmm.bam.bai", sample_id=samples),
        qc_tsv = expand(
            outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.tsv", sample_id=samples),
        qc_json = expand(
            outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.json", sample_id=samples),
        qc_curves = expand(
            outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.curves.json", sample_id=samples),
        qc_png = expand(
            outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.png", sample_id=samples),
        qc_pdf = expand(
            outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.pdf", sample_id=samples),
        tracks = expand(
            [outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_" + t + ".bed.gz"
             for t in TRACK_TYPES],
            sample_id=samples),
