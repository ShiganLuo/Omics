include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
bam_suffix = config.get("Params", {}).get("tssenrich", {}).get("bam_suffix", "")

_formats = config.get("Params", {}).get("tssenrich", {}).get("formats") or ["png", "svg"]
if isinstance(_formats, str):
    _formats = [_formats]


def _tss_matrix_inputs(wildcards):
    """Declare the input BAM and TSS BED; fail fast when tss_bed is unset."""
    bed = config.get("genome", {}).get("tss_bed")
    if not bed:
        raise ValueError(
            "Missing TSS BED for tssenrich: set 'genome.tss_bed' in the "
            "workflow config JSON, then rerun."
        )
    return {
        "bam": indir + f"/{wildcards.sample_id}/{wildcards.sample_id}" + bam_suffix + ".bam",
        "tss_bed": bed,
    }


rule tss_matrix:
    """Build a per-sample TSS signal matrix: bamCoverage (BAM -> bigWig)
    then computeMatrix reference-point (bigWig -> matrix.gz)."""
    input:
        unpack(_tss_matrix_inputs),
    output:
        matrix = outdir + "/{sample_id}/{sample_id}.matrix.gz",
    log:
        logdir + "/{sample_id}/tss_matrix.log"
    threads: rule_res("tss_matrix").get("threads", 4)
    benchmark: logdir + "/{sample_id}/tss_matrix.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tss_matrix", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "tssenrich.yaml"
    container:
        sif("deeptools.yaml", "tss_matrix")
    params:
        script = os.path.join(ROOT_DIR, "modules", "tssenrich", "bin", "tss_matrix.py"),
        bam_coverage = config.get("Procedure", {}).get("bamCoverage") or "bamCoverage",
        compute_matrix = config.get("Procedure", {}).get("computeMatrix") or "computeMatrix",
        upstream = config.get("Params", {}).get("tssenrich", {}).get("upstream", 2000),
        downstream = config.get("Params", {}).get("tssenrich", {}).get("downstream", 2000),
        binSize = config.get("Params", {}).get("tssenrich", {}).get("binSize", 10),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tss_matrix", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tss_matrix for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.matrix))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"tss_matrix_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"tss_matrix_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "--bam", str(input.bam),
                "--tss-bed", str(input.tss_bed),
                "--out", str(output.matrix),
                "--upstream", str(params.upstream),
                "--downstream", str(params.downstream),
                "--bin-size", str(params.binSize),
                "--threads", str(threads),
                "--bam-coverage", params.bam_coverage,
                "--compute-matrix", params.compute_matrix,
            ]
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
            rule_logger.error(f"Error occurred during tss_matrix for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during tss_matrix for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tss_matrix for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tss_score:
    """Aggregate per-sample TSS matrices into TSSe scores, a per-bin
    profile table, and multi-format profile figures."""
    input:
        matrices = expand(outdir + "/{sample_id}/{sample_id}.matrix.gz", sample_id=samples),
    output:
        tsv = outdir + "/TSSenrichment.tsv",
        profile = outdir + "/TSSenrichment_profile.tsv",
        plots = [outdir + "/TSSenrichment." + fmt for fmt in _formats],
    log:
        logdir_combine + "/tssenrich/tss_score.log"
    threads: rule_res("tss_score").get("threads", 1)
    benchmark: logdir_combine + "/tssenrich/tss_score.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tss_score", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "tssenrich.yaml"
    container:
        sif("fragment_size.yaml", "tss_score")
    params:
        script = os.path.join(ROOT_DIR, "modules", "tssenrich", "bin", "tss_enrich.py"),
        formats = _formats,
        dpi = config.get("Params", {}).get("tssenrich", {}).get("dpi", 300),
        upstream = config.get("Params", {}).get("tssenrich", {}).get("upstream", 2000),
        downstream = config.get("Params", {}).get("tssenrich", {}).get("downstream", 2000),
        binSize = config.get("Params", {}).get("tssenrich", {}).get("binSize", 10),
        out_plot_base = outdir + "/TSSenrichment",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tss_score", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tss_score at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"tss_score_{current_time}.sh")
            plain_script = os.path.join(outdir, "tss_score.sh")
            cmd = [
                "python", params.script,
                "--matrices", *[str(m) for m in input.matrices],
                "--out-tsv", str(output.tsv),
                "--out-profile", str(output.profile),
                "--out-plot-base", params.out_plot_base,
                "--dpi", str(params.dpi),
                "--upstream", str(params.upstream),
                "--downstream", str(params.downstream),
                "--bin-size", str(params.binSize),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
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
            rule_logger.error(f"Error occurred during tss_score: {e}\n")
            raise RuntimeError(f"Error occurred during tss_score: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tss_score finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tssenrich_result:
    """Result aggregation rule for subworkflow use rule import."""
    input:
        tsv = outdir + "/TSSenrichment.tsv",
        profile = outdir + "/TSSenrichment_profile.tsv",
        plots = [outdir + "/TSSenrichment." + fmt for fmt in _formats],
