include: "../../common/common.smk"


indir = config.get("indir", "common/4_elements")
outdir = config.get("outdir", "fiberseq_analysis/coactuation")
logdir = config.get("logdir", "log")
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")
env = config.get("env", {})
bam_dir = config.get("bam_dir", "")
bam_suffix = config.get("bam_suffix", ".fiberseq.fire.sorted.bam")
rule fiberseq_coactuation_run:
    """Same-fiber co-actuation of unit pairs (unit merge + CMH null + MAPQ vetting)."""
    input:
        peaks = indir + "/{sample_id}/{sample_id}.fire_peaks.bed",
        fire = indir + "/{sample_id}/{sample_id}.fire.bed.gz",
        msp = indir + "/{sample_id}/{sample_id}.msp.bed.gz",
        nuc = indir + "/{sample_id}/{sample_id}.nuc.bed.gz",
        bam = bam_dir + "/{sample_id}/{sample_id}" + bam_suffix,
    output:
        pairs = outdir + "/{sample_id}/{sample_id}.coactuation_pairs.tsv",
        unit_scan = outdir + "/{sample_id}/{sample_id}.coactuation_unit_scan.tsv",
        hotspots = outdir + "/{sample_id}/{sample_id}.coactuation_hotspots.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.coactuation_summary.tsv",
        coverage_matrix = outdir + "/{sample_id}/{sample_id}.coverage.npz",
        fire_matrix = outdir + "/{sample_id}/{sample_id}.fire.npz",
        units_bed = outdir + "/{sample_id}/{sample_id}.units.bed",
    log:
        logdir + "/{sample_id}/fiberseq_coactuation_run.log"
    threads: rule_res("fiberseq_coactuation").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fiberseq_coactuation_run.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_coactuation", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "fiberseq_coactuation_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/bin/coactuation.py",
        max_distance = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("max_distance", 50000),
        min_fibers = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("min_fibers", 10),
        alpha = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("alpha", 0.05),
        merge_gap = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("merge_gap", 1000),
        mapq_min = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("mapq_min", 20),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_coactuation_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start co-actuation for sample {wildcards.sample_id} at {current_time}")
            rule_logger.info("Executing: " + " ".join(
                shlex.quote(str(x)) for x in [
                    "python", params.script,
                    "-p", str(input.peaks), "-f", str(input.fire),
                    "-s", str(input.msp), "-u", str(input.nuc),
                    "-b", str(input.bam), "-o", str(outdir),
                    "--sample", wildcards.sample_id]))
            sample_outdir = os.path.dirname(str(output.pairs))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_coactuation_run_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"fiberseq_coactuation_run_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-p", str(input.peaks),
                "-f", str(input.fire),
                "-s", str(input.msp),
                "-u", str(input.nuc),
                "-b", str(input.bam),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "-d", str(params.max_distance),
                "-i", str(params.min_fibers),
                "-a", str(params.alpha),
                "-g", str(params.merge_gap),
                "-q", str(params.mapq_min),
                "-l", log_path,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during fiberseq_coactuation_run for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_coactuation_run for {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"co-actuation for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fiberseq_coactuation_result:
    input:
        pairs = expand(outdir + "/{sample_id}/{sample_id}.coactuation_pairs.tsv",
                       sample_id=samples),
        unit_scan = expand(outdir + "/{sample_id}/{sample_id}.coactuation_unit_scan.tsv",
                           sample_id=samples),
        hotspots = expand(outdir + "/{sample_id}/{sample_id}.coactuation_hotspots.tsv",
                          sample_id=samples),
        summary = expand(outdir + "/{sample_id}/{sample_id}.coactuation_summary.tsv",
                         sample_id=samples),
