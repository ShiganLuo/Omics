include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
bam_dir = config.get("bam_dir") or indir
bam_suffix = config.get("bam_suffix") or ""


rule bwameth_dedup:
    """Per-sample duplicate marking of bwa-meth alignments (samtools markdup)."""
    input:
        bam = bam_dir + "/{sample_id}/{sample_id}" + bam_suffix + ".bam",
    output:
        bam = outdir + "/{sample_id}/{sample_id}.dedup.bam",
        bai = outdir + "/{sample_id}/{sample_id}.dedup.bam.bai",
        report = outdir + "/{sample_id}/{sample_id}.dedup.markdup_stats.txt",
    log:
        logdir + "/{sample_id}/bwameth_dedup.log"
    threads: rule_res("bwameth_dedup").get("threads", 4)
    benchmark: logdir + "/{sample_id}/bwameth_dedup.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bwameth_dedup", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../bwameth.yaml"
    container:
        sif("../bwameth.yaml", "bwameth_dedup")
    params:
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bwameth_dedup", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bwameth_dedup for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bwameth_dedup_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bwameth_dedup_{wildcards.sample_id}.sh")
            cmd = [
                params.samtools, "markdup", "-@", str(threads),
                "-f", str(output.report),
                str(input.bam), str(output.bam),
            ]
            index_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "index", "-@", str(threads), str(output.bam)])
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
                f.write(index_cmd + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bwameth_dedup for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during bwameth_dedup for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bwameth_dedup for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bwameth_dedup_result:
    input:
        bam = expand(outdir + "/{s}/{s}.dedup.bam", s=samples),
        bai = expand(outdir + "/{s}/{s}.dedup.bam.bai", s=samples),
        report = expand(outdir + "/{s}/{s}.dedup.markdup_stats.txt", s=samples),
