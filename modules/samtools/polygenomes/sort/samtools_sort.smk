include: "../../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

rule bam_sort:
    input:
        bam = indir + "/{sample_id}/{sample_id}.bam"
    output:
        bam = outdir + "/{genome}/{sample_id}/{sample_id}.bam",
        bai = outdir + "/{genome}/{sample_id}/{sample_id}.bam.bai"
    log:
        logdir + "/{genome}/{sample_id}/samtools_sort.log"
    threads: rule_res("bam_sort").get("threads", 8)
    benchmark: logdir + "/{genome}/{sample_id}/samtools_sort.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bam_sort", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
        io_bandwidth_mb_s = rule_res("bam_sort").get("io_bandwidth_mb_s", 96),
    conda:
        "../../samtools.yaml"
    container:
        sif("../../samtools.yaml", "bam_sort")
    params:
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        fasta = lambda wildcards: config.get("genome", {}).get(wildcards.genome, {}).get("fasta")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bam_sort", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bam_sort at {current_time}")
            logger.info(f"Start samtools sort for sample {wildcards.sample_id} at {current_time}")
            # job-unique sort temp dir (temp-space-cleanup-hardening): concurrent jobs sorting the same genome/sample must never share one -T prefix.
            sort_tmp_dir = job_tmp_dir("bam_sort", outdir, wildcards.genome, wildcards.sample_id)
            shutil.rmtree(sort_tmp_dir, ignore_errors=True)
            os.makedirs(sort_tmp_dir, exist_ok=True)
            sort_tmp_prefix = os.path.join(sort_tmp_dir, wildcards.sample_id)
            cmd1 = [
                params.samtools,
                "sort",
                "-@",
                str(threads),
                "-T",
                sort_tmp_prefix,
                "-o",
                output.bam,
                input.bam
            ]
            cmd2 = [
                params.samtools,
                "index",
                "-@",
                str(threads),
                output.bam,
                output.bai
            ]
            script = receipt_script(f"samtools_sort_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"samtools_sort.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bam_sort: {e}\n")
            raise RuntimeError(f"Error occurred during bam_sort: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bam_sort finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule samtools_sort_index_result:
    input:
        bam = outdir + "/{genome}/{sample_id}/{sample_id}.bam",
        bai = outdir + "/{genome}/{sample_id}/{sample_id}.bam.bai"
