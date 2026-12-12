include: "../common/common.smk"


indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])

rule seqprep_merge:
    input:
        read1 = indir + "/{sample_id}/{sample_id}_1.fq.gz",
        read2 = indir + "/{sample_id}/{sample_id}_2.fq.gz"
    output:
        read1 = outdir + "/{sample_id}/{sample_id}_unmerge_1.fastq.gz",
        read2 = outdir + "/{sample_id}/{sample_id}_unmerge_2.fastq.gz",
        read3 = outdir + "/{sample_id}/{sample_id}_reject_1.fastq.gz",
        read4 = outdir + "/{sample_id}/{sample_id}_reject_2.fastq.gz",
        merge = outdir + "/{sample_id}/{sample_id}_merge.fastq.gz",
        report = outdir + "/{sample_id}/{sample_id}_merge.report"
    log:
        logdir + "/{sample_id}/seqprep_merge.log"
    benchmark: logdir + "/{sample_id}/seqprep_merge.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "seqprep_merge", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        seqprep = config.get("Procedure", {}).get("SeqPrep") or "SeqPrep",
        seqkit = config.get("Procedure", {}).get("seqkit") or "seqkit"
    conda:
        "seqprep.yaml"
    container:
        sif("seqprep.yaml", "seqprep_merge")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("seqprep_merge", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start seqprep_merge at {current_time}")
            logger.info(f"Start SeqPrep merge for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"seqprep_merge_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/seqprep_merge.sh")
            cmd_merge = [
                params.seqprep,
                "-f", input.read1,
                "-r", input.read2,
                "-1", output.read1,
                "-2", output.read2,
                "-3", output.read3,
                "-4", output.read4,
                "-s", output.merge,
            ]
            cmd_stats = [
                params.seqkit, "stats", output.merge, ">", output.report
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd_merge) + " 2>> {log}\n")
                f.write(" ".join(cmd_stats) + " 2>> {log}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during seqprep_merge: {e}\n")
            raise RuntimeError(f"Error occurred during seqprep_merge: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"seqprep_merge finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule seqprep_result:
    input:
        merge = outdir + "/{sample_id}/{sample_id}_merge.fastq.gz",
        report = outdir + "/{sample_id}/{sample_id}_merge.report"
