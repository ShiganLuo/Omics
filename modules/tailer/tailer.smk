include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
paired_samples = config.get("paired_samples", [])
single_samples = config.get("single_samples", [])
gtf = config.get("genome", {}).get("gtf")

rule tailer_global:
    input:
        bam = indir + "/{sample_id}/{sample_id}.bam",
        bai = indir + "/{sample_id}/{sample_id}.bam.bai",
    output:
        tail = outdir + "/{sample_id}/{sample_id}_tail.csv",
    log:
        logdir + "/{sample_id}/tailer.log"
    threads: rule_res("tailer_global").get("threads", 1)
    benchmark: logdir + "/{sample_id}/tailer.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tailer_global", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "tailer.yaml"
    container:
        sif("tailer.yaml", "tailer_global")
    params:
        gtf = gtf,
        read_num = config.get("Params", {}).get("tailer", {}).get("tailer_global", {}).get("read") or 2,
        threshold = config.get("Params", {}).get("tailer", {}).get("tailer_global", {}).get("threshold") or 100,
        rev_comp = "--rev_comp" if config.get("Params", {}).get("tailer", {}).get("tailer_global", {}).get("rev_comp", False) else "",
        Tailer = config.get("Procedure", {}).get("tailer") or config.get("Procedure", {}).get("Tailer") or "Tailer"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("tailer_global", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tailer_global for sample {wildcards.sample_id} at {current_time}")

            outdir_tail = os.path.dirname(str(output.tail))
            os.makedirs(outdir_tail, exist_ok=True)
            generated_tail = os.path.join(os.path.dirname(str(input.bam)), f"{wildcards.sample_id}_tail.csv")
            if os.path.exists(generated_tail):
                os.remove(generated_tail)

            cmd = f"{params.Tailer} -a {params.gtf} -read {params.read_num} -t {params.threshold} {params.rev_comp} {input.bam} >> {log_path} 2>&1"
            rule_logger.info(f"Running: {cmd}")
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(cmd)
                if not os.path.exists(generated_tail):
                    raise FileNotFoundError(
                        f"Tailer finished but did not create expected file: {generated_tail}"
                    )
                shutil.copy2(generated_tail, output.tail)

            rule_logger.info(f"tailer_global completed for sample {wildcards.sample_id}")
        except Exception as e:
            rule_logger.error(f"Error occurred during tailer_global for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tailer_global finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
