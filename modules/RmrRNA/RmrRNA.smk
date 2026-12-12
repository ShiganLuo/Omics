include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
rule extract_rRNA:
    input:
        fasta = config.get('genome', {}).get('fasta'),
        gtf = config.get('genome', {}).get('gtf')
    output:
        rRNA_fasta = outdir + "/rRNA.fasta"
    log:
        logdir + "/../group/RmrRNA/extract_rRNA.log"
    threads: rule_res("extract_rRNA").get("threads", 2)
    benchmark: logdir + "/../group/RmrRNA/extract_rRNA.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "extract_rRNA", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        extract_rRNA_script = os.path.join(ROOT_DIR, "modules/RmrRNA/bin/extract_rRNA.py")
    conda:
        "RmrRNA.yaml"
    container:
        sif("RmrRNA.yaml", "extract_rRNA")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("extract_rRNA", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            rule_logger.info(f"Start extract_rRNA at {current_time}")
            script = receipt_script(f"extract_rRNA_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{outdir}/extract_rRNA.sh"
            cmd = ["python", params.extract_rRNA_script, 
                    "--fasta", input.fasta, 
                    "--gtf", input.gtf, 
                    "--output", output.rRNA_fasta,
                    "--threads", str(threads)
                    ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during extract_rRNA: {e}\n")
            raise RuntimeError(f"Error occurred during extract_rRNA: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"extract_rRNA finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")