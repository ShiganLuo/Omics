include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
def get_input_for_extract_rRNA(wildcards):
    """Dynamically determines the input fasta and gtf files for extract_rRNA based on the genome."""
    logger.info(f"[get_input_for_extract_rRNA] called with wildcards: {wildcards}")
    in_dict = {}
    fasta = config.get('genomes', {}).get('references', {}).get(wildcards.genome, {}).get('fasta')
    gtf = config.get('genomes', {}).get('references', {}).get(wildcards.genome, {}).get('gtf')
    if not fasta or not os.path.exists(fasta):
        logger.error(f"Fasta file for genome {wildcards.genome} not found in config or does not exist")
        raise ValueError(f"Fasta file for genome {wildcards.genome} not found in config or does not exist")
    if not gtf or not os.path.exists(gtf):
        logger.error(f"GTF file for genome {wildcards.genome} not found in config or does not exist")
        raise ValueError(f"GTF file for genome {wildcards.genome} not found in config or does not exist")
    in_dict['fasta'] = fasta
    in_dict['gtf'] = gtf
    return in_dict
rule extract_rRNA:
    input:
        unpack(get_input_for_extract_rRNA)
    output:
        rRNA_fasta = outdir + "/{genome}/rRNA.fasta"
    log:
        logdir + "/RmrRNA/{genome}/extract_rRNA.log"
    threads: rule_res("extract_rRNA").get("threads", 2)
    benchmark: logdir + "/RmrRNA/{genome}/extract_rRNA.benchmark.tsv",
    resources:
        mem_mb=rule_res("extract_rRNA").get("mem_mb", 8000),
    params:
        extract_rRNA_script = os.path.join(ROOT_DIR, "modules/RmrRNA/bin/extract_rRNA.py")
    conda:
        "../RmrRNA.yaml"
    container:
        sif("../RmrRNA.yaml", "extract_rRNA")
    run:
        log_path = str(log)
        start_ts = time.time()
        try:
            open(log_path,'a').close()
            rule_logger = setup_logger("extract_rRNA", log_file=log_path)
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            script = receipt_script(f"extract_rRNA.{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{outdir}/{wildcards.genome}/extract_rRNA.sh"
            cmd = ["python", params.extract_rRNA_script, 
                    "--fasta", input.fasta, 
                    "--gtf", input.gtf, 
                    "--output", output.rRNA_fasta,
                    "--threads", str(threads)
                    ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during extract_rRNA for genome {wildcards.genome}: {e}")
            raise RuntimeError(f"extract_rRNA failed for genome {wildcards.genome}: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"extract_rRNA finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
