include: "../../common/common.smk"


indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
paired_samples = config.get("paired_samples")
single_samples = config.get("single_samples")
BWAMEM2_IDX_SUFFIX = ["0123", "amb", "ann", "bwt.2bit.64", "pac"]

#Mapping with bwa
rule bwaMem2_index:
    input:
        fasta = lambda wildcards: config["genome"][wildcards.genome]["fasta"]
    output:
        index = expand(
            outdir + "/index/{genome}/{genome}.{ext}",
            ext = BWAMEM2_IDX_SUFFIX
        )
    log:
        logdir + "/index/{genome}/bwa_mem2-index.log"
    threads: rule_res("bwaMem2_index").get("threads", 15)
    benchmark: logdir + "/index/{genome}/bwa_mem2-index.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bwaMem2_index", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 64000),
    conda:
        "../bwa-mem2.yaml"
    container:
        sif("../bwa-mem2.yaml", "bwaMem2_index")
    params:
        bwa_mem2 = config.get("Procedure",{}).get("bwaMem2") or "bwa-mem2",
        index_prefix = lambda wildcards: outdir + f"/index/{wildcards.genome}/{wildcards.genome}"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("bwaMem2_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bwa-mem2 index for genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.index[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bwaMem2_index_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"bwaMem2_index.sh")
            cmd = [
                str(params.bwa_mem2), "index",
                "-p", str(params.index_prefix),
                str(input.fasta)
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bwa-mem2 index for genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bwa-mem2 index for genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_bwaMem2_index(wildcards):
    logger.debug(f"[get_bwaMem2_index] called with wildcards: {wildcards}")
    config_index_prefix = config.get('genome',{}).get(wildcards.genome,{}).get("index_prefix") or None
    if config_index_prefix:
        first_file = f"{config_index_prefix}.0123"
        if os.path.exists(first_file):
            return [f"{config_index_prefix}.{ext}" for ext in BWAMEM2_IDX_SUFFIX]
        else:
            logger.debug(f"Config index prefix {config_index_prefix} provided, but does not exist. Falling back to default index path.")
    else:
        logger.debug(f"No config index prefix provided. Using default index path.")
    return [f"{outdir}/index/{wildcards.genome}/{wildcards.genome}.{ext}" for ext in BWAMEM2_IDX_SUFFIX]

def get_alignment_input(wildcards):
    """
    function: Dynamically determines the input file type: paired-end or single-end sequencing.
    Based on the paired_samples and single_samples lists.This function is called in the star_align rule.

    param: 
        wildcards: Snakemake wildcards object containing the sample_id.
        paired_samples = ['sample1', 'sample2', ...]
        single_samples = ['sample3', 'sample4', ...]
    These lists must be defined in the Snakefile or config file.

    return: A list of input file paths for the STAR alignment step. 
    """
    logger.debug(f"[get_alignment_input] called with wildcards: {wildcards}")
    paired_r1 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz"
    paired_r2 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz"
    single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}single.fq.gz"
    
    if wildcards.sample_id in paired_samples:
        logger.debug(f"双端测序：{[paired_r1, paired_r2]}")
        logger.debug(f"双端测序：{[paired_r1, paired_r2]}")
        return [paired_r1, paired_r2]
    elif wildcards.sample_id in single_samples:
        logger.debug(f"单端测序：{[single]}")
        logger.debug(f"单端测序：{[single]}")
        return [single]
    else:
        raise FileNotFoundError(
            f"Missing input files for sample {wildcards.sample_id}\n"
            f"Checked paths:\n- {paired_r1}\n- {paired_r2}\n- {single}"
        )

rule bwaMem2_alignment:
    input:
        fastq = get_alignment_input,
        index = get_bwaMem2_index
    output:
        bam = outdir + "/{genome}/{sample_id}/{sample_id}.bam",
    log:
        logdir + "/{sample_id}/{genome}/bwa_mem2-alignment.txt"
    threads: rule_res("bwaMem2_alignment").get("threads", 15)
    benchmark: logdir + "/{sample_id}/{genome}/bwa_mem2-alignment.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bwaMem2_alignment", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../bwa-mem2.yaml"
    container:
        sif("../bwa-mem2.yaml", "bwaMem2_alignment")
    params:
        bwa_mem2 = config.get("Procedure",{}).get("bwaMem2") or "bwa-mem2",
        samtools = config.get("Procedure",{}).get("samtools") or "samtools",
        index_prefix = lambda wildcards, input: input.index[0].rsplit(".", 1)[0],
        input_params = lambda wildcards, input: \
            f"{input.fastq[0]} {input.fastq[1]}" if len(input.fastq) == 2 else f"{input.fastq[0]}"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("bwaMem2_alignment", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bwa-mem2 alignment for sample {wildcards.sample_id} on genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bwaMem2_alignment_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"bwaMem2_alignment.sh")
            cmd1 = [
                str(params.bwa_mem2), "mem", 
                "-T", "0", 
                "-t", str(threads),
                str(params.index_prefix),
                str(params.input_params),
                "2>>", log_path,
                "|",
                str(params.samtools), "view",
                "-b", "-",
                "2>>", log_path,
                "|",
                str(params.samtools), "sort",
                "-@", str(threads),
                ">", str(output.bam),
            ]
            cmd2 = [
                str(params.samtools), "index",
                "-@", str(threads),
                str(output.bam)
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bwa-mem2 alignment for sample {wildcards.sample_id} on genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bwa-mem2 alignment for sample {wildcards.sample_id} on genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule bwaMemm2_result:
    input:
        bam = outdir + "/{genome}/{sample_id}/{sample_id}.bam"
