include: "../../common/common.smk"

indir= config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine") or "log/group"

genome_paired_samples = config.get("genome_paired_samples") or {}
genome_single_samples = config.get("genome_single_samples") or {}

BOWTIE2_IDX_SUFFIX = ["1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2"]

def get_input_for_bowtie2_index(wildcards):
    """Dynamically determines the input fasta file for bowtie2 index based on the genome."""
    logger.debug(f"[get_input_for_bowtie2_index] called with wildcards: {wildcards}")
    fasta = config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('fasta')
    if not fasta:
        logger.error(f"Fasta file for genome {wildcards.genome} not found in config")
        raise ValueError(f"Fasta file for genome {wildcards.genome} not found in config")
    return fasta
rule bowtie2_index:
    input:
        fasta = get_input_for_bowtie2_index
    output:
        b1 = outdir + "/index/{genome}/{genome}.1.bt2",
        b2 = outdir + "/index/{genome}/{genome}.2.bt2",
        b3 = outdir + "/index/{genome}/{genome}.3.bt2",
        b4 = outdir + "/index/{genome}/{genome}.4.bt2",
        br1 = outdir + "/index/{genome}/{genome}.rev.1.bt2",
        br2 = outdir + "/index/{genome}/{genome}.rev.2.bt2"
    log:
        logdir + "/index/{genome}/bowtie2_index.log"
    threads: rule_res("bowtie2_index").get("threads", 12)
    benchmark: logdir + "/index/{genome}/bowtie2_index.benchmark.tsv",
    resources:
        mem_mb=rule_res("bowtie2_index").get("mem_mb", 8000),
    params:
        bowtie2_build = config.get('Procedure',{}).get('bowtie2-build') or 'bowtie2-build',
        index_prefix = lambda wildcards: outdir + f"/index/{wildcards.genome}/{wildcards.genome}"
    conda:
        "../bowtie2.yaml"
    container:
        sif("../bowtie2.yaml", "bowtie2_index")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("bowtie2_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            rule_logger.info(f"Start bowtie2 index for genome {wildcards.genome} at {current_time}")
            script = receipt_script(f"bowtie2_index.{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{outdir}/index/{wildcards.genome}/bowtie2_index.sh"
            cmd = [params.bowtie2_build, 
                    "--threads", str(threads), 
                    input.fasta, 
                    params.index_prefix
                    ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bowtie2 index for genome {wildcards.genome}, error: {e}\n")
            raise RuntimeError(f"Error occurred during bowtie2 index for genome {wildcards.genome}, error: {e}, please check the {log_path} file for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bowtie2 index for genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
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
    single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"

    if wildcards.sample_id in genome_paired_samples.get(wildcards.genome, []):
        logger.debug(f"双端测序：{[paired_r1, paired_r2]}")
        return [paired_r1, paired_r2]
    elif wildcards.sample_id in genome_single_samples.get(wildcards.genome, []):
        logger.debug(f"单端测序：{[single]}")
        return [single]
    else:
        raise FileNotFoundError(
            f"Missing input files for sample {wildcards.sample_id}\n"
            f"Checked paths:\n- {paired_r1}\n- {paired_r2}\n- {single}"
        )

def get_bowtie2_index(wildcards):
    logger.debug(f"[get_bowtie2_index] called with wildcards: {wildcards}")
    config_index_prefix = config.get('genome',{}).get("references", {}).get(wildcards.genome,{}).get("index_prefix") or None
    if config_index_prefix:
        first_file = f"{config_index_prefix}.1.bt2"
        if os.path.exists(first_file):
            return [f"{config_index_prefix}.{ext}" for ext in BOWTIE2_IDX_SUFFIX]
        else:
            logger.debug(f"Config index prefix {config_index_prefix} provided, but does not exist. Falling back to default index path.")
    else:
        logger.debug(f"No config index prefix provided. Using default index path.")
    return [f"{outdir}/index/{wildcards.genome}/{wildcards.genome}.{ext}" for ext in BOWTIE2_IDX_SUFFIX]

rule bowtie2_align_paired:
    input:
        fastq1 = indir + "/{sample_id}/{sample_id}_1.fq.gz",
        fastq2 = indir + "/{sample_id}/{sample_id}_2.fq.gz",
        index = get_bowtie2_index
    output:
        bam = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.bam", "bowtie2"),
        metrics = outdir + "/{genome}/{sample_id}/{sample_id}_bowtie2_metrics.txt",
        unmapped1 = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}_unmapped_1.fq.gz", "bowtie2"),
        unmapped2 = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}_unmapped_2.fq.gz", "bowtie2")
    log:
        logdir + "/{sample_id}/{genome}/bowtie2_align.log"
    threads: rule_res("bowtie2_align_paired").get("threads", 8)
    benchmark: logdir + "/{sample_id}/{genome}/bowtie2_align.benchmark.tsv",
    resources:
        mem_mb=rule_res("bowtie2_align_paired").get("mem_mb", 16000),
        io_bandwidth_mb_s=rule_res("bowtie2_align_paired").get("io_bandwidth_mb_s", 3),
    params:
        bowtie2 = config.get('Procedure',{}).get('bowtie2') or 'bowtie2',
        index_prefix = lambda wildcards, input: input.index[0].split(".1.bt2")[0],
        unmapped_prefix = outdir + "/{genome}/{sample_id}/{sample_id}_unmapped",
        sam_append_comment = config.get("Params", {}).get("bowtie2", {}).get("bowtie2_align_paired", {}).get("sam-append-comment", False)
    conda:
        "../bowtie2.yaml"
    container:
        sif("../bowtie2.yaml", "bowtie2_align_paired")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("bowtie2_align_paired", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            rule_logger.info(f"Start bowtie2_align_paired for sample {wildcards.sample_id} on genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            script = receipt_script(f"bowtie2_align_{wildcards.genome}_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/bowtie2_align.sh"
            cmd1 = [params.bowtie2, 
                    "-x", params.index_prefix, 
                    "-1", input.fastq1, 
                    "-2", input.fastq2,
                    "--threads", str(threads),
                    "--sam-append-comment" if params.sam_append_comment else "",
                    "--met-file", output.metrics,
                    "--un-conc-gz", params.unmapped_prefix,
                    "|", "samtools", "view", "-@", str(threads), "-bS", "-", ">", output.bam
                    ]
            cmd2 = ["mv", f"{params.unmapped_prefix}.1", output.unmapped1]
            cmd3 = ["mv", f"{params.unmapped_prefix}.2", output.unmapped2]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
                f.write(" ".join(cmd3) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"error occurred in bowtie2_align_paired for sample {wildcards.sample_id} on genome {wildcards.genome}, error: {e}\n")
            raise RuntimeError(f"error occurred in bowtie2_align_paired for sample {wildcards.sample_id} on genome {wildcards.genome}, error: {e}, please check the log file: {log_path} for details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bowtie2_align_paired for sample {wildcards.sample_id} on genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule bowtie2_align_single:
    input:
        fastq = indir + "/{sample_id}/{sample_id}.single.fq.gz",
        index = get_bowtie2_index
    output:
        bam = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.bam", "bowtie2"),
        metrics = outdir + "/{genome}/{sample_id}/{sample_id}_bowtie2_metrics.txt",
        unmapped = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}_unmapped.single.fq.gz", "bowtie2")
    log:
        logdir + "/{sample_id}/{genome}/bowtie2_align.log"
    threads: rule_res("bowtie2_align_single").get("threads", 8)
    benchmark: logdir + "/{sample_id}/{genome}/bowtie2_align.benchmark.tsv",
    resources:
        mem_mb=rule_res("bowtie2_align_single").get("mem_mb", 16000),
        io_bandwidth_mb_s=rule_res("bowtie2_align_single").get("io_bandwidth_mb_s", 3),
    params:
        bowtie2 = config.get('Procedure',{}).get('bowtie2') or 'bowtie2',
        unmapped_prefix = outdir + "/{genome}/{sample_id}/{sample_id}_unmapped",
        index_prefix = lambda wildcards, input: input.index[0].split(".")[0],
        sam_append_comment = config.get("Params", {}).get("bowtie2", {}).get("bowtie2_align_single", {}).get("sam-append-comment", False)
    conda:
        "../bowtie2.yaml"
    container:
        sif("../bowtie2.yaml", "bowtie2_align_single")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("bowtie2_align_single", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            rule_logger.info(f"Start bowtie2_align_single for sample {wildcards.sample_id} on genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            script = receipt_script(f"bowtie2_align_{wildcards.genome}_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/bowtie2_align.sh"
            cmd1 = [params.bowtie2, 
                    "-x", params.index_prefix, 
                    "-U", input.fastq, 
                    "--threads", str(threads),
                    "--sam-append-comment" if params.sam_append_comment else "",
                    "--met-file", output.metrics,
                    "--un-gz", params.unmapped_prefix,
                    "|", "samtools", "view", "-@", str(threads), "-bS", "-", ">", output.bam
                    ]
            cmd2 = ["mv", params.unmapped_prefix, output.unmapped]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"error occured in rule bowtie2_align_single for sample {wildcards.sample_id} on genome {wildcards.genome}, error: {e}\n")
            raise RuntimeError(f"error occured in rule bowtie2_align_single for sample {wildcards.sample_id} on genome {wildcards.genome}, error: {e}, please check the log file: {log_path} for details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bowtie2_align_single for sample {wildcards.sample_id} on genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
