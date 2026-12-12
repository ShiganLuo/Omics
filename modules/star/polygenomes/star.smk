include: "../../common/common.smk"

import logging


outdir = config.get("outdir") or "output"
# Branch token for per-instance log/benchmark/receipt names: a subworkflow
# instantiates star_align several times per sample (TEtranscripts / featureCounts
# / SNP / fusion) with the same logdir — the outdir basename is what sets the
# instances apart.
branch_tag = os.path.basename(outdir.rstrip("/"))
index_dir = config.get("index_dir",outdir)
logdir = config.get("logdir") or "log"
logdir_index = config.get("logdir_index", logdir)
log_index_substring = config.get("log_index_substring", "star_index")
indir= config.get("indir") or "input"
genome_paired_samples = config.get("genome_paired_samples", {})
genome_single_samples = config.get("genome_single_samples", {})
omics_type = config.get('omics_type', 'RNA-seq')
fastq_sample_suffix = config.get('fastq_sample_suffix') or None
isGenomeSubdir = config.get('isGenomeSubdir', False)

def get_input_for_star_index(wildcards):
    """Dynamically determines the input fasta file for STAR index based on the genome."""
    logger.debug(f"[get_input_for_star_index] called with wildcards: {wildcards}")
    fasta = config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('fasta')
    if not fasta:
        logger.error(f"Fasta file for genome {wildcards.genome} not found in config")
        raise ValueError(f"Fasta file for genome {wildcards.genome} not found in config")
    return fasta

rule star_index:
    input:
        fasta = get_input_for_star_index,
    output:
        index_file = directory(outdir + "/index/{genome}")
    log:
        logdir_index + "/star/{genome}/" + log_index_substring + ".log"
    threads: rule_res("star_index").get("threads", 12)
    benchmark: logdir_index + "/star/{genome}/" + log_index_substring + ".benchmark.tsv",
    resources:
        mem_mb=rule_res("star_index").get("mem_mb", 64000),
    conda:
        "../star.yaml"
    container:
        sif("../star.yaml", "star_index")
    params:
        STAR = config.get('Procedure',{}).get('STAR') or 'STAR',
        index_dir = lambda wildcards: outdir + f"/index/{wildcards.genome}",
        sjdbOverhang = config.get('Params',{}).get('star', {}).get('index', {}).get('sjdbOverhang') or 100,
        genomeSAindexNbases = config.get('Params',{}).get('star', {}).get('index', {}).get('genomeSAindexNbases'),
        gtf = lambda wildcards: config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('gtf'),
        outTmpDir = lambda wildcards: job_tmp_dir("star_index", outdir, "index", wildcards.genome)
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("star_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start star_index for genome {wildcards.genome} at {current_time}")

            sample_outdir = str(output.index_file)
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"star_index_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"star_index_{wildcards.genome}.sh")

            cmd = [
                params.STAR, "--runMode", "genomeGenerate",
                "--runThreadN", str(threads),
                "--genomeDir", params.index_dir,
                "--genomeFastaFiles", input.fasta]
            if params.genomeSAindexNbases:
                sa_index_bases = int(params.genomeSAindexNbases)
                rule_logger.info(f"Using genomeSAindexNbases from config: {sa_index_bases}")
            else:
                genome_size = 0
                with open(input.fasta, "rb") as _fh:
                    for _chunk in iter(lambda: _fh.read(1 << 24), b""):
                        for _line in _chunk.split(b"\n"):
                            if not _line.startswith(b">"):
                                genome_size += len(_line.strip())
                import math
                sa_index_bases = max(2, min(14, int(math.log2(genome_size) / 2) - 1)) if genome_size > 0 else 14
                rule_logger.info(f"Genome size {genome_size} bp -> auto genomeSAindexNbases {sa_index_bases}")
            cmd.extend(["--genomeSAindexNbases", str(sa_index_bases)])
            if params.outTmpDir:
                shutil.rmtree(params.outTmpDir, ignore_errors=True)
                os.makedirs(os.path.dirname(params.outTmpDir), exist_ok=True)
                cmd.extend(["--outTmpDir", params.outTmpDir])
            if params.gtf and os.path.exists(params.gtf):
                cmd.extend(["--sjdbGTFfile", str(params.gtf)])
                cmd.extend(["--sjdbOverhang", str(params.sjdbOverhang)])
                rule_logger.info(f"Using sjdbGTFfile: {params.gtf}")
            else:
                rule_logger.info("No GTF provided, skipping --sjdbGTFfile")

            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f'cd "{sample_outdir}"\n')
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during star_index for genome {wildcards.genome}: {e}")
            raise RuntimeError(f"star_index failed for genome {wildcards.genome}: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"star_index for genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_star_index(wildcards):
    logger.debug(f"[get_star_index] called with wildcards: {wildcards}")
    config_index_dir = config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('star_index_dir') or None
    if config_index_dir and os.path.exists(config_index_dir):
        logger.debug(f"[get_star_index] using provided index_dir for genome {wildcards.genome}: {config_index_dir}")
        return config_index_dir
    logger.debug(f"[get_star_index] using default index_dir for genome {wildcards.genome}")
    return index_dir + f"/index/{wildcards.genome}"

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
    if fastq_sample_suffix:
        logger.debug(f"[get_alignment_input] fastq_sample_suffix is set to {fastq_sample_suffix}")
        if not isGenomeSubdir:
            logger.debug(f"[get_alignment_input] isGenomeSubdir is False. Assuming fastq files are in the sample directory.")
            paired_r1 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_{fastq_sample_suffix}_1.fq.gz"
            paired_r2 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_{fastq_sample_suffix}_2.fq.gz"
            single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_{fastq_sample_suffix}.single.fq.gz"
        else:
            logger.debug(f"[get_alignment_input] isGenomeSubdir is True. Assuming fastq files are in the genome subdirectory.")
            paired_r1 = f"{indir}/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}_{fastq_sample_suffix}_1.fq.gz"
            paired_r2 = f"{indir}/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}_{fastq_sample_suffix}_2.fq.gz"
            single = f"{indir}/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}_{fastq_sample_suffix}.single.fq.gz"
    else:
        logger.debug("[get_alignment_input] fastq_sample_suffix is not set. Using default naming convention.")
        if not isGenomeSubdir:
            logger.debug(f"[get_alignment_input] isGenomeSubdir is False. Assuming fastq files are in the sample directory.")
            paired_r1 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz"
            paired_r2 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz"
            single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"
        else:
            logger.debug(f"[get_alignment_input] isGenomeSubdir is True. Assuming fastq files are in the genome subdirectory.")
            paired_r1 = f"{indir}/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz"
            paired_r2 = f"{indir}/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz"
            single = f"{indir}/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"

    if wildcards.sample_id in genome_paired_samples.get(wildcards.genome, []):
        logger.debug(f"双端测序：{[paired_r1, paired_r2]}")
        if omics_type == "scRNAseq":
            logger.debug(f"Detected scRNA-seq data for sample {wildcards.sample_id}.R1 is expected to contain cell barcodes and UMIs, R2 contains the transcript sequence.")
            return [paired_r2, paired_r1]
        else:
            return [paired_r1, paired_r2]
    elif wildcards.sample_id in genome_single_samples.get(wildcards.genome, []):
        logger.debug(f"单端测序：{[single]}")
        return [single]
    else:
        logger.error(f"样本 {wildcards.sample_id} 未在 {wildcards.genome} 的 paired_samples: {genome_paired_samples.get(wildcards.genome, [])} 或 single_samples: {genome_single_samples.get(wildcards.genome, [])} 中定义")
        raise ValueError(f"Sample {wildcards.sample_id} not defined in paired_samples or single_samples")

rule star_align:
    input:
        fastq = get_alignment_input,
        genome_index = get_star_index
    output:
        bam = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.bam", "star"),
        bai = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.bam.bai", "star"),
        unmapped_r1 = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.Unmapped.out.mate1", "star"),
        unmapped_r2 = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.Unmapped.out.mate2", "star"),
    log:
        logdir + "/{sample_id}/{genome}/" + branch_tag + "/star_align.log"
    threads: rule_res("star_align").get("threads", 12)
    benchmark: logdir + "/{sample_id}/{genome}/" + branch_tag + "/star_align.benchmark.tsv",
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "star_align", input_size=input_size_named(input, 'fastq'),
            attempt=attempt).get("mem_mb", 32000),
        io_bandwidth_mb_s=rule_res("star_align").get("io_bandwidth_mb_s", 56),
    params:
        outPrefix = outdir + "/{genome}/{sample_id}/{sample_id}.",
        input_params = lambda wildcards, input: \
            f"{input.fastq[0]} {input.fastq[1]}" if len(input.fastq) == 2 else f"{input.fastq[0]}",
        STAR = config.get('Procedure',{}).get('STAR') or 'STAR',
        SAMTOOLS = config.get('Procedure',{}).get('samtools') or 'samtools',
        twopassMode = config.get("Params", {}).get("star", {}).get("star_align", {}).get("twopassMode", None),
        alignEndsType = config.get("Params", {}).get("star", {}).get("star_align", {}).get("alignEndsType") or "Local",
        outFilterMismatchNoverReadLmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outFilterMismatchNoverReadLmax") or 1.0,
        outFilterMismatchNmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outFilterMismatchNmax") or 10,
        outFilterMultimapNmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outFilterMultimapNmax") or 10,
        outSAMtype = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outSAMtype") or "BAM SortedByCoordinate",
        winAnchorMultimapNmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("winAnchorMultimapNmax") or 50,
        genomeLoad = config.get("Params", {}).get("star", {}).get("star_align", {}).get("genomeLoad") or "NoSharedMemory",
        limitBAMsortRAM = config.get("Params", {}).get("star", {}).get("star_align", {}).get("limitBAMsortRAM") or 0,
        outReadsUnmapped = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outReadsUnmapped", None),
        outFilterMismatchNoverLmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outFilterMismatchNoverLmax") or 0.3,
        outFilterMatchNminOverLread = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outFilterMatchNminOverLread") or 0.66,
        alignSJoverhangMin = config.get("Params", {}).get("star", {}).get("star_align", {}).get("alignSJoverhangMin") or 5,
        alignSJDBoverhangMin = config.get("Params", {}).get("star", {}).get("star_align", {}).get("alignSJDBoverhangMin") or 3,
        chimSegmentMin = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimSegmentMin") or 0,
        chimOutType = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimOutType") or "Junctions",
        chimJunctionOverhangMin = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimJunctionOverhangMin") or 20,
        outSAMstrandField = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outSAMstrandField", None),
        chimScoreMin = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimScoreMin") or 0,
        chimScoreDropMax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimScoreDropMax") or 20,
        chimScoreJunctionNonGTAG = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimScoreJunctionNonGTAG") or -1,
        chimScoreSeparation = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimScoreSeparation") or 10,
        alignSJstitchMismatchNmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("alignSJstitchMismatchNmax") or "0 -1 0 0",
        chimSegmentReadGapMax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("chimSegmentReadGapMax") or 0,
        outSAMattributes = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outSAMattributes") or "NM",
        outMultimapperOrder = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outMultimapperOrder") or "Old_2.4",
        runRNGseed = config.get("Params", {}).get("star", {}).get("star_align", {}).get("runRNGseed") or 777,
        outSAMmultNmax = config.get("Params", {}).get("star", {}).get("star_align", {}).get("outSAMmultNmax") or -1,
        soloType = config.get("Params", {}).get("star", {}).get("star_align", {}).get("soloType", None),
        soloCBwhitelist = config.get("Params", {}).get("star", {}).get("star_align", {}).get("soloCBwhitelist", None),
        soloBarcodeReadLength = config.get("Params", {}).get("star", {}).get("star_align", {}).get("soloBarcodeReadLength", 1),
        limitSjdbInsertNsj = config.get("Params", {}).get("star", {}).get("star_align", {}).get("limitSjdbInsertNsj") or 1000000,
        outTmpDir = lambda wildcards: job_tmp_dir("star_align", outdir, wildcards.genome, wildcards.sample_id)
    conda:
        "../star.yaml"
    container:
        sif("../star.yaml", "star_align")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="star_align", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            sample_outdir = os.path.dirname(str(output.bam))
            script = receipt_script(f"star_align_{branch_tag}_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/star_align.sh"
            rule_logger.info(f"Start STAR alignment for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            cmd1 = [
                params.STAR, "--runThreadN", str(threads),
                "--genomeDir", input.genome_index,
                "--readFilesCommand", "zcat",
                "--genomeLoad", params.genomeLoad,
                "--limitBAMsortRAM", str(params.limitBAMsortRAM),
                "--alignEndsType", params.alignEndsType,
                "--winAnchorMultimapNmax", str(params.winAnchorMultimapNmax),
                "--outFilterMismatchNmax", str(params.outFilterMismatchNmax),
                "--outFilterMultimapNmax", str(params.outFilterMultimapNmax),
                "--outFilterMismatchNoverLmax", str(params.outFilterMismatchNoverLmax),
                "--outFilterMatchNminOverLread", str(params.outFilterMatchNminOverLread),
                "--alignSJoverhangMin", str(params.alignSJoverhangMin),
                "--alignSJDBoverhangMin", str(params.alignSJDBoverhangMin),
                "--chimSegmentMin", str(params.chimSegmentMin),
                "--chimOutType", params.chimOutType,
                "--chimJunctionOverhangMin", str(params.chimJunctionOverhangMin),
                "--chimScoreMin", str(params.chimScoreMin),
                "--chimScoreDropMax", str(params.chimScoreDropMax),
                "--chimScoreJunctionNonGTAG", str(params.chimScoreJunctionNonGTAG),
                "--chimScoreSeparation", str(params.chimScoreSeparation),
                "--alignSJstitchMismatchNmax", params.alignSJstitchMismatchNmax,
                "--chimSegmentReadGapMax", str(params.chimSegmentReadGapMax),
                "--outSAMtype", str(params.outSAMtype),
                "--outSAMattributes", str(params.outSAMattributes),
                "--outMultimapperOrder", str(params.outMultimapperOrder),
                "--runRNGseed", str(params.runRNGseed),
                "--outSAMmultNmax", str(params.outSAMmultNmax),
                "--soloType", str(params.soloType),
                "--soloCBwhitelist", str(params.soloCBwhitelist),
                "--soloBarcodeReadLength", str(params.soloBarcodeReadLength),
                "--limitSjdbInsertNsj", str(params.limitSjdbInsertNsj),
                "--outFileNamePrefix", params.outPrefix
            ]
            if params.twopassMode:
                cmd1.extend(["--twopassMode", params.twopassMode])
            if params.outTmpDir:
                shutil.rmtree(params.outTmpDir, ignore_errors=True)
                os.makedirs(os.path.dirname(params.outTmpDir), exist_ok=True)
                cmd1.extend(["--outTmpDir", params.outTmpDir])
            if params.outReadsUnmapped:
                cmd1.extend(["--outReadsUnmapped", params.outReadsUnmapped])
            if params.outSAMstrandField:
                cmd1.extend(["--outSAMstrandField", params.outSAMstrandField])
            read_files = params.input_params.split()
            cmd1.extend(["--readFilesIn"] + read_files)
            cmd2 = ["mv", f"{params.outPrefix}Aligned.sortedByCoord.out.bam", output.bam]
            cmd3 = [params.SAMTOOLS, "index", "-@", str(threads), output.bam]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
                f.write(" ".join(cmd3) + "\n")
                f.write(f"test -f {output.unmapped_r1} || touch {output.unmapped_r1}\n")
                f.write(f"test -f {output.unmapped_r2} || touch {output.unmapped_r2}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during STAR alignment for sample {wildcards.sample_id}: {str(e)}")
            raise RuntimeError(f"STAR alignment failed for sample {wildcards.sample_id}: {str(e)}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"STAR alignment for sample {wildcards.sample_id} genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule star_result:
    input:
        star_align = outdir + "/{genome}/{sample_id}/{sample_id}.bam"
