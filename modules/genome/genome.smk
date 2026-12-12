include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
smallrna_types = config.get("Params", {}).get("smallrna_types",
    ["miRNA", "snRNA", "snoRNA", "rRNA", "misc_RNA", "scRNA", "scaRNA", "vaultRNA"])
flank = config.get("Params", {}).get("smallrna_flank", 50)
ROOT_DIR = config.get("ROOT_DIR", os.path.dirname(os.path.dirname(os.path.dirname(__file__))))

def get_input_for_chromosome_sizes(wildcards):
    fasta = config.get("genome", {}).get("fasta")
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"FASTA file for chromosome_sizes not found. Please check config['genome']['fasta']: {fasta}")
    return fasta
rule chromosome_sizes:
    input:
        fasta = get_input_for_chromosome_sizes
    output:
        chrom_sizes = outdir + "/genome/chrom.sizes"
    log:
        logdir + "/genome/chromosome_sizes.log"
    threads: rule_res("chromosome_sizes").get("threads", 1)
    benchmark: logdir + "/genome/chromosome_sizes.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "chromosome_sizes", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "genome.yaml"
    container:
        sif("genome.yaml", "chromosome_sizes")
    params:
        samtools = config.get('Procedure', {}).get('samtools') or 'samtools'
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("chromosome_sizes", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start chromosome_sizes at {current_time}")
            script = receipt_script(f"chromosome_sizes_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.chrom_sizes), f"chromosome_sizes.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"{params.samtools} faidx {input.fasta}\n")
                f.write(f"cut -f1,2 {input.fasta}.fai > {output.chrom_sizes}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"chromosome_sizes completed")
        except Exception as e:
            rule_logger.error(f"Error occurred during chromosome_sizes: {e}")
            raise RuntimeError(f"Error occurred during chromosome_sizes: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"chromosome_sizes finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
        # ── Extract smallRNA BED + FASTA from GENCODE GTF ───────────────────────
def get_input_for_extract_smallrna(wildcards):
    gtf = config.get("genome", {}).get("gtf")
    fasta = config.get("genome", {}).get("fasta")
    if not gtf or not os.path.exists(gtf):
        raise ValueError(f"GTF file for extract_smallrna not found. Please check config['genome']['gtf']: {gtf}")
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"FASTA file for extract_smallrna not found. Please check config['genome']['fasta']: {fasta}")
    in_dict = {
        "gtf": gtf,
        "fasta": fasta,
        "chrom_sizes": outdir + "/genome/chrom.sizes"
    }
    return gtf, fasta
rule extract_smallrna:
    input:
        unpack(get_input_for_extract_smallrna)
    output:
        bed = outdir + "/genome/smallrna/smallrna_genes.bed",
        fasta = outdir + "/genome/smallrna/smallrna_genes_flank.fa",
    log:
        logdir + "/genome/extract_smallrna.log"
    threads: rule_res("extract_smallrna").get("threads", 1)
    benchmark: logdir + "/genome/extract_smallrna.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "extract_smallrna", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "genome.yaml"
    container:
        sif("genome.yaml", "extract_smallrna")
    params:
        script = os.path.join(ROOT_DIR, "modules", "genome", "bin", "extract_smallrna.py"),
        outdir = outdir + "/genome/smallrna",
        flank = flank,
        types = " ".join(smallrna_types),
        bedtools = config.get("Procedure", {}).get("bedtools") or "bedtools",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("extract_smallrna", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start extract_smallrna at {current_time}")
            script = receipt_script(f"extract_smallrna_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(params.outdir, f"extract_smallrna.sh")
            os.makedirs(params.outdir, exist_ok=True)
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"python {params.script} \\\n")
                f.write(f"    --gtf {input.gtf} \\\n")
                f.write(f"    --fasta {input.fasta} \\\n")
                f.write(f"    --chrom-sizes {input.chrom_sizes} \\\n")
                f.write(f"    --outdir {params.outdir} \\\n")
                f.write(f"    --flank {params.flank} \\\n")
                f.write(f"    --types {params.types} \\\n")
                f.write(f"    --bedtools {params.bedtools} \\\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"extract_smallrna completed")
        except Exception as e:
            rule_logger.error(f"Error occurred during extract_smallrna: {e}")
            raise RuntimeError(f"Error occurred during extract_smallrna: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"extract_smallrna finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_genome_index(wildcards):

    fasta = config.get("genome", {}).get("fasta")
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"FASTA file for genome_index not found. Please check config['genome']['fasta']: {fasta}")
    return fasta

rule genome_index:
    input:
        fasta = get_input_for_genome_index
    output:
        fai = config.get("genome", {}).get("fasta") + ".fai"
    log:
        logdir + "/genome/genome_index.log"
    params:
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        outdir = outdir
    container:
        sif("genome.yaml", "genome_index")
    threads: rule_res("genome_index").get("threads", 1)
    benchmark: logdir + "/genome/genome_index.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "genome_index", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("genome_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start genome_index at {current_time}")
            os.makedirs(params.outdir, exist_ok=True)
            script = receipt_script(f"genome_index_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(params.outdir, "genome_index.sh")
            cmd = [
                params.samtools, "faidx", input.fasta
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
            rule_logger.error(f"Error occurred during genome_index: {e}")
            raise RuntimeError(f"Error occurred during genome_index: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"genome_index finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")

def get_input_for_genes_bed(wildcards):
    gtf = config.get("genome", {}).get("gtf")
    if not gtf or not os.path.exists(gtf):
        raise ValueError(f"GTF file for genes_bed not found. Please check config['genome']['gtf']: {gtf}")
    return gtf


rule genome_genes_bed:
    """Generate the TSS-semantic gene BED (chrom, tss_start, tss_end, gene,
    score, strand, tes_start, tes_end) from the genome GTF."""
    input:
        gtf = get_input_for_genes_bed
    output:
        genes_bed = outdir + "/genes_tss.bed"
    log:
        logdir + "/genome/genes_bed.log"
    threads: rule_res("genome_genes_bed").get("threads", 1)
    benchmark: logdir + "/genome/genes_bed.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "genome_genes_bed", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "genome.yaml"
    container:
        sif("genome.yaml", "genome_genes_bed")
    params:
        script = ROOT_DIR + "/modules/genome/bin/genes_tss_bed.py"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("genes_bed", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start genome_genes_bed at {current_time}")
            os.makedirs(os.path.dirname(str(output.genes_bed)), exist_ok=True)
            script = receipt_script(f"genes_bed_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.genes_bed), "genes_bed.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"python {params.script} --gtf {input.gtf} --out {output.genes_bed} -l {log_path}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"genome_genes_bed completed")
        except Exception as e:
            rule_logger.error(f"Error occurred during genome_genes_bed: {e}")
            raise RuntimeError(f"Error occurred during genome_genes_bed: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"genome_genes_bed finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
