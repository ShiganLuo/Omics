include: "../../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
interval = config.get("reference", {}).get("interval")
known_sites = config.get("reference", {}).get("known_sites", [])

def get_input_HaplotypeCaller(wildcards):
    """
    This function determines the appropriate input BAM file for the HaplotypeCaller step based on the presence of known_sites and interval parameters.
    If both known_sites and interval are provided, it assumes that BQSR has been performed and uses the BQSR-corrected BAM file. Otherwise, it falls back to using the MarkDuplicates BAM file. 
    It also checks for the presence of the corresponding index files and includes them as input if they exist.
    """
    in_dict = {}
    if known_sites and interval:
        logger.debug(f"Using known_sites: {known_sites} and interval: {interval}")
        include: "../gatk_bqsr/gatk_bqsr.smk"
        in_dict["bam"] = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.sorted_markdup.bqsr.bam"
    else:
        logger.info("No known_sites or interval specified in config, proceeding without them.")
        in_dict["bam"] = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.sorted_markdup.bam"

    fai_index = config.get("genome", {}).get(wildcards.genome, {}).get("fai_index")
    dict_index = config.get("genome", {}).get(wildcards.genome, {}).get("dict_index")
    fasta = config.get("genome", {}).get(wildcards.genome, {}).get("fasta")
    if fai_index and dict_index and fasta:
        logger.debug(f"Using provided fai_index: {fai_index} , dict_index: {dict_index}")
        in_dict["fai"] = fai_index
        in_dict["dict"] = dict_index
        in_dict["fasta"] = fasta
    else:
        logger.debug("No fai_index or dict_index specified in config, using rule to generate them.")
        in_dict["fai"] = f"{indir}/index/{wildcards.genome}/genome.fa.fai"
        in_dict["dict"] = f"{indir}/index/{wildcards.genome}/genome.dict"
        in_dict["fasta"] = f"{indir}/index/{wildcards.genome}/genome.fa"
    return in_dict

rule HaplotypeCaller:
    input:
        unpack(get_input_HaplotypeCaller)
    output:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.raw.vcf.gz"
    log:
        logdir + "/{genome}/{sample_id}/haplotypeCaller.log"
    conda:
        "../../gatk.yaml"
    container:
        sif("../../gatk.yaml", "HaplotypeCaller")
    params:
        javaOptions = config.get("Params", {}).get("gatk", {}).get("HaplotypeCaller", {}).get("javaOptions", "-Xmx30g"),
        gatk = config.get("Procedure", {}).get("gatk") or "gatk",
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("HaplotypeCaller", {}).get("tmp-dir") or tmp_dir_root()
    threads: rule_res("HaplotypeCaller").get("threads", 10)
    benchmark: logdir + "/{genome}/{sample_id}/haplotypeCaller.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "HaplotypeCaller", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 32000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="HaplotypeCaller", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start HaplotypeCaller for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            script = receipt_script(f"HaplotypeCaller_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.genome}/{wildcards.sample_id}/HaplotypeCaller.sh")
            cmd = [
                params.gatk, "--java-options", f'"{params.javaOptions}"', "HaplotypeCaller",
                "-R", input.fasta,
                "-I", input.bam,
                "-O", output.vcf
            ]
            if params.tmp_dir:
                cmd.extend(["--tmp-dir", params.tmp_dir])
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred while running HaplotypeCaller for sample {wildcards.sample_id} genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred while running HaplotypeCaller for sample {wildcards.sample_id} genome {wildcards.genome}: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"HaplotypeCaller for sample {wildcards.sample_id} genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_filterHaplotypeCallerVcf(wildcards):
    in_dict = {}
    in_dict["vcf"] = os.path.join(outdir, f"{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.raw.vcf.gz")
    fai_index = config.get("genome", {}).get(wildcards.genome, {}).get("fai_index")
    dict_index = config.get("genome", {}).get(wildcards.genome, {}).get("dict_index")
    fasta = config.get("genome", {}).get(wildcards.genome, {}).get("fasta")
    if fai_index and dict_index and fasta:
        logger.info(f"Using provided fai_index: {fai_index} and dict_index: {dict_index}")
        in_dict["fai"] = fai_index
        in_dict["dict"] = dict_index
        in_dict["fasta"] = fasta
    else:
        logger.info("No fai_index or dict_index specified in config, using rule to generate them.")
        in_dict["fai"] = f"{indir}/index/{wildcards.genome}/genome.fa.fai"
        in_dict["dict"] = f"{indir}/index/{wildcards.genome}/genome.dict"
        in_dict["fasta"] = f"{indir}/index/{wildcards.genome}/genome.fa"
    return in_dict

rule filterHaplotypeCallerVcf:
    input:
        unpack(get_input_filterHaplotypeCallerVcf)
    output:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.filtered.vcf.gz",
        csi = outdir + "/{genome}/{sample_id}/{sample_id}.filtered.vcf.gz.csi"
    log:
        logdir + "/{genome}/{sample_id}/haplotypeCaller-filtered.log"
    conda:
        "../../gatk.yaml"
    container:
        sif("../../gatk.yaml", "filterHaplotypeCallerVcf")
    threads: rule_res("filterHaplotypeCallerVcf").get("threads", 10)
    benchmark: logdir + "/{genome}/{sample_id}/haplotypeCaller-filtered.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "filterHaplotypeCallerVcf", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 16000),
    params:
        gatk = config.get("Procedure", {}).get("gatk") or "gatk",
        bcftools = config.get("Procedure", {}).get("bcftools") or "bcftools",
        javaOptions = config.get("Params", {}).get("gatk", {}).get("filterHaplotypeCallerVcf", {}).get("javaOptions", "-Xmx30g"),
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("filterHaplotypeCallerVcf", {}).get("tmp-dir") or tmp_dir_root(),
        FS_threshold = config.get("Params", {}).get("gatk", {}).get("FS_threshold") or 20.0,
        QD_threshold = config.get("Params", {}).get("gatk", {}).get("QD_threshold") or 2.0,
        DP_threshold = config.get("Params", {}).get("gatk", {}).get("DP_threshold") or 10.0,
        QUAL_threshold = config.get("Params", {}).get("gatk", {}).get("QUAL_threshold") or 20.0
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="filterHaplotypeCallerVcf", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start filterHaplotypeCallerVcf for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            script = receipt_script(f"filterHaplotypeCallerVcf_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.genome}/{wildcards.sample_id}/filterHaplotypeCallerVcf.sh")
            cmd1 = [
                params.gatk, "--java-options", f'"{params.javaOptions}"', "VariantFiltration",
                "-R", input.fasta,
                "-V", input.vcf,
                "-O", output.vcf,
                "-window", "35",
                "-cluster", "3",
                "--filter-name", "FS", "--filter", f"FS > {params.FS_threshold}",
                "--filter-name", "QD", "--filter", f"QD < {params.QD_threshold}",
                "--filter-name", "DP", "--filter", f"DP < {params.DP_threshold}",
                "--filter-name", "QUAL", "--filter", f"QUAL < {params.QUAL_threshold}"
            ]
            if params.tmp_dir:
                cmd1.extend(["--tmp-dir", params.tmp_dir])
            cmd2 = [
                "bcftools", "index", output.vcf
            ]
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
            rule_logger.error(f"Error occurred while filtering HaplotypeCaller VCF for sample {wildcards.sample_id} genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred while filtering HaplotypeCaller VCF for sample {wildcards.sample_id} genome {wildcards.genome}: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"filterHaplotypeCallerVcf for sample {wildcards.sample_id} genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule gatk_haplotypeCaller_result:
    input:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.filtered.vcf.gz",
        csi = outdir + "/{genome}/{sample_id}/{sample_id}.filtered.vcf.gz.csi"
