include: "../../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"



def get_input_for_SplitNCigarReads(wildcards):
    logger.debug(f"[get_input_for_SplitNCigarReads] called with wildcards: {wildcards}")
    bam = indir + f"/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.sorted_markdup.bam"
    fasta = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('fasta')
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"Fasta file for genome is not specified or does not exist: {fasta}")
    dict_index = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('dict_index')
    fai_index = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('fai_index')
    if not dict_index or not os.path.exists(dict_index) or not fai_index or not os.path.exists(fai_index):
        fasta_link = indir + f"/index/{wildcards.genome}/{wildcards.genome}.fa"
        if not os.path.exists(fasta):
            os.symlink(fasta, fasta_link)
        fasta = fasta_link
        dict_index = indir + f"/index/{wildcards.genome}/{wildcards.genome}.dict"
        fai_index = indir + f"/index/{wildcards.genome}/{wildcards.genome}.fa.fai"        
    in_dict = {
        "bam": bam,
        "fasta": fasta,
        "dict_index": dict_index,
        "fai_index": fai_index,
    }
    return in_dict

rule SplitNCigarReads:
    input:
        unpack(get_input_for_SplitNCigarReads)
    output:
        bam = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.split.bam", "gatk_RNAseq"),
        bai = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.split.bai", "gatk_RNAseq")
    params:
        javaOptions = config.get("Params", {}).get("gatk", {}).get("SplitNCigarReads", {}).get("javaOptions", "-Xmx30g"),
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("SplitNCigarReads", {}).get("tmp-dir") or tmp_dir_root(),
        gatk = config.get("Procedure", {}).get("gatk") or "gatk"
    conda: "../../gatk.yaml"
    container:
        sif("../../gatk.yaml", "SplitNCigarReads")
    threads: rule_res("SplitNCigarReads").get("threads", 8)
    benchmark: logdir + "/{sample_id}/{genome}/SplitNCigarReads.benchmark.tsv",
    resources:
        mem_mb=rule_res("SplitNCigarReads").get("mem_mb", 16000),
    log:
        logdir + "/{sample_id}/{genome}/SplitNCigarReads.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="SplitNCigarReads", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start SplitNCigarReads for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            script = receipt_script(f"SplitNCigarReads_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"SplitNCigarReads.sh")
            fasta = input.fasta

            cmd = [
                params.gatk, "SplitNCigarReads",
                "--java-options", params.javaOptions,
                "-R", fasta,
                "-I", input.bam,
                "-O", output.bam
            ]
            if params.tmp_dir:
                cmd.extend(["--tmp-dir", params.tmp_dir])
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
            rule_logger.error(f"Error occurred during SplitNCigarReads for sample {wildcards.sample_id} genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred during SplitNCigarReads for sample {wildcards.sample_id} genome {wildcards.genome}: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"SplitNCigarReads for sample {wildcards.sample_id} genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_VarientCalling(wildcards):
    logger.debug(f"[get_input_for_VarientCalling] called with wildcards: {wildcards}")
    bam = outdir + f"/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.split.bam"
    fasta = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('fasta')
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"Fasta file for genome is not specified or does not exist: {fasta}")
    fai_index = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('fai_index')
    if not fai_index or not os.path.exists(fai_index):
        fai_index = indir + f"/index/{wildcards.genome}/{wildcards.genome}.fa.fai"
        fasta_link = indir + f"/index/{wildcards.genome}/{wildcards.genome}.fa"
        if not os.path.exists(fasta):
            os.symlink(fasta, fasta_link)
        fasta = fasta_link
    in_dict = {
        "bam": bam,
        "bai": bam[:-4] + ".bai",
        "fasta": fasta,
        "fai_index": fai_index
    }
    return in_dict

rule VarientCalling:
    input:
        unpack(get_input_for_VarientCalling)
    output:
        vcf = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.raw.vcf.gz", "gatk_RNAseq"),
        tbi = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.raw.vcf.gz.tbi", "gatk_RNAseq")
    log:
        logdir + "/{sample_id}/{genome}/VarientCalling.log"
    conda: "../../gatk.yaml"
    container:
        sif("../../gatk.yaml", "VarientCalling")
    params:
        javaOptions = config.get("Params", {}).get("gatk", {}).get("VarientCalling", {}).get("javaOptions", "-Xmx30g"),
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("VarientCalling", {}).get("tmp-dir") or tmp_dir_root(),
        gatk = config.get("Procedure", {}).get("gatk") or "gatk",
    threads: rule_res("VarientCalling").get("threads", 8)
    benchmark: logdir + "/{sample_id}/{genome}/VarientCalling.benchmark.tsv",
    resources:
        mem_mb=rule_res("VarientCalling").get("mem_mb", 16000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="VarientCalling", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start VarientCalling for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.vcf))
            script = receipt_script(f"VarientCalling_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"VarientCalling.sh")
            cmd = [
                params.gatk, "HaplotypeCaller",
                "--java-options", params.javaOptions,
                "-R", input.fasta,
                "-I", input.bam,
                "-O", output.vcf,
                "--dont-use-soft-clipped-bases",
                "--standard-min-confidence-threshold-for-calling", "20"
            ]
            if params.tmp_dir:
                cmd.extend(["--tmp-dir", params.tmp_dir])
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
            rule_logger.error(f"Error occurred during VarientCalling for sample {wildcards.sample_id} genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred during VarientCalling for sample {wildcards.sample_id} genome {wildcards.genome}: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"VarientCalling for sample {wildcards.sample_id} genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_vcf_filter(wildcards):
    logger.debug(f"[get_input_for_vcf_filter] called with wildcards: {wildcards}")
    vcf = outdir + f"/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.raw.vcf.gz"
    fasta = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('fasta')
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"Fasta file for genome is not specified or does not exist: {fasta}")
    fai_index = config.get('genome', {}).get('references',{}).get(wildcards.genome,{}).get('fai_index')
    if not fai_index or not os.path.exists(fai_index):
        fai_index = indir + f"/index/{wildcards.genome}/{wildcards.genome}.fa.fai"
        fasta_link = indir + f"/index/{wildcards.genome}/{wildcards.genome}.fa"
        if not os.path.exists(fasta):
            os.symlink(fasta, fasta_link)
        fasta = fasta_link
    in_dict = {
        "vcf": vcf,
        "tbi": vcf + ".tbi",
        "fasta": fasta,
        "fai_index": fai_index
    }
    return in_dict

rule vcf_filter:
    input:
        unpack(get_input_for_vcf_filter)
    output:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.filtered.vcf.gz"
    log:
        logdir + "/{sample_id}/{genome}/vcf_filter.log"
    conda: "../../gatk.yaml"
    container:
        sif("../../gatk.yaml", "vcf_filter")
    threads: rule_res("vcf_filter").get("threads", 8)
    benchmark: logdir + "/{sample_id}/{genome}/vcf_filter.benchmark.tsv",
    resources:
        mem_mb=rule_res("vcf_filter").get("mem_mb", 8000),
    params:
        javaOptions = config.get("Params", {}).get("gatk", {}).get("vcf_filter", {}).get("javaOptions", "-Xmx30g"),
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("vcf_filter", {}).get("tmp-dir") or tmp_dir_root(),
        gatk = config.get("Procedure", {}).get("gatk") or "gatk",
        bgzip = config.get("Procedure", {}).get("bgzip") or "bgzip",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="vcf_filter", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start vcf_filter for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.vcf))
            script = receipt_script(f"vcf_filter_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"vcf_filter.sh")
            cmd1 = [
                params.gatk, "VariantFiltration",
                "--java-options", params.javaOptions,
                "-R", input.fasta,
                "-V", input.vcf,
                "--window", "35",
                "--cluster", "3",
                "--filter-name", "FS",
                "--filter", "FS > 30.0",
                "--filter-name", "QD",
                "--filter", "QD < 2.0",
                "-O", str(output.vcf).replace(".vcf.gz", ".vcf")
            ]
            if params.tmp_dir:
                cmd1.extend(["--tmp-dir", params.tmp_dir])
            cmd2 = [
                params.bgzip, str(output.vcf).replace(".vcf.gz", ".vcf")
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during vcf_filter for sample {wildcards.sample_id} genome {wildcards.genome}: {e}")
            raise RuntimeError(f"Error occurred during vcf_filter for sample {wildcards.sample_id} genome {wildcards.genome}: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"vcf_filter for sample {wildcards.sample_id} genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
