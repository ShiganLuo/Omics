
include: "../../common/common.smk"


outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
samples = config.get("samples", [])
sample_bams = config.get("sample_bams", {})
fasta = config.get("genome", {}).get("fasta")
fai = config.get("genome", {}).get("fai_index")
dict_index = config.get("genome", {}).get("dict_index") or config.get("genome", {}).get("dict")
interval = config.get("genome", {}).get("interval")
gatk = config.get("Procedure", {}).get("gatk") or "gatk"


def gatk_population_refs(wildcards):
    """Shared genome references; fail fast at DAG build when config incomplete."""
    if not samples or not sample_bams or not fasta or not fai or not dict_index:
        raise ValueError("gatk_population requires samples, sample_bams, genome.fasta, genome.fai_index, and genome.dict_index")
    return {"fasta": fasta, "fai": fai, "dict": dict_index}


rule gatk_population_haplotype_caller:
    input:
        unpack(gatk_population_refs),
        bam=lambda wc: sample_bams[wc.sample],
        bai=lambda wc: sample_bams[wc.sample] + ".bai",
    output:
        vcf=maybe_temp(outdir + "/variants/gvcf/{sample}.g.vcf.gz", "gatk_population"),
        tbi=maybe_temp(outdir + "/variants/gvcf/{sample}.g.vcf.gz.tbi", "gatk_population")
    log:
        logdir + "/variants/{sample}/gatk_population_haplotype_caller.log"
    threads: rule_res("gatk_population_haplotype_caller").get("threads", 8)
    benchmark: logdir + "/variants/{sample}/gatk_population_haplotype_caller.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "gatk_population_haplotype_caller", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../gatk.yaml"
    container:
        sif("../gatk.yaml", "gatk_population_haplotype_caller")
    params:
        gatk=gatk,
        java_options=config.get("Params", {}).get("gatk", {}).get("gatk_population_haplotype_caller", {}).get("javaOptions", "-Xmx30g"),
        tmp_dir=config.get("Params", {}).get("gatk", {}).get("gatk_population_haplotype_caller", {}).get("tmp-dir") or tmp_dir_root(),
        interval=interval
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="gatk_population_haplotype_caller", log_file=log_path)
        start_ts = time.time()
        try:
            os.makedirs(os.path.dirname(output.vcf), exist_ok=True)
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start gatk_population_haplotype_caller for sample {wildcards.sample} at {current_time}")
            script = receipt_script(f"gatk_population_haplotype_caller_{wildcards.sample}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.vcf), f"gatk_population_haplotype_caller_{wildcards.sample}.sh")
            cmd = [params.gatk, "--java-options", params.java_options, "HaplotypeCaller", "-R", input.fasta, "-I", input.bam, "-O", output.vcf, "-ERC", "GVCF", "--native-pair-hmm-threads", str(threads)]
            if params.interval:
                cmd += ["-L", params.interval]
            if params.tmp_dir:
                cmd += ["--tmp-dir", params.tmp_dir]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(str(item) for item in cmd) + "\n")
                f.write(f"{params.gatk} IndexFeatureFile -I {output.vcf}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as exc:
            rule_logger.error(f"HaplotypeCaller failed for {wildcards.sample}: {exc}")
            raise RuntimeError(f"Error occurred while running HaplotypeCaller for sample {wildcards.sample}: {exc}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"gatk_population_haplotype_caller for sample {wildcards.sample} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule gatk_population_joint_genotyping:
    input:
        unpack(gatk_population_refs),
        gvcfs=expand(outdir + "/variants/gvcf/{sample}.g.vcf.gz", sample=samples),
        indexes=expand(outdir + "/variants/gvcf/{sample}.g.vcf.gz.tbi", sample=samples),
    output:
        vcf=maybe_temp(outdir + "/variants/joint/joint.vcf.gz", "gatk_population"),
        tbi=maybe_temp(outdir + "/variants/joint/joint.vcf.gz.tbi", "gatk_population")
    log:
        logdir + "/variants/gatk_population_joint_genotyping.log"
    threads: rule_res("gatk_population_joint_genotyping").get("threads", 8)
    benchmark: logdir + "/variants/gatk_population_joint_genotyping.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "gatk_population_joint_genotyping", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../gatk.yaml"
    container:
        sif("../gatk.yaml", "gatk_population_joint_genotyping")
    params:
        gatk=gatk,
        java_options=config.get("Params", {}).get("gatk", {}).get("gatk_population_joint_genotyping", {}).get("javaOptions", "-Xmx30g"),
        tmp_dir=config.get("Params", {}).get("gatk", {}).get("gatk_population_joint_genotyping", {}).get("tmp-dir") or tmp_dir_root(),
        interval=interval,
        workspace=outdir + "/variants/joint/genomicsdb"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="gatk_population_joint_genotyping", log_file=log_path)
        start_ts = time.time()
        try:
            os.makedirs(os.path.dirname(output.vcf), exist_ok=True)
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            sample_map = os.path.join(os.path.dirname(output.vcf), "sample_map.tsv")
            with open(sample_map, "w") as handle:
                for sample, gvcf in zip(samples, input.gvcfs):
                    handle.write(f"{sample}\t{gvcf}\n")
            script = receipt_script(f"gatk_population_joint_genotyping_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.vcf), f"gatk_population_joint_genotyping.sh")
            import_cmd = [params.gatk, "--java-options", params.java_options, "GenomicsDBImport", "--sample-name-map", sample_map, "--genomicsdb-workspace-path", params.workspace, "--reader-threads", str(threads)]
            genotype_cmd = [params.gatk, "--java-options", params.java_options, "GenotypeGVCFs", "-R", input.fasta, "-V", "gendb://" + params.workspace, "-O", output.vcf]
            if params.interval:
                import_cmd += ["-L", params.interval]
                genotype_cmd += ["-L", params.interval]
            if params.tmp_dir:
                import_cmd += ["--tmp-dir", params.tmp_dir]
                genotype_cmd += ["--tmp-dir", params.tmp_dir]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write("rm -rf \"" + params.workspace + "\"\n")
                f.write(" ".join(str(item) for item in import_cmd) + "\n")
                f.write(" ".join(str(item) for item in genotype_cmd) + "\n")
                f.write(f"{params.gatk} IndexFeatureFile -I {output.vcf}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as exc:
            rule_logger.error(f"Joint genotyping failed: {exc}")
            raise RuntimeError(f"Error occurred while running joint genotyping: {exc}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"gatk_population_joint_genotyping finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
