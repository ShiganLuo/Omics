
include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
bam_substring = config.get("bam_substring") or ""

def get_input_for_deepvariant_run(wildcards):
    if bam_substring != "":
        bam = os.path.join(indir, wildcards.sample_id, f"{wildcards.sample_id}.{bam_substring}.bam")
        bai = os.path.join(indir, wildcards.sample_id, f"{wildcards.sample_id}.{bam_substring}.bai")
    else:
        bam = os.path.join(indir, wildcards.sample_id, f"{wildcards.sample_id}.bam")
        bai = os.path.join(indir, wildcards.sample_id, f"{wildcards.sample_id}.bai")
    return {
        "bam": bam,
        "bai": bai,
        "fasta": lambda wildcards: config["genome"][wildcards.genome]["fasta"],
        "fai": lambda wildcards: config["genome"][wildcards.genome]["fai"]
    }

rule deepvariant_run:
    input:
        unpack(get_input_for_deepvariant_run)
    output:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.vcf.gz",
        csi = outdir + "/{genome}/{sample_id}/{sample_id}.vcf.gz.csi",
        gvcf = outdir + "/{genome}/{sample_id}/{sample_id}.g.vcf.gz"
    log:
        logdir + "/{genome}/{sample_id}/deepvariant.log"
    threads: rule_res("deepvariant_run").get("threads", 8)
    benchmark: logdir + "/{genome}/{sample_id}/deepvariant.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "deepvariant_run", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    container:
        config.get("container", {}).get("deepvariant") or "docker://google/deepvariant:1.10.0"
    params:
        deepvariant = config.get("Procedure", {}).get("deepvariant") or "run_deepvariant",
        bcftools = config.get("Procedure", {}).get("bcftools") or "bcftools",
        model_type = config.get("Params", {}).get("deepvariant", {}).get("model_type") or "PACBIO",
        outdir_sample = lambda wildcards: outdir + f"/{wildcards.genome}/{wildcards.sample_id}"
    conda:
        "../deepvariant.yaml"
    container:
        sif("../deepvariant.yaml", "deepvariant_run")
    run:
        start_ts = time.time()
        try:
            open(log[0], "a").close()
            rule_logger = setup_logger(logger_name="deepvariant_run", log_file=log[0])
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DeepVariant for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            script = receipt_script(f"deepvariant_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.genome}/{wildcards.sample_id}/deepvariant.sh")
            cmd1 = [
                params.deepvariant,
                "--num_shards", str(threads),
                "--model_type", params.model_type,
                "--ref", input.fasta,
                "--reads", input.bam,
                "--output_vcf", output.vcf,
                "--output_gvcf", output.gvcf
            ]
            cmd2 = [
                params.bcftools, "index", output.vcf
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            raise RuntimeError(f"Error occurred while running DeepVariant for sample {wildcards.sample_id} genome {wildcards.genome}: {e}, you can check the log file {log[0]} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"deepvariant_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule deepvariant_result:
    input:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.vcf.gz",
        tbi = outdir + "/{genome}/{sample_id}/{sample_id}.vcf.gz.csi"
