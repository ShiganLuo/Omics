include: "../../common/common.smk"


indir = config.get("indir") or "common/4_elements"
outdir = config.get("outdir") or "fiberseq_analysis/haplotype"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})

QUANT_DIR = config.get("quant_dir") or indir + "/quant"

rule haplotype_diff:
    """Haplotype-specific accessibility differences (Fisher per region)."""
    input:
        hap1 = QUANT_DIR + "/{sample_id}/{sample_id}.hap1.region_quant.tsv",
        hap2 = QUANT_DIR + "/{sample_id}/{sample_id}.hap2.region_quant.tsv",
    output:
        diff = outdir + "/{sample_id}/{sample_id}.haplotype_diff.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.haplotype_summary.tsv",
    log:
        logdir + "/{sample_id}/haplotype_diff.log"
    threads: rule_res("haplotype_diff").get("threads", 4)
    benchmark: logdir + "/{sample_id}/haplotype_diff.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "haplotype_diff", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "haplotype_diff")
    params:
        script = ROOT_DIR + "/modules/fiberseq/bin/haplotype_diff.py",
        min_fibers = config.get("Params", {}).get("fiberseq_haplotype", {}).get("haplotype_diff", {}).get("min_fibers", 10),
        alpha = config.get("Params", {}).get("fiberseq_haplotype", {}).get("haplotype_diff", {}).get("alpha", 0.05),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("haplotype_diff", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start haplotype diff for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.diff))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"haplotype_diff_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"haplotype_diff_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-1", str(input.hap1),
                "-2", str(input.hap2),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "-i", str(params.min_fibers),
                "-a", str(params.alpha),
                "-l", log_path,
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
            rule_logger.error(f"Error occurred during haplotype_diff for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during haplotype_diff for {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"haplotype diff for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule haplotype_result:
    input:
        diff = expand(outdir + "/{sample_id}/{sample_id}.haplotype_diff.tsv",
                      sample_id=samples),
