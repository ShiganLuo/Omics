include: "../common/common.smk"


outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
samples = config.get("samples") or []
hlahd_indir = config.get("indir") or "input"
fq1_suffix = config.get("Params", {}).get("hlahd", {}).get("fq1_suffix") or "_1.fq.gz"
fq2_suffix = config.get("Params", {}).get("hlahd", {}).get("fq2_suffix") or "_2.fq.gz"


def hlahd_fastq(wildcards):
    """Per-sample PE fastq paths (形态二: indir + 样本子目录 + 后缀拼接)."""
    sid = wildcards.sample_id
    return [f"{hlahd_indir}/{sid}/{sid}{fq1_suffix}",
            f"{hlahd_indir}/{sid}/{sid}{fq2_suffix}"]


rule hlahd_call:
    """Per-sample HLA typing with HLA-HD (verified 1.7.1 CLI + output tree)."""
    input:
        fastq = hlahd_fastq,
    output:
        result = outdir + "/{sample_id}/result/{sample_id}_final.result.txt",
    log:
        logdir + "/{sample_id}/hlahd_call.log"
    threads: rule_res("hlahd_call").get("threads", 8)
    benchmark: logdir + "/{sample_id}/hlahd_call.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hlahd_call", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "hlahd.yaml"
    container:
        sif("hlahd.yaml", "hlahd_call")
    params:
        script = ROOT_DIR + "/modules/hlahd/bin/hlahd_run.py",
        hlahd = config.get("Procedure", {}).get("hlahd") or "hlahd.sh",
        gene_split = config.get("genome", {}).get("hla_gene_split") or "/opt/conda/envs/hlahd/HLA_gene.split.txt",
        div_fasta = config.get("genome", {}).get("hla_div_fasta") or "/opt/conda/envs/hlahd/dictionary",
        cutting_rate = config.get("Params", {}).get("hlahd", {}).get("hlahd_call", {}).get("cutting_rate"),
        min_tag = config.get("Params", {}).get("hlahd", {}).get("hlahd_call", {}).get("min_tag"),
        mismatch = config.get("Params", {}).get("hlahd", {}).get("hlahd_call", {}).get("mismatch"),
        ambiguous_size = config.get("Params", {}).get("hlahd", {}).get("hlahd_call", {}).get("ambiguous_size"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("hlahd_call", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hlahd call for sample {wildcards.sample_id} at {current_time}")
            out_root = os.path.dirname(os.path.dirname(str(output.result)))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(f"hlahd_call_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(out_root, f"hlahd_call_{wildcards.sample_id}.sh")
            cmd = [
                "python", str(params.script),
                "--hlahd", str(params.hlahd),
                "--fastq1", str(input.fastq[0]),
                "--fastq2", str(input.fastq[1]),
                "--gene-split", str(params.gene_split),
                "--div-fasta", str(params.div_fasta),
                "--sample-id", str(wildcards.sample_id),
                "--outdir", out_root,
                "--threads", str(threads),
                "-l", log_path,
            ]
            if params.cutting_rate is not None:
                cmd += ["--cutting-rate", str(params.cutting_rate)]
            if params.min_tag is not None:
                cmd += ["--min-tag", str(params.min_tag)]
            if params.mismatch is not None:
                cmd += ["--mismatch", str(params.mismatch)]
            if params.ambiguous_size is not None:
                cmd += ["--ambiguous-size", str(params.ambiguous_size)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during hlahd_call for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during hlahd_call for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hlahd call for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule hlahd_result:
    input:
        result = expand(outdir + "/{sample_id}/result/{sample_id}_final.result.txt",
                        sample_id=samples),
