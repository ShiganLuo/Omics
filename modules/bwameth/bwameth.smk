include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)
paired_samples = config.get("paired_samples", [])
single_samples = config.get("single_samples", [])
all_samples = paired_samples + single_samples
fasta = config.get("genome", {}).get("fasta")
if not fasta:
    raise ValueError(
        "bwameth module requires 'genome.fasta' in config. "
        "Please provide a valid reference genome FASTA path."
    )


def _bwameth_align_inputs(wildcards):
    """Per-sample trimmed FASTQ(s) plus the c2t reference index."""
    files = {}
    if wildcards.sample_id in paired_samples:
        files["fastq"] = [
            indir + f"/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz",
            indir + f"/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz",
        ]
    elif wildcards.sample_id in single_samples:
        files["fastq"] = [
            indir + f"/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"
        ]
    else:
        raise ValueError(
            f"Sample {wildcards.sample_id} not in paired_samples or single_samples"
        )
    files["index"] = [
        outdir + "/bwameth_index.done",
        fasta + ".bwameth.c2t",
        fasta + ".bwameth.c2t.bwt",
    ]
    files["fasta"] = fasta
    return files


rule bwameth_index:
    """Build the C-to-T converted reference and its bwa index next to the FASTA."""
    input:
        fasta = fasta,
    output:
        # bwameth.py 要求 .amb/.sa 不早于 .c2t,而 snakemake 结束时会把所有声明输出
        # 统一 touch 成当前时间;故全部索引文件都须声明为输出,保持 mtime 同步。
        c2t = fasta + ".bwameth.c2t",
        amb = fasta + ".bwameth.c2t.amb",
        ann = fasta + ".bwameth.c2t.ann",
        bwt = fasta + ".bwameth.c2t.bwt",
        pac = fasta + ".bwameth.c2t.pac",
        sa = fasta + ".bwameth.c2t.sa",
        done = outdir + "/bwameth_index.done",
    log:
        logdir_combine + "/bwameth/bwameth_index.log"
    threads: rule_res("bwameth_index").get("threads", 4)
    benchmark: logdir_combine + "/bwameth/bwameth_index.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bwameth_index", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "bwameth.yaml"
    container:
        sif("bwameth.yaml", "bwameth_index")
    params:
        bwameth = config.get("Procedure", {}).get("bwameth") or "bwameth.py",
        fasta = fasta,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bwameth_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bwameth_index at {current_time}")
            index_outdir = os.path.dirname(str(output.done))
            os.makedirs(index_outdir, exist_ok=True)
            script = receipt_script(f"bwameth_index_{current_time}.sh")
            plain_script = os.path.join(index_outdir, "bwameth_index.sh")
            cmd = [params.bwameth, "index", params.fasta]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
                f.write("touch " + shlex.quote(str(output.done)) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bwameth_index: {e}\n")
            raise RuntimeError(f"Error occurred during bwameth_index: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bwameth_index finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bwameth_align:
    """Per-sample bisulfite alignment with bwa-meth (bwa mem on the c2t reference)."""
    input:
        unpack(_bwameth_align_inputs),
    output:
        bam = outdir + "/{sample_id}/{sample_id}.bam",
        bai = outdir + "/{sample_id}/{sample_id}.bam.bai",
        report = outdir + "/{sample_id}/{sample_id}_alignment_report.txt",
    log:
        logdir + "/{sample_id}/bwameth_align.log"
    threads: rule_res("bwameth_align").get("threads", 8)
    benchmark: logdir + "/{sample_id}/bwameth_align.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bwameth_align", input_size=input_size_named(input, "fastq"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "bwameth.yaml"
    container:
        sif("bwameth.yaml", "bwameth_align")
    params:
        bwameth = config.get("Procedure", {}).get("bwameth") or "bwameth.py",
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        fasta = fasta,
        extra_args = config.get("Params", {}).get("bwameth", {}).get("bwameth_align", {}).get("extra_args"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bwameth_align", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bwameth_align for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bwameth_align_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bwameth_align_{wildcards.sample_id}.sh")
            cmd = [
                params.bwameth, "--threads", str(threads),
                "--reference", params.fasta,
            ]
            if params.extra_args:
                cmd += params.extra_args.split()
            cmd += [str(x) for x in input.fastq]
            bw_cmd = " ".join(shlex.quote(str(c)) for c in cmd)
            view_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "view", "-b", "-@", str(threads), "-"])
            sortn_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "sort", "-n", "-@", str(threads), "-"])
            fixmate_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "fixmate", "-m", "-@", str(threads), "-", "-"])
            sort_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "sort", "-@", str(threads), "-o", str(output.bam), "-"])
            index_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "index", "-@", str(threads), str(output.bam)])
            flagstat_cmd = " ".join(shlex.quote(str(c)) for c in [params.samtools, "flagstat", "-@", str(threads), str(output.bam)])
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(f"{bw_cmd} \\\n  | {view_cmd} \\\n  | {sortn_cmd} \\\n  | {fixmate_cmd} \\\n  | {sort_cmd}\n")
                f.write(index_cmd + "\n")
                f.write("echo " + shlex.quote(f"Sample: {wildcards.sample_id}") + " > " + shlex.quote(str(output.report)) + "\n")
                f.write(flagstat_cmd + " >> " + shlex.quote(str(output.report)) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bwameth_align for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during bwameth_align for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bwameth_align for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bwameth_result:
    input:
        bam = expand(outdir + "/{s}/{s}.bam", s=all_samples),
        bai = expand(outdir + "/{s}/{s}.bam.bai", s=all_samples),
        report = expand(outdir + "/{s}/{s}_alignment_report.txt", s=all_samples),
