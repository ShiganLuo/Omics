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
        "bismark module requires 'genome.fasta' in config. "
        "Please provide a valid reference genome FASTA path."
    )
_bisulfite_index_dir = (
    config.get("genome", {}).get("references", {}).get("bisulfite_index")
    or os.path.dirname(fasta)
)


def _bismark_index_files(wildcards):
    """Converted-genome index files for bismark_align.

    When ``genome.references.bisulfite_index`` supplies an existing bisulfite
    index dir, its CT-conversion index is used directly (the subworkflow then
    skips bismark_genome_preparation by not registering its outputs); otherwise
    the index produced by bismark_genome_preparation is requested.
    """
    existing = config.get("genome", {}).get("references", {}).get("bisulfite_index")
    if existing:
        return [existing + "/Bisulfite_Genome/CT_conversion/BS_CT.1.bt2"]
    return [
        outdir + "/bisulfite_index.done",
        os.path.dirname(fasta) + "/Bisulfite_Genome/CT_conversion/BS_CT.1.bt2",
    ]


def _bismark_align_inputs(wildcards):
    """Per-sample trimmed FASTQ(s) plus the converted genome index."""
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
    files["index"] = _bismark_index_files(wildcards)
    return files


rule bismark_genome_preparation:
    """Build the bisulfite-converted genome index (CT/GA) next to the FASTA."""
    input:
        fasta = fasta,
    output:
        done = outdir + "/bisulfite_index.done",
        index = os.path.dirname(fasta) + "/Bisulfite_Genome/CT_conversion/BS_CT.1.bt2",
    log:
        logdir_combine + "/bismark/bismark_genome_preparation.log"
    threads: rule_res("bismark_genome_preparation").get("threads", 4)
    benchmark: logdir_combine + "/bismark/bismark_genome_preparation.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bismark_genome_preparation", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "bismark.yaml"
    container:
        sif("bismark.yaml", "bismark_genome_preparation")
    params:
        bismark_genome_preparation = config.get("Procedure", {}).get("bismark_genome_preparation") or "bismark-genome-preparation",
        genome_dir = os.path.dirname(fasta),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bismark_genome_preparation", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bismark_genome_preparation at {current_time}")
            index_outdir = os.path.dirname(str(output.done))
            os.makedirs(index_outdir, exist_ok=True)
            script = receipt_script(f"bismark_genome_preparation_{current_time}.sh")
            plain_script = os.path.join(index_outdir, "bismark_genome_preparation.sh")
            cmd = [
                params.bismark_genome_preparation, "--bowtie2",
                params.genome_dir,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
                f.write("touch " + str(output.done) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bismark_genome_preparation: {e}\n")
            raise RuntimeError(f"Error occurred during bismark_genome_preparation: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bismark_genome_preparation finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bismark_align:
    """Per-sample bisulfite alignment (4-way C-to-T/G-to-A, bowtie2 backend)."""
    input:
        unpack(_bismark_align_inputs),
    output:
        bam = outdir + "/{sample_id}/{sample_id}.bam",
        bai = outdir + "/{sample_id}/{sample_id}.bam.bai",
        report = outdir + "/{sample_id}/{sample_id}_bismark_report.txt",
    log:
        logdir + "/{sample_id}/bismark_align.log"
    threads: rule_res("bismark_align").get("threads", 8)
    benchmark: logdir + "/{sample_id}/bismark_align.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bismark_align", input_size=input_size_named(input, "fastq"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "bismark.yaml"
    container:
        sif("bismark.yaml", "bismark_align")
    params:
        bismark = config.get("Procedure", {}).get("bismark") or "bismark",
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        genome_dir = _bisulfite_index_dir,
        extra_args = config.get("Params", {}).get("bismark", {}).get("bismark_align", {}).get("extra_args"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bismark_align", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bismark_align for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bismark_align_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bismark_align_{wildcards.sample_id}.sh")
            is_paired = wildcards.sample_id in paired_samples
            cmd = [
                params.bismark, "--bowtie2",
                "--genome", params.genome_dir,
                "--multicore", str(threads),
                "--output_dir", sample_outdir,
                "--basename", wildcards.sample_id,
            ]
            if params.extra_args:
                cmd += params.extra_args.split()
            if is_paired:
                cmd += ["-1", str(input.fastq[0]), "-2", str(input.fastq[1])]
            else:
                cmd += [str(input.fastq[0])]
            bam_src = os.path.join(
                sample_outdir,
                f"{wildcards.sample_id}_pe.bam" if is_paired else f"{wildcards.sample_id}.bam",
            )
            report_src = os.path.join(
                sample_outdir,
                f"{wildcards.sample_id}_PE_report.txt" if is_paired else f"{wildcards.sample_id}_SE_report.txt",
            )
            cmds = [cmd]
            if is_paired:
                cmds.append(["mv", bam_src, str(output.bam)])
            cmds.append([params.samtools, "index", str(output.bam)])
            cmds.append(["mv", report_src, str(output.report)])
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                for c in cmds:
                    f.write(" ".join(c) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bismark_align for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during bismark_align for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bismark_align for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bismark_result:
    input:
        bam = expand(outdir + "/{s}/{s}.bam", s=all_samples),
        bai = expand(outdir + "/{s}/{s}.bam.bai", s=all_samples),
        report = expand(outdir + "/{s}/{s}_bismark_report.txt", s=all_samples),
