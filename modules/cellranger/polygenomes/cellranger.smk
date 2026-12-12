"""Cell Ranger module for single-cell RNA-seq analysis (polygenomes version).

Provides three rules:
  - cellranger_ref:   Build reference genome from FASTA + GTF (per genome)
  - cellranger_count: Align reads and generate gene-cell count matrix
  - cellranger_to_h5ad: Convert filtered matrix to h5ad for Scanpy

Cell Ranger must be available as a binary (not a conda package).
Set ``config["Procedure"]["cellranger"]`` to the cellranger executable path.
"""

include: "../../common/common.smk"

ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
samples = config.get("samples", [])
logdir_ref = config.get("logdir_ref", "logs/ref")
h5ad_outdir = config.get("h5ad_outdir", f"{outdir}/3_h5ad")
cellranger_input_dict = config.get("cellranger_input_dict", {})

rule cellranger_ref:
    """Build Cell Ranger reference from Ensembl FASTA + GENCODE GTF."""
    input:
        fasta = lambda wildcards: config["genome"][wildcards.genome]["fasta"],
        gtf = lambda wildcards: config["genome"][wildcards.genome]["gtf"]
    output:
        ref_dir = directory(outdir + "/cellranger_ref/{genome}")
    log:
        logdir_ref + "/cellranger_ref/{genome}/cellranger_ref.log"
    threads: rule_res("cellranger_ref").get("threads", 16)
    benchmark: logdir_ref + "/cellranger_ref/{genome}/cellranger_ref.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "cellranger_ref", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 64000),
    conda:
        "../cellranger.yaml"
    container:
        sif("../cellranger.yaml", "cellranger_ref")
    params:
        script = os.path.join(ROOT_DIR, "modules", "cellranger", "bin", "cellranger_ref.py"),
        cellranger = config.get("Procedure", {}).get("cellranger") or "cellranger",
        genome_name = lambda wildcards: config.get("genome", {}).get(wildcards.genome, {}).get("genome_name", wildcards.genome),
        version = config.get("Params", {}).get("cellranger", {}).get("mkref", {}).get("version", "2024-A"),
        nthreads = 16,
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="cellranger_ref", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cellranger_ref for genome {wildcards.genome} at {current_time}")
            os.makedirs(str(output.ref_dir), exist_ok=True)
            command_script = receipt_script(f"cellranger_ref_{wildcards.genome}_{current_time}.sh")
            plain_script = os.path.join(str(output.ref_dir), f"cellranger_ref.sh")
            cmd = [
                "python", params.script,
                "--fasta", input.fasta,
                "--gtf", input.gtf,
                "--output", str(output.ref_dir),
                "--genome", params.genome_name,
                "--version", params.version,
                "--cellranger", params.cellranger,
                "--nthreads", str(params.nthreads),
            ]
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(str(item) for item in cmd) + "\n")
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cellranger_ref for genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_cellranger_count(wildcards):
    """Get input files for cellranger_count rule."""
    in_dict = {}
    fastq_dir = cellranger_input_dict.get(wildcards.sample_id, {}).get("fastq_dir")    
    if not os.path.exists(fastq_dir):
        raise FileNotFoundError(f"FASTQ directory {fastq_dir} does not exist for sample {wildcards.sample_id}")
    cellranger_ref_dir_provided = config.get("genome", {}).get(wildcards.genome, {}).get("cellranger_ref_dir")
    if cellranger_ref_dir_provided and os.path.exists(cellranger_ref_dir_provided):
        in_dict["cellranger_ref_dir"] = cellranger_ref_dir_provided
    else:
        genome_fasta = config.get("genome", {}).get(wildcards.genome, {}).get("fasta", "")
        genome_gtf = config.get("genome", {}).get(wildcards.genome, {}).get("gtf", "")
        genome_name = config.get("genome", {}).get(wildcards.genome, {}).get("genome_name", wildcards.genome)
        if genome_fasta and genome_gtf and os.path.exists(genome_fasta) and os.path.exists(genome_gtf):
            in_dict["cellranger_ref_dir"] = outdir + f"/cellranger_ref/{wildcards.genome}/{genome_name}"
        else:
            raise ValueError(f"Neither transcriptome reference nor FASTA/GTF provided for genome {wildcards.genome} (sample {wildcards.sample_id})")
    in_dict["fastq_dir"] = fastq_dir
    return in_dict

rule cellranger_count:
    """Run cellranger count on a single sample."""
    input:
        unpack(get_input_for_cellranger_count)
    output:
        bam = outdir + "/{genome}/{sample_id}/{sample_id}.bam",
        raw_matrix = directory(outdir + "/{genome}/{sample_id}/raw_feature_bc_matrix"),
        filtered_matrix = directory(outdir + "/{genome}/{sample_id}/filtered_feature_bc_matrix"),
        h5 = outdir + "/{genome}/{sample_id}/filtered_feature_bc_matrix.h5"
    log:
        logdir + "/{sample_id}/{genome}/cellranger_count.log"
    threads: rule_res("cellranger_count").get("threads", 8)
    benchmark: logdir + "/{sample_id}/{genome}/cellranger_count.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "cellranger_count", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../cellranger.yaml"
    container:
        sif("../cellranger.yaml", "cellranger_count")
    params:
        cellranger = config.get("Procedure", {}).get("cellranger") or "cellranger",
        create_bam = config.get("Params", {}).get("cellranger", {}).get("count", {}).get("create-bam") or False,
        nosecondary = config.get("Params", {}).get("cellranger", {}).get("count", {}).get("nosecondary") or True,
        sample_prefix = lambda wildcards: cellranger_input_dict.get(wildcards.sample_id, {}).get("sample_prefix")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="cellranger_count", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cellranger_count for sample {wildcards.sample_id} on genome {wildcards.genome} at {current_time}")
            sample_id = wildcards.sample_id
            sample_outdir = os.path.join(outdir, wildcards.genome, sample_id)
            if os.path.exists(sample_outdir):
                rule_logger.warning(f"Removing stale sample directory: {sample_outdir}")
                shutil.rmtree(sample_outdir)
            command_script = receipt_script(f"cellranger_count_{sample_id}_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(outdir, wildcards.genome, f"cellranger_count_{sample_id}.sh")
            cmd = [
                params.cellranger, "count",
                "--id", sample_id,
                "--transcriptome", input.cellranger_ref_dir,
                "--fastqs", input.fastq_dir,
                "--sample", params.sample_prefix,
                "--localcores", str(threads),
                "--create-bam", str(params.create_bam).lower(),
            ]
            if params.nosecondary:
                cmd.append("--nosecondary")
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"cd {outdir}/{wildcards.genome}\n")
                f.write(" ".join(cmd) + "\n")
                f.write(f'outs="{sample_outdir}/outs"\n')
                f.write(f'mv "$outs/possorted_genome_bam.bam" "{output.bam}"\n')
                f.write(f'mv "$outs/raw_feature_bc_matrix" "{sample_outdir}/raw_feature_bc_matrix"\n')
                f.write(f'mv "$outs/filtered_feature_bc_matrix" "{sample_outdir}/filtered_feature_bc_matrix"\n')
                f.write(f'mv "$outs/filtered_feature_bc_matrix.h5" "{output.h5}"\n')
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cellranger_count for sample {wildcards.sample_id} on genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule cellranger_to_h5ad:
    """Convert Cell Ranger filtered matrix to h5ad."""
    input:
        bam = outdir + "/{genome}/{sample_id}/{sample_id}.bam",
        filtered_matrix = directory(outdir + "/{genome}/{sample_id}/filtered_feature_bc_matrix"),
    output:
        h5ad = h5ad_outdir + "/{genome}/{sample_id}/{sample_id}_cellranger.h5ad"
    log:
        logdir + "/{sample_id}/{genome}/cellranger_to_h5ad.log"
    threads: rule_res("cellranger_to_h5ad").get("threads", 1)
    benchmark: logdir + "/{sample_id}/{genome}/cellranger_to_h5ad.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "cellranger_to_h5ad", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../cellranger.yaml"
    container:
        sif("../cellranger.yaml", "cellranger_to_h5ad")
    params:
        script = os.path.join(ROOT_DIR, "modules", "cellranger", "bin", "cellranger_to_h5ad.py")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cellranger_to_h5ad", log_file=log_path)
        start_ts = time.time()
        try:
            os.makedirs(os.path.dirname(log_path), exist_ok=True)
            os.makedirs(os.path.dirname(output.h5ad), exist_ok=True)
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            sample_outdir = os.path.dirname(output.h5ad)
            command_script = receipt_script(f"cellranger_to_h5ad_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"cellranger_to_h5ad.sh")
            cmd = [
                "python", params.script,
                "--input", input.filtered_matrix,
                "--output", output.h5ad,
                "--sample-id", wildcards.sample_id
            ]
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(str(item) for item in cmd) + "\n")
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cellranger_to_h5ad finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
