include: "../common/common.smk"

indir = config.get("indir") or "input"
upstream_indir = config.get("upstream_indir") or indir
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
params_iso = config.get("Params", {}).get("isoquant", {}) or {}
prefix = params_iso.get("prefix") or "isoquant"
fasta = (config.get("genome", {}) or {}).get("fasta")
gtf = (config.get("genome", {}) or {}).get("gtf")

if not fasta:
    raise ValueError("isoquant module requires 'genome.fasta' in config")
if not gtf:
    raise ValueError("isoquant module requires 'genome.gtf' in config")

subdir = f"{outdir}/{prefix}"


rule isoquant_run:
    input:
        bams = expand(upstream_indir + "/{sample_id}/{sample_id}.sorted.bam", sample_id=samples),
        bais = expand(upstream_indir + "/{sample_id}/{sample_id}.sorted.bam.bai", sample_id=samples),
        fasta = fasta,
        gtf = gtf,
    output:
        tmodels = f"{subdir}/{prefix}.transcript_models.gtf",
        extended = f"{subdir}/{prefix}.extended_annotation.gtf",
        gene_counts = f"{subdir}/{prefix}.gene_grouped_file_name_counts.tsv",
        transcript_counts = f"{subdir}/{prefix}.transcript_grouped_file_name_counts.tsv",
        gene_tpm = f"{subdir}/{prefix}.gene_grouped_file_name_tpm.tsv",
        transcript_tpm = f"{subdir}/{prefix}.transcript_grouped_file_name_tpm.tsv",
        summary = f"{subdir}/{prefix}.summary_stats.json",
    log:
        logdir + "/isoquant_run.log",
    threads: rule_res("isoquant_run").get("threads", 16)
    benchmark: logdir + "/isoquant_run.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "isoquant_run", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 32000),
    conda:
        "isoquant.yaml"
    container:
        sif("isoquant.yaml", "isoquant_run")
    params:
        isoquant = config.get("Procedure", {}).get("isoquant") or "isoquant",
        outdir = outdir,
        prefix = prefix,
        data_type = params_iso.get("data_type") or "nanopore",
        stranded = params_iso.get("stranded") or "none",
        analysis = params_iso.get("analysis") or "quantification transcript_discovery exon_quantification",
        complete_genedb = params_iso.get("complete_genedb", True),
        fl_data = params_iso.get("fl_data", False),
        polya_trimmed = params_iso.get("polya_trimmed") or "none",
        extra = params_iso.get("extra") or "",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("isoquant_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start IsoQuant run at {current_time}")
            work_outdir = os.path.dirname(os.path.dirname(str(output.tmodels)))
            os.makedirs(work_outdir, exist_ok=True)
            home_dir = os.path.join(work_outdir, ".isoquant_home")
            numba_dir = os.path.join(work_outdir, ".numba_cache")
            os.makedirs(home_dir, exist_ok=True)
            os.makedirs(numba_dir, exist_ok=True)
            script = receipt_script(f"isoquant_run_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(work_outdir, "isoquant_run.sh")
            cmd = [
                params.isoquant,
                "--reference", input.fasta,
                "--genedb", input.gtf,
                "--bam", *list(input.bams),
                "--labels", *list(samples),
                "--data_type", params.data_type,
                "--stranded", params.stranded,
                "--analysis", *params.analysis.split(),
                "-o", params.outdir,
                "--prefix", params.prefix,
                "--threads", str(threads),
            ]
            if params.complete_genedb:
                cmd.append("--complete_genedb")
            if params.fl_data:
                cmd.append("--fl_data")
            if params.polya_trimmed and params.polya_trimmed != "none":
                cmd.extend(["--polya_trimmed", params.polya_trimmed])
            if params.extra:
                cmd.extend(params.extra.split())
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export HOME={home_dir}\n")
                f.write(f"export XDG_CONFIG_HOME={home_dir}/.config\n")
                f.write(f"export NUMBA_CACHE_DIR={numba_dir}\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during IsoQuant run: {e}")
            raise RuntimeError(f"Error during IsoQuant run: {e}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"IsoQuant run finished at {time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")


rule isoquant_result:
    input:
        tmodels = f"{subdir}/{prefix}.transcript_models.gtf",
        extended = f"{subdir}/{prefix}.extended_annotation.gtf",
        gene_counts = f"{subdir}/{prefix}.gene_grouped_file_name_counts.tsv",
        transcript_counts = f"{subdir}/{prefix}.transcript_grouped_file_name_counts.tsv",
        gene_tpm = f"{subdir}/{prefix}.gene_grouped_file_name_tpm.tsv",
        transcript_tpm = f"{subdir}/{prefix}.transcript_grouped_file_name_tpm.tsv",
        summary = f"{subdir}/{prefix}.summary_stats.json",
