include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
bam_dir = config.get("bam_dir") or indir
bam_suffix = config.get("bam_suffix") or ""
fasta = config.get("genome", {}).get("fasta")
if not fasta:
    raise ValueError(
        "bismark_extract module requires 'genome.fasta' in config "
        "(needed by --cytosine_report --genome_folder)."
    )
contexts = config.get("Params", {}).get("bismark_extract", {}).get("contexts") or ["CpG"]


rule bismark_extract:
    """Per-sample methylation extraction (context reports, bedGraph, coverage,
    genome-wide cytosine report)."""
    input:
        bam = bam_dir + "/{sample_id}/{sample_id}" + bam_suffix + ".bam",
    output:
        context_reports = [
            outdir + "/{sample_id}/" + ctx + "_context_{sample_id}" + bam_suffix + ".txt.gz"
            for ctx in contexts
        ],
        bedgraph = outdir + "/{sample_id}/{sample_id}" + bam_suffix + ".bedGraph.gz",
        cov = outdir + "/{sample_id}/{sample_id}" + bam_suffix + ".bismark.cov.gz",
        cpg_report = outdir + "/{sample_id}/{sample_id}" + bam_suffix + ".CpG_report.txt.gz",
        cytosine_summary = outdir + "/{sample_id}/{sample_id}" + bam_suffix + ".cytosine_context_summary.txt",
    log:
        logdir + "/{sample_id}/bismark_extract.log"
    threads: rule_res("bismark_extract").get("threads", 4)
    benchmark: logdir + "/{sample_id}/bismark_extract.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bismark_extract", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../bismark.yaml"
    container:
        sif("../bismark.yaml", "bismark_extract")
    params:
        bismark = config.get("Procedure", {}).get("bismark") or "bismark",
        genome_folder = os.path.dirname(fasta),
        ignore = config.get("Params", {}).get("bismark_extract", {}).get("ignore", 0),
        ignore_3prime = config.get("Params", {}).get("bismark_extract", {}).get("ignore_3prime", 0),
        extra_args = config.get("Params", {}).get("bismark_extract", {}).get("extra_args"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bismark_extract", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bismark_extract for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bedgraph))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bismark_extract_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bismark_extract_{wildcards.sample_id}.sh")
            cmd = [
                params.bismark, "methylation_extractor",
                "--gzip", "--bedGraph", "--cytosine_report", "--comprehensive",
                "--multicore", str(threads),
                "--genome_folder", params.genome_folder,
                "--output_dir", sample_outdir,
            ]
            if params.ignore:
                cmd += ["--ignore", str(params.ignore)]
            if params.ignore_3prime:
                cmd += ["--ignore_3prime", str(params.ignore_3prime)]
            if params.extra_args:
                cmd += params.extra_args.split()
            cmd += [str(input.bam)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bismark_extract for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during bismark_extract for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bismark_extract for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bismark_extract_result:
    input:
        context_reports = expand(
            outdir + "/{s}/{ctx}_context_{s}" + bam_suffix + ".txt.gz",
            s=samples, ctx=contexts,
        ),
        bedgraph = expand(outdir + "/{s}/{s}" + bam_suffix + ".bedGraph.gz", s=samples),
        cov = expand(outdir + "/{s}/{s}" + bam_suffix + ".bismark.cov.gz", s=samples),
        cpg_report = expand(outdir + "/{s}/{s}" + bam_suffix + ".CpG_report.txt.gz", s=samples),
        cytosine_summary = expand(outdir + "/{s}/{s}" + bam_suffix + ".cytosine_context_summary.txt", s=samples),
