include: "../common/common.smk"

indir = config.get("indir") or "data"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."
comparisons = config.get("comparisons") or {}

_formats = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TEcount", {}).get("formats") or ["png"]
_dpi = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TEcount", {}).get("dpi", 300)


def _tecount_inputs(wildcards=None):
    """Declare the TEcount count matrix and genome annotations for the contrast rule.

    Raises:
        ValueError: a genome reference key is missing or the file does not
            exist (message names the config key path).
    """
    files = {"count_matrix": indir + "/TEcount/all_TEcount.tsv"}
    for key in ("geneIDAnno", "gtf", "gene_map"):
        value = config.get("genome", {}).get(key)
        if not value or not os.path.exists(value):
            raise ValueError(
                f"genome.{key} is missing or does not exist: {value!r}; "
                "set it in the workflow config"
            )
        files[key] = value
    return files


rule DESeq2_TEcount:
    input:
        unpack(_tecount_inputs),
    output:
        deseq2_results = outdir + "/{contrast}/DESeq2.done",
        contrast_group = outdir + "/{contrast}/group.tsv",
        contrast_pca = [outdir + "/{contrast}/PCA/{contrast}.cpmPCA." + fmt for fmt in _formats],
        contrast_gene_volcano = [outdir + "/{contrast}/volcano/{contrast}.TEcount_Gene_volcano." + fmt for fmt in _formats],
        contrast_gene_heatmap = [outdir + "/{contrast}/heatmap/{contrast}.TEcount_Gene_updown." + fmt for fmt in _formats],
        contrast_gene_updown = outdir + "/{contrast}/upDown/{contrast}.TEcount_Gene_updown.tsv",
        contrast_te_updown = outdir + "/{contrast}/upDown/{contrast}.TEcount_TE_updown.tsv",
        contrast_gene_te_updown = outdir + "/{contrast}/upDown/{contrast}.TEcount_Gene_TE_updown.tsv",
        contrast_gene_name = outdir + "/{contrast}/TEcount/{contrast}.TEcount_Gene.name.tsv",
        contrast_te_name = outdir + "/{contrast}/TEcount/{contrast}.TEcount_TE.name.tsv",
        contrast_gene_te_name = outdir + "/{contrast}/TEcount/{contrast}.TEcount_Gene_TE.name.tsv",
        contrast_gene = outdir + "/{contrast}/TEcount/{contrast}.TEcount_Gene.tsv",
        contrast_te = outdir + "/{contrast}/TEcount/{contrast}.TEcount_TE.tsv",
        contrast_gene_te = outdir + "/{contrast}/TEcount/{contrast}.TEcount_Gene_TE.tsv",
    threads: rule_res("DESeq2_TEcount").get("threads", 4)
    benchmark: logdir + "/DESeq2/{contrast}.TEcount.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "DESeq2_TEcount", input_size=sample_count(),
            attempt=attempt).get("mem_mb", 16000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        rscript = config.get("Procedure", {}).get("Rscript") or "Rscript",
        engine = ROOT_DIR + "/modules/DESeq2/bin/run_deseq2.py",
        control_group_name = lambda wildcards: (comparisons.get(wildcards.contrast, {}) or {}).get("control_group_name"),
        experimental_group_name = lambda wildcards: (comparisons.get(wildcards.contrast, {}) or {}).get("experimental_group_name"),
        control_samples = lambda wildcards: (comparisons.get(wildcards.contrast, {}) or {}).get("control_samples") or [],
        experimental_samples = lambda wildcards: (comparisons.get(wildcards.contrast, {}) or {}).get("experimental_samples") or [],
        formats = _formats,
        dpi = _dpi,
    conda:
        "DESeq2.yaml"
    container:
        sif("DESeq2.yaml", "DESeq2_TEcount")
    log:
        logdir + "/DESeq2/{contrast}.TEcount.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("DESeq2_TEcount", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TEcount for contrast {wildcards.contrast} at {current_time}")
            sample_outdir = os.path.dirname(str(output.deseq2_results))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TEcount_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"DESeq2_TEcount_{wildcards.contrast}.sh")
            if not params.control_group_name or not params.experimental_group_name:
                raise ValueError(
                    f"comparisons.{wildcards.contrast} not found in config; "
                    "register the control/experimental group names for this contrast"
                )
            if not params.control_samples or not params.experimental_samples:
                raise ValueError(
                    f"comparisons.{wildcards.contrast} lacks samples; "
                    "fill control_samples and experimental_samples for this contrast"
                )
            cmd = [
                params.python, params.engine,
                "--mode", "TEcount",
                "--matrix", str(input.count_matrix),
                "--outdir", sample_outdir,
                "--prefix", str(wildcards.contrast),
                "--control-group", str(params.control_group_name),
                "--experimental-group", str(params.experimental_group_name),
                "--control-samples", ",".join(str(s) for s in params.control_samples),
                "--experimental-samples", ",".join(str(s) for s in params.experimental_samples),
                "--gene-annotation", str(input.geneIDAnno),
                "--gtf", str(input.gtf),
                "--gene-map", str(input.gene_map),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during DESeq2 TEcount for contrast {wildcards.contrast}: {e}\n")
            raise RuntimeError(
                f"Error occurred during DESeq2 TEcount for contrast {wildcards.contrast}: {e}, "
                f"you can check the log file {log_path} for more details.\n"
            )
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TEcount for contrast {wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule DESeq2_result:
    input:
        deseq2_results = outdir + "/{contrast}/DESeq2.done",
