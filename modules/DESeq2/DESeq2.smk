include: "../common/common.smk"

indir = config.get("indir") or "data"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."
comparisons = config.get("comparisons", [])
geneIDAnno = config.get('genome',{}).get('geneIDAnno')
gtf = config.get('genome',{}).get('gtf')
gene_map = config.get('genome',{}).get('gene_map')

_formats = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TEcount", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TEcount", {}).get("dpi", 300)

rule DESeq2_TEcount:
    input:
        count_matrix = indir + "/TEcount/all_TEcount.tsv",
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
    benchmark: logdir + "/DESeq2/{contrast}.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "DESeq2_TEcount", input_size=sample_count(),
            attempt=attempt).get("mem_mb", 16000),
    params:
        DESeq2_script = ROOT_DIR + "/modules/DESeq2/bin/DESeq2.r",
        write_group_script = ROOT_DIR + "/modules/DESeq2/bin/write_group_tsv.py",
        annotation_script = ROOT_DIR + "/modules/DESeq2/bin/gene_id2name.py",
        geneIDAnno = geneIDAnno,
        outdir = outdir,
        gtf = gtf,
        gene_map = gene_map,
        formats = _formats,
        dpi = _dpi,

    conda:
        "DESeq2.yaml"
    container:
        sif("DESeq2.yaml", "DESeq2_TEcount")
    log:
        logdir + "/DESeq2/{contrast}.log"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("DESeq2_TEcount", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TEcount at {current_time}")
            sample_outdir = os.path.dirname(str(output.deseq2_results))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TEcount_{wildcards.contrast}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"DESeq2_TEcount.sh")
            control_group_name = comparisons[wildcards.contrast]["control_group_name"]
            experimental_group_name = comparisons[wildcards.contrast]["experimental_group_name"]
            if wildcards.contrast not in comparisons:
                raise ValueError(f"Group pair {wildcards.contrast} not found in comparisons configuration.")
            control_samples = comparisons[wildcards.contrast]["control_samples"]
            experimental_samples = comparisons[wildcards.contrast]["experimental_samples"]
            rule_logger.info(f"Control samples: {control_samples}")
            rule_logger.info(f"Experimental samples: {experimental_samples}")
            cmd1 = [
                "python", params.write_group_script,
                "-o", f"{sample_outdir}/group.tsv",
                "-c", ",".join(control_samples),
                "-t", ",".join(experimental_samples),
                "-p", control_group_name,
                "-e", experimental_group_name
            ]
            cmd2 = [
                "Rscript", params.DESeq2_script,
                "-m", "TEcount",
                "-i", input.count_matrix,
                "-g", f"{sample_outdir}/group.tsv",
                "-p", control_group_name, experimental_group_name,
                "-f", "heatmap", "volcano", "pca",
                "-o", sample_outdir,
                "-a", params.geneIDAnno,
                "-Tcm", "all",
                "-px", wildcards.contrast
            ]
            for fmt in params.formats:
                cmd2 += ["--format", str(fmt)]
            cmd2 += ["--dpi", str(params.dpi)]
            cmd3 = [
                "python", params.annotation_script,
                "-i",
                f"{sample_outdir}/{wildcards.contrast}.TEcount_Gene.tsv",
                f"{sample_outdir}/{wildcards.contrast}.TEcount_TE.tsv",
                f"{sample_outdir}/{wildcards.contrast}.TEcount_Gene_TE.tsv",
                "-g", params.gtf,
                "-m", params.gene_map
            ]

            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd1) + "\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd2) + "\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd3) + "\n")

            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during DESeq2 TEcount: {e}\n")
            raise RuntimeError(f"Error occurred during DESeq2 TEcount: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TEcount finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
