include: "../../common/common.smk"

indir = config.get("indir") or "data"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."
comparisons = config.get("comparisons") or {}

_formats_TEcount = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TEcount", {}).get("formats") or ["png"]
_formats_TElocal = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal", {}).get("formats") or ["png"]
_dpi_TEcount = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TEcount", {}).get("dpi", 300)
_dpi_TElocal = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal", {}).get("dpi", 300)
_manhattan_formats = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_manhattan", {}).get("formats") or ["png"]
_locus_box_formats = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("formats") or ["png"]
_subfamily_bar_formats = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("formats") or ["png"]
_manhattan_dpi = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_manhattan", {}).get("dpi", 300)
_locus_box_dpi = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("dpi", 300)
_subfamily_bar_dpi = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("dpi", 300)


def _te_inputs(wildcards, kind):
    """Declare the count matrix and genome annotations consumed by a DESeq2 rule.

    Args:
        wildcards: snakemake wildcards carrying ``genome``.
        kind: "TEcount" or "TElocal".

    Returns:
        dict of input files consumed by the rule.

    Raises:
        ValueError: a required genome reference key is missing or the file does
            not exist (message names the config key path).
    """
    references = config.get("genome", {}).get("references", {}).get(wildcards.genome) or {}
    if not references:
        raise ValueError(
            f"genome.references.{wildcards.genome} not found in config; "
            "fill the genome reference block for this genome"
        )
    files = {"count_matrix": f"{indir}/{wildcards.genome}/{wildcards.genome}_{kind}.tsv"}
    for key in ("geneIDAnno", "gtf", "gene_map"):
        value = references.get(key)
        if not value or not os.path.exists(value):
            raise ValueError(
                f"genome.references.{wildcards.genome}.{key} is missing or does not exist: "
                f"{value!r}; set it in the workflow config"
            )
        files[key] = value
    return files


def _tecount_inputs(wildcards=None):
    """Input files for the TEcount rule."""
    return _te_inputs(wildcards, "TEcount")


def _telocal_inputs(wildcards=None):
    """Input files for the TElocal rule."""
    return _te_inputs(wildcards, "TElocal")


def _telocal_loci(wildcards=None):
    """Resolve the TElocal locus index (.locInd) for per-locus coordinates.

    Raises:
        ValueError: ``genome.references.<genome>.TEind`` is not configured.
    """
    teind = (config.get("genome", {}).get("references", {})
             .get(wildcards.genome, {}).get("TEind"))
    if not teind:
        raise ValueError(
            f"genome.references.{wildcards.genome}.TEind (TElocal .locInd) "
            "not found in config"
        )
    return teind


rule DESeq2_TEcount:
    input:
        unpack(_tecount_inputs),
    output:
        deseq2_results = outdir + "/{genome}/{contrast}/TEcount/DESeq2.done",
        contrast_group = outdir + "/{genome}/{contrast}/TEcount/group.tsv",
        contrast_pca = [outdir + "/{genome}/{contrast}/TEcount/PCA/{contrast}.cpmPCA." + fmt for fmt in _formats_TEcount],
        contrast_gene_volcano = [outdir + "/{genome}/{contrast}/TEcount/volcano/{contrast}.TEcount_Gene_volcano." + fmt for fmt in _formats_TEcount],
        contrast_gene_heatmap = [outdir + "/{genome}/{contrast}/TEcount/heatmap/{contrast}.TEcount_Gene_updown." + fmt for fmt in _formats_TEcount],
        contrast_gene_updown = outdir + "/{genome}/{contrast}/TEcount/upDown/{contrast}.TEcount_Gene_updown.tsv",
        contrast_te_updown = outdir + "/{genome}/{contrast}/TEcount/upDown/{contrast}.TEcount_TE_updown.tsv",
        contrast_gene_te_updown = outdir + "/{genome}/{contrast}/TEcount/upDown/{contrast}.TEcount_Gene_TE_updown.tsv",
        contrast_gene_name = outdir + "/{genome}/{contrast}/TEcount/{contrast}.TEcount_Gene.name.tsv",
        contrast_te_name = outdir + "/{genome}/{contrast}/TEcount/{contrast}.TEcount_TE.name.tsv",
        contrast_gene_te_name = outdir + "/{genome}/{contrast}/TEcount/{contrast}.TEcount_Gene_TE.name.tsv",
        contrast_gene = outdir + "/{genome}/{contrast}/TEcount/{contrast}.TEcount_Gene.tsv",
        contrast_te = outdir + "/{genome}/{contrast}/TEcount/{contrast}.TEcount_TE.tsv",
        contrast_gene_te = outdir + "/{genome}/{contrast}/TEcount/{contrast}.TEcount_Gene_TE.tsv",
    threads: rule_res("DESeq2_TEcount").get("threads", 4)
    benchmark: logdir + "/DESeq2/{genome}/{contrast}.TEcount.benchmark.tsv"
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "DESeq2_TEcount", input_size=sample_count(),
            attempt=attempt).get("mem_mb", 16000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        rscript = config.get("Procedure", {}).get("Rscript") or "Rscript",
        engine = ROOT_DIR + "/modules/DESeq2/bin/run_deseq2.py",
        control_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_group_name"),
        experimental_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_group_name"),
        control_samples = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_samples") or [],
        experimental_samples = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_samples") or [],
        formats = _formats_TEcount,
        dpi = _dpi_TEcount,
    conda:
        "../DESeq2.yaml"
    container:
        sif("../DESeq2.yaml", "DESeq2_TEcount")
    log:
        logdir + "/DESeq2/{genome}/{contrast}.TEcount.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("DESeq2_TEcount", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TEcount for {wildcards.genome}/{wildcards.contrast} at {current_time}")
            sample_outdir = os.path.dirname(str(output.deseq2_results))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TEcount_{wildcards.genome}_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"DESeq2_TEcount_{wildcards.genome}_{wildcards.contrast}.sh")
            if not params.control_group_name or not params.experimental_group_name:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} not found in config; "
                    "register the control/experimental group names for this contrast"
                )
            if not params.control_samples or not params.experimental_samples:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} lacks samples; "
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
            rule_logger.error(f"Error occurred during DESeq2 TEcount for {wildcards.genome}/{wildcards.contrast}: {e}\n")
            raise RuntimeError(
                f"Error occurred during DESeq2 TEcount for {wildcards.genome}/{wildcards.contrast}: {e}, "
                f"you can check the log file {log_path} for more details.\n"
            )
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TEcount for {wildcards.genome}/{wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule DESeq2_TElocal:
    input:
        unpack(_telocal_inputs),
    output:
        deseq2_results = outdir + "/{genome}/{contrast}/TElocal/DESeq2.done",
        contrast_group = outdir + "/{genome}/{contrast}/TElocal/group.tsv",
        contrast_pca = [outdir + "/{genome}/{contrast}/TElocal/PCA/{contrast}.cpmPCA." + fmt for fmt in _formats_TElocal],
        contrast_gene_volcano = [outdir + "/{genome}/{contrast}/TElocal/volcano/{contrast}.TElocal_Gene_volcano." + fmt for fmt in _formats_TElocal],
        contrast_gene_heatmap = [outdir + "/{genome}/{contrast}/TElocal/heatmap/{contrast}.TElocal_Gene_updown." + fmt for fmt in _formats_TElocal],
        contrast_gene_updown = outdir + "/{genome}/{contrast}/TElocal/upDown/{contrast}.TElocal_Gene_updown.tsv",
        contrast_te_updown = outdir + "/{genome}/{contrast}/TElocal/upDown/{contrast}.TElocal_TE_updown.tsv",
        contrast_gene_te_updown = outdir + "/{genome}/{contrast}/TElocal/upDown/{contrast}.TElocal_Gene_TE_updown.tsv",
        contrast_gene_name = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_Gene.name.tsv",
        contrast_te_name = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_TE.name.tsv",
        contrast_gene_te_name = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_Gene_TE.name.tsv",
        contrast_gene = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_Gene.tsv",
        contrast_te = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_TE.tsv",
        contrast_gene_te = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_Gene_TE.tsv",
    threads: rule_res("DESeq2_TElocal").get("threads", 4)
    benchmark: logdir + "/DESeq2/{genome}/{contrast}.TElocal.benchmark.tsv"
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "DESeq2_TElocal", input_size=sample_count(),
            attempt=attempt).get("mem_mb", 16000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        rscript = config.get("Procedure", {}).get("Rscript") or "Rscript",
        engine = ROOT_DIR + "/modules/DESeq2/bin/run_deseq2.py",
        control_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_group_name"),
        experimental_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_group_name"),
        control_samples = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_samples") or [],
        experimental_samples = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_samples") or [],
        formats = _formats_TElocal,
        dpi = _dpi_TElocal,
    conda:
        "../DESeq2.yaml"
    container:
        sif("../DESeq2.yaml", "DESeq2_TElocal")
    log:
        logdir + "/DESeq2/{genome}/{contrast}.TElocal.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("DESeq2_TElocal", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TElocal for {wildcards.genome}/{wildcards.contrast} at {current_time}")
            sample_outdir = os.path.dirname(str(output.deseq2_results))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TElocal_{wildcards.genome}_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"DESeq2_TElocal_{wildcards.genome}_{wildcards.contrast}.sh")
            if not params.control_group_name or not params.experimental_group_name:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} not found in config; "
                    "register the control/experimental group names for this contrast"
                )
            if not params.control_samples or not params.experimental_samples:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} lacks samples; "
                    "fill control_samples and experimental_samples for this contrast"
                )
            cmd = [
                params.python, params.engine,
                "--mode", "TElocal",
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
            rule_logger.error(f"Error occurred during DESeq2 TElocal for {wildcards.genome}/{wildcards.contrast}: {e}\n")
            raise RuntimeError(
                f"Error occurred during DESeq2 TElocal for {wildcards.genome}/{wildcards.contrast}: {e}, "
                f"you can check the log file {log_path} for more details.\n"
            )
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TElocal for {wildcards.genome}/{wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule DESeq2_TElocal_manhattan:
    input:
        deseq = outdir + "/{genome}/{contrast}/TElocal/{contrast}.TElocal_TE.tsv",
        group = outdir + "/{genome}/{contrast}/TElocal/group.tsv",
        loci = _telocal_loci,
    output:
        manhattan = [outdir + "/{genome}/{contrast}/TElocal/manhattan/{contrast}.manhattan." + fmt for fmt in _manhattan_formats],
    threads: rule_res("DESeq2_TElocal_manhattan").get("threads", 2)
    benchmark: logdir + "/DESeq2/{genome}/{contrast}.manhattan.benchmark.tsv"
    resources:
        mem_mb=rule_res("DESeq2_TElocal_manhattan").get("mem_mb", 8000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        figure_script = ROOT_DIR + "/modules/DESeq2/bin/te_manhattan.py",
        control_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_group_name"),
        experimental_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_group_name"),
        highlight_families = lambda wildcards: list(config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_manhattan", {}).get("highlight_families", {}).get(wildcards.genome, {}).get(wildcards.contrast, [])),
        label_top = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_manhattan", {}).get("label_top", 10),
        ylabel = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_manhattan", {}).get("ylabel", "log2(1+|delta TPM|)"),
        formats = _manhattan_formats,
        dpi = _manhattan_dpi,
    conda:
        "../tefig.yaml"
    container:
        sif("../tefig.yaml", "DESeq2_TElocal_manhattan")
    log:
        logdir + "/DESeq2/{genome}/{contrast}.manhattan.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("DESeq2_TElocal_manhattan", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TElocal manhattan for {wildcards.genome}/{wildcards.contrast} at {current_time}")
            fig_outdir = os.path.dirname(str(list(output)[0]))
            os.makedirs(fig_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TElocal_manhattan_{wildcards.genome}_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(fig_outdir, f"DESeq2_TElocal_manhattan_{wildcards.genome}_{wildcards.contrast}.sh")
            if not params.control_group_name or not params.experimental_group_name:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} not found in config; "
                    "register the control/experimental group names for this contrast"
                )
            cmd = [
                params.python, params.figure_script,
                "--deseq", str(input.deseq),
                "--group", str(input.group),
                "--control", str(params.control_group_name),
                "--experiment", str(params.experimental_group_name),
                "--loci-tsv", str(input.loci),
                "--signif-col", "padj", "--signif-thresh", "0.05",
                "--value-thresh", "0", "--burst-sign", "up",
                "--y-transform", "log2", "--y-break-auto",
                "--label-top", str(params.label_top),
                "--ylabel", str(params.ylabel),
                "--hline", "0",
                "-o", fig_outdir,
                "--out-prefix", f"{wildcards.contrast}.manhattan",
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            for family in params.highlight_families:
                cmd += ["--highlight-family", str(family)]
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
            rule_logger.error(f"Error occurred during DESeq2 TElocal manhattan for {wildcards.genome}/{wildcards.contrast}: {e}\n")
            raise RuntimeError(
                f"Error occurred during DESeq2 TElocal manhattan for {wildcards.genome}/{wildcards.contrast}: {e}, "
                f"you can check the log file {log_path} for more details.\n"
            )
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TElocal manhattan for {wildcards.genome}/{wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule DESeq2_TElocal_locus_boxplot:
    input:
        matrix = indir + "/{genome}/{genome}_TElocal.tsv",
        annotation = outdir + "/{genome}/{contrast}/TElocal/group.tsv",
        loci = _telocal_loci,
    output:
        locus_box = [outdir + "/{genome}/{contrast}/TElocal/locus_box/{contrast}.locus_box." + fmt for fmt in _locus_box_formats],
    threads: rule_res("DESeq2_TElocal_locus_boxplot").get("threads", 2)
    benchmark: logdir + "/DESeq2/{genome}/{contrast}.locus_box.benchmark.tsv"
    resources:
        mem_mb=rule_res("DESeq2_TElocal_locus_boxplot").get("mem_mb", 8000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        figure_script = ROOT_DIR + "/modules/DESeq2/bin/te_locus_boxplot.py",
        control_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_group_name"),
        experimental_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_group_name"),
        families = lambda wildcards: list(config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("families", {}).get(wildcards.genome, {}).get(wildcards.contrast, [])),
        match_field = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("match_field", "subfamily"),
        match_mode = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("match_mode", "exact"),
        normalize = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("normalize", "log2tpm"),
        kind = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_locus_boxplot", {}).get("kind", "box"),
        formats = _locus_box_formats,
        dpi = _locus_box_dpi,
    conda:
        "../tefig.yaml"
    container:
        sif("../tefig.yaml", "DESeq2_TElocal_locus_boxplot")
    log:
        logdir + "/DESeq2/{genome}/{contrast}.locus_box.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("DESeq2_TElocal_locus_boxplot", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TElocal locus boxplot for {wildcards.genome}/{wildcards.contrast} at {current_time}")
            fig_outdir = os.path.dirname(str(list(output)[0]))
            os.makedirs(fig_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TElocal_locus_boxplot_{wildcards.genome}_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(fig_outdir, f"DESeq2_TElocal_locus_boxplot_{wildcards.genome}_{wildcards.contrast}.sh")
            if not params.control_group_name or not params.experimental_group_name:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} not found in config; "
                    "register the control/experimental group names for this contrast"
                )
            if not params.families:
                raise ValueError(
                    f"Params.DESeq2.DESeq2_TElocal_locus_boxplot.families[{wildcards.genome}][{wildcards.contrast}] "
                    "is empty; configure the TE family patterns to plot"
                )
            cmd = [
                params.python, params.figure_script,
                "--matrix", str(input.matrix),
                "--annotation", str(input.annotation),
                "--match-field", str(params.match_field),
                "--match-mode", str(params.match_mode),
                "--normalize", str(params.normalize),
                "--kind", str(params.kind),
                "--group-order", f"{params.control_group_name},{params.experimental_group_name}",
                "--loci-tsv", str(input.loci),
                "-o", fig_outdir,
                "--out-prefix", f"{wildcards.contrast}.locus_box",
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            for family in params.families:
                cmd += ["--family", str(family)]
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
            rule_logger.error(f"Error occurred during DESeq2 TElocal locus boxplot for {wildcards.genome}/{wildcards.contrast}: {e}\n")
            raise RuntimeError(
                f"Error occurred during DESeq2 TElocal locus boxplot for {wildcards.genome}/{wildcards.contrast}: {e}, "
                f"you can check the log file {log_path} for more details.\n"
            )
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TElocal locus boxplot for {wildcards.genome}/{wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule DESeq2_TElocal_subfamily_bar:
    input:
        matrix = indir + "/{genome}/{genome}_TElocal.tsv",
        annotation = outdir + "/{genome}/{contrast}/TElocal/group.tsv",
        loci = _telocal_loci,
    output:
        subfamily_bar = [outdir + "/{genome}/{contrast}/TElocal/subfamily_bar/{contrast}.subfamily_bar." + fmt for fmt in _subfamily_bar_formats],
    threads: rule_res("DESeq2_TElocal_subfamily_bar").get("threads", 2)
    benchmark: logdir + "/DESeq2/{genome}/{contrast}.subfamily_bar.benchmark.tsv"
    resources:
        mem_mb=rule_res("DESeq2_TElocal_subfamily_bar").get("mem_mb", 8000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        figure_script = ROOT_DIR + "/modules/DESeq2/bin/te_subfamily_bar.py",
        control_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("control_group_name"),
        experimental_group_name = lambda wildcards: (comparisons.get(wildcards.genome, {}).get(wildcards.contrast, {}) or {}).get("experimental_group_name"),
        families = lambda wildcards: list(config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("families", {}).get(wildcards.genome, {}).get(wildcards.contrast, [])),
        match_field = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("match_field", "subfamily"),
        match_mode = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("match_mode", "exact"),
        value = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("value", "total"),
        normalize = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("normalize", "tpm"),
        yscale = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("yscale", "linear"),
        ylabel = config.get("Params", {}).get("DESeq2", {}).get("DESeq2_TElocal_subfamily_bar", {}).get("ylabel", "TPM"),
        formats = _subfamily_bar_formats,
        dpi = _subfamily_bar_dpi,
    conda:
        "../tefig.yaml"
    container:
        sif("../tefig.yaml", "DESeq2_TElocal_subfamily_bar")
    log:
        logdir + "/DESeq2/{genome}/{contrast}.subfamily_bar.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("DESeq2_TElocal_subfamily_bar", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DESeq2 TElocal subfamily bar for {wildcards.genome}/{wildcards.contrast} at {current_time}")
            fig_outdir = os.path.dirname(str(list(output)[0]))
            os.makedirs(fig_outdir, exist_ok=True)
            script = receipt_script(f"DESeq2_TElocal_subfamily_bar_{wildcards.genome}_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(fig_outdir, f"DESeq2_TElocal_subfamily_bar_{wildcards.genome}_{wildcards.contrast}.sh")
            if not params.control_group_name or not params.experimental_group_name:
                raise ValueError(
                    f"comparisons.{wildcards.genome}.{wildcards.contrast} not found in config; "
                    "register the control/experimental group names for this contrast"
                )
            if not params.families:
                raise ValueError(
                    f"Params.DESeq2.DESeq2_TElocal_subfamily_bar.families[{wildcards.genome}][{wildcards.contrast}] "
                    "is empty; configure the TE family patterns to plot"
                )
            cmd = [
                params.python, params.figure_script,
                "--matrix", str(input.matrix),
                "--annotation", str(input.annotation),
                "--match-field", str(params.match_field),
                "--match-mode", str(params.match_mode),
                "--value", str(params.value),
                "--normalize", str(params.normalize),
                "--yscale", str(params.yscale),
                "--group-order", f"{params.control_group_name},{params.experimental_group_name}",
                "--loci-tsv", str(input.loci),
                "--ylabel", str(params.ylabel),
                "-o", fig_outdir,
                "--out-prefix", f"{wildcards.contrast}.subfamily_bar",
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            for family in params.families:
                cmd += ["--family", str(family)]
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
            rule_logger.error(f"Error occurred during DESeq2 TElocal subfamily bar for {wildcards.genome}/{wildcards.contrast}: {e}\n")
            raise RuntimeError(
                f"Error occurred during DESeq2 TElocal subfamily bar for {wildcards.genome}/{wildcards.contrast}: {e}, "
                f"you can check the log file {log_path} for more details.\n"
            )
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DESeq2 TElocal subfamily bar for {wildcards.genome}/{wildcards.contrast} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule DESeq2_result:
    input:
        tecount_done = outdir + "/{genome}/{contrast}/TEcount/DESeq2.done",
        telocal_done = outdir + "/{genome}/{contrast}/TElocal/DESeq2.done",
