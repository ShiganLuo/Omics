include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
sample_bams = config.get("sample_bams", {}) or {}

p = config.get("Params", {}).get("teposition", {})
rmsk_gtf = config.get("rmsk_gtf")
gene_gtf = config.get("gene_gtf")
cell_map_tsv = p.get("cell_map_tsv")

_formats = p.get("formats") or ["png", "svg"]
if isinstance(_formats, str):
    _formats = [_formats]
_units = p.get("units") or []
if isinstance(_units, str):
    _units = [_units]


def _exec_teposition(rule, script, sif, log_path, outdir, outputs, cmd,
                     threads):
    """Standard run-block body: dual-write receipt, execute inside the
    module SIF, SCRIPT_ONLY placeholder handling, structured logging."""
    open(log_path, "a").close()
    rule_logger = setup_logger(rule, log_file=log_path)
    start_ts = time.time()
    try:
        current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
        rule_logger.info(f"Start {rule} at {current_time}")
        os.makedirs(outdir, exist_ok=True)
        script_path = receipt_script(f"{rule}_{current_time}.sh")
        plain_script = os.path.join(outdir, f"{rule}.sh")
        full_cmd = ["apptainer", "exec", "--bind", "/data/16T", sif,
                    "python", script] + [str(c) for c in cmd]
        with open(script_path, "w") as f:
            f.write("#!/bin/bash\nset -euo pipefail\n")
            f.write(f"export OMP_NUM_THREADS={threads}\n")
            f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
            f.write(f"export MKL_NUM_THREADS={threads}\n")
            f.write(f"export NUMBA_NUM_THREADS={threads}\n")
            f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
            f.write(" ".join(shlex.quote(str(x)) for x in full_cmd) + "\n")
        rule_logger.info("Executing: " + " ".join(str(x) for x in full_cmd))
        shutil.copyfile(script_path, plain_script)
        if SCRIPT_ONLY:
            script_only_touch(outputs)
        else:
            import subprocess as _sp
            rc = _sp.call(f"bash {shlex.quote(plain_script)} >> "
                          f"{shlex.quote(log_path)} 2>&1", shell=True)
            if rc != 0:
                raise RuntimeError(f"{rule} failed with rc={rc}, "
                                   f"see {log_path}")
    except Exception as e:
        rule_logger.error(f"Error occurred during {rule}: {e}\n")
        raise RuntimeError(f"Error occurred during {rule}: {e}, you can "
                           f"check the log file {log_path} for more "
                           f"details.\n")
    finally:
        elapsed = time.time() - start_ts
        rule_logger.info(f"{rule} finished at "
                         f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())}"
                         f" (elapsed {elapsed:.1f}s)")


rule teposition_annotate:
    """Annotate every rmsk copy of the configured TE units against the gene
    models (position category + strand relation)."""
    input:
        rmsk = _require(rmsk_gtf, "rmsk_gtf", tool="teposition"),
        gene_gtf = _require(gene_gtf, "gene_gtf", tool="teposition"),
    output:
        per_copy = outdir + "/te_position_per_copy.tsv",
        summary = outdir + "/te_position_summary.tsv",
    log:
        logdir + "/teposition/teposition_annotate.log"
    threads: rule_res("teposition_annotate").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_annotate.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_annotate", input_size=input_size_named(input, "rmsk"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_annotate")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "annotate_gene_position.py"),
        sif_path = sif("teposition.yaml", "teposition_annotate"),
    run:
        _exec_teposition(
            rule="teposition_annotate", script=params.script,
            sif=params.sif_path, log_path=str(log), outdir=outdir,
            outputs=[output.per_copy, output.summary],
            cmd=[
                "--rmsk-gtf", str(input.rmsk),
                "--gene-gtf", str(input.gene_gtf),
                "--units", ",".join(_units),
                "--out-per-copy", str(output.per_copy),
                "--out-summary", str(output.summary),
            ], threads=threads)


rule teposition_count:
    """Count unique-read support per copy from the scTE BAMs (one unit)."""
    input:
        per_copy = outdir + "/te_position_per_copy.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        support = outdir + "/te_bam_read_support_per_copy.tsv",
    log:
        logdir + "/teposition/teposition_count.log"
    threads: rule_res("teposition_count").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_count.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_count", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_count")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "count_bam_reads.py"),
        sif_path = sif("teposition.yaml", "teposition_count"),
    run:
        cmd = [
            "--per-copy-tsv", str(input.per_copy),
            "--sample-bams", json.dumps(sample_bams),
            "--unit", str(p.get("count_unit")),
            "--out-tsv", str(output.support),
        ]
        if p.get("mapq_unique"):
            cmd += ["--mapq-unique", str(p.get("mapq_unique"))]
        if p.get("cats"):
            cats = p.get("cats")
            if isinstance(cats, list):
                cats = ",".join(cats)
            cmd += ["--cats", str(cats)]
        _exec_teposition(rule="teposition_count", script=params.script,
                         sif=params.sif_path, log_path=str(log),
                         outdir=outdir, outputs=[output.support],
                         cmd=cmd, threads=threads)


rule teposition_mapq:
    """MAPQ distribution probe over the counted copies (QC table)."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        dist = outdir + "/te_mapq_distribution.tsv",
    log:
        logdir + "/teposition/teposition_mapq.log"
    threads: rule_res("teposition_mapq").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_mapq.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_mapq", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_mapq")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "probe_mapq.py"),
        sif_path = sif("teposition.yaml", "teposition_mapq"),
    run:
        _exec_teposition(
            rule="teposition_mapq", script=params.script,
            sif=params.sif_path, log_path=str(log), outdir=outdir,
            outputs=[output.dist],
            cmd=[
                "--per-copy-tsv", str(input.per_copy),
                "--sample-bams", json.dumps(sample_bams),
                "--out-tsv", str(output.dist),
            ], threads=threads)


rule teposition_sensitivity:
    """Overlap-size sensitivity probe (QC tables)."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        sens = outdir + "/te_overlap_sensitivity.tsv",
        hist = outdir + "/te_overlap_histogram.tsv",
    log:
        logdir + "/teposition/teposition_sensitivity.log"
    threads: rule_res("teposition_sensitivity").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_sensitivity.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_sensitivity", input_size=input_size_named(
                input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_sensitivity")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "probe_overlap_sensitivity.py"),
        sif_path = sif("teposition.yaml", "teposition_sensitivity"),
    run:
        _exec_teposition(
            rule="teposition_sensitivity", script=params.script,
            sif=params.sif_path, log_path=str(log), outdir=outdir,
            outputs=[output.sens, output.hist],
            cmd=[
                "--per-copy-tsv", str(input.per_copy),
                "--sample-bams", json.dumps(sample_bams),
                "--out-tsv", str(output.sens),
                "--out-hist", str(output.hist),
            ], threads=threads)


rule teposition_celltype:
    """Attribute counted reads to cell types via the barcode map (only
    registered when cell_map_tsv is configured)."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
        cell_map = _require(cell_map_tsv, "cell_map_tsv",
                            tool="teposition"),
        bams = sorted(set(sample_bams.values())),
    output:
        celltype = outdir + "/te_reads_by_celltype.tsv",
        top_loci = outdir + "/te_reads_top_loci_by_celltype.tsv",
        checkpoint = outdir + "/te_reads_by_celltype_checkpoint.tsv",
    log:
        logdir + "/teposition/teposition_celltype.log"
    threads: rule_res("teposition_celltype").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_celltype.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_celltype", input_size=input_size_named(
                input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_celltype")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "assign_reads_celltype.py"),
        sif_path = sif("teposition.yaml", "teposition_celltype"),
    run:
        cmd = [
            "--per-copy-tsv", str(input.per_copy),
            "--cell-map-tsv", str(input.cell_map),
            "--sample-bams", json.dumps(sample_bams),
            "--out-celltype-tsv", str(output.celltype),
            "--out-top-loci-tsv", str(output.top_loci),
            "--out-checkpoint-tsv", str(output.checkpoint),
        ]
        if p.get("cats"):
            cats = p.get("cats")
            if isinstance(cats, list):
                cats = ",".join(cats)
            cmd += ["--cats", str(cats)]
        if p.get("top_n"):
            cmd += ["--top-n", str(p.get("top_n"))]
        _exec_teposition(rule="teposition_celltype", script=params.script,
                         sif=params.sif_path, log_path=str(log),
                         outdir=outdir,
                         outputs=[output.celltype, output.top_loci,
                                  output.checkpoint],
                         cmd=cmd, threads=threads)


rule teposition_fig_position:
    """Figure: position-category distribution of one TE unit."""
    input:
        per_copy = outdir + "/te_position_per_copy.tsv",
        summary = outdir + "/te_position_summary.tsv",
    output:
        figures = [outdir + "/te_gene_position." + fmt for fmt in _formats],
    log:
        logdir + "/teposition/teposition_fig_position.log"
    threads: rule_res("teposition_fig_position").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_fig_position.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_fig_position", attempt=attempt).get("mem_mb", 4000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_fig_position")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "plot_gene_position.py"),
        sif_path = sif("teposition.yaml", "teposition_fig_position"),
    run:
        cmd = [
            "--per-copy-tsv", str(input.per_copy),
            "--summary-tsv", str(input.summary),
            "--out-prefix", outdir + "/te_gene_position",
            "--dpi", str(p.get("dpi", 300)),
        ]
        if p.get("fig_unit"):
            cmd += ["--unit", str(p.get("fig_unit"))]
        for fmt in _formats:
            cmd += ["--format", fmt]
        _exec_teposition(rule="teposition_fig_position",
                         script=params.script, sif=params.sif_path,
                         log_path=str(log), outdir=outdir,
                         outputs=list(output.figures), cmd=cmd,
                         threads=threads)


rule teposition_fig_support:
    """Figure: unique-read support by category (non-read-through copies).
    Also writes the per-category summary TSV."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
    output:
        summary = outdir + "/te_bam_read_support_summary.tsv",
        figures = [outdir + "/te_bam_read_support." + fmt
                   for fmt in _formats],
    log:
        logdir + "/teposition/teposition_fig_support.log"
    threads: rule_res("teposition_fig_support").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_fig_support.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_fig_support", attempt=attempt).get("mem_mb", 4000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_fig_support")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "plot_read_support.py"),
        sif_path = sif("teposition.yaml", "teposition_fig_support"),
    run:
        cmd = [
            "--per-copy-tsv", str(input.per_copy),
            "--summary-tsv", str(output.summary),
            "--out-prefix", outdir + "/te_bam_read_support",
            "--dpi", str(p.get("dpi", 300)),
        ]
        for fmt in _formats:
            cmd += ["--format", fmt]
        _exec_teposition(rule="teposition_fig_support",
                         script=params.script, sif=params.sif_path,
                         log_path=str(log), outdir=outdir,
                         outputs=[output.summary] + list(output.figures),
                         cmd=cmd, threads=threads)


rule teposition_fig_celltype:
    """Figure: per-celltype read composition + top loci (with per-100
    normalization table). Only registered when cell_map_tsv is set."""
    input:
        celltype = outdir + "/te_reads_by_celltype.tsv",
        top_loci = outdir + "/te_reads_top_loci_by_celltype.tsv",
        cell_map = _require(cell_map_tsv, "cell_map_tsv",
                            tool="teposition"),
    output:
        norm = outdir + "/te_reads_by_celltype_per100.tsv",
        figures = [outdir + "/te_reads_celltype." + fmt for fmt in _formats],
    log:
        logdir + "/teposition/teposition_fig_celltype.log"
    threads: rule_res("teposition_fig_celltype").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_fig_celltype.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_fig_celltype", attempt=attempt).get("mem_mb", 4000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_fig_celltype")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "plot_reads_celltype.py"),
        sif_path = sif("teposition.yaml", "teposition_fig_celltype"),
    run:
        cmd = [
            "--celltype-tsv", str(input.celltype),
            "--top-loci-tsv", str(input.top_loci),
            "--cell-map-tsv", str(input.cell_map),
            "--out-prefix", outdir + "/te_reads_celltype",
            "--out-norm-tsv", str(output.norm),
            "--dpi", str(p.get("dpi", 300)),
        ]
        if p.get("sample_label"):
            cmd += ["--sample-label", json.dumps(p.get("sample_label"))]
        for fmt in _formats:
            cmd += ["--format", fmt]
        _exec_teposition(rule="teposition_fig_celltype",
                         script=params.script, sif=params.sif_path,
                         log_path=str(log), outdir=outdir,
                         outputs=[output.norm] + list(output.figures),
                         cmd=cmd, threads=threads)


rule teposition_result:
    """Panel rule: aggregate this module's deliverables as the node.py
    registration point (modules.md 收尾规则)."""

    input:
        per_copy = outdir + "/te_position_per_copy.tsv",
        summary = outdir + "/te_position_summary.tsv",
        support = outdir + "/te_bam_read_support_per_copy.tsv",
        mapq = outdir + "/te_mapq_distribution.tsv",
        sens = outdir + "/te_overlap_sensitivity.tsv",
        hist = outdir + "/te_overlap_histogram.tsv",
        support_summary = outdir + "/te_bam_read_support_summary.tsv",
        support_figures = [outdir + "/te_bam_read_support." + fmt
                           for fmt in _formats],
        position_figures = [outdir + "/te_gene_position." + fmt
                            for fmt in _formats],
