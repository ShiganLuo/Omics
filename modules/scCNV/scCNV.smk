include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."


def _scnv_formats():
    fmts = config.get("Params", {}).get("scCNV", {}).get("formats") or ["png"]
    if isinstance(fmts, str):
        return [fmts]
    return [str(f) for f in fmts]


formats = _scnv_formats()
method = config.get("Params", {}).get("scCNV", {}).get("method") or "infercnv"
tissues = (config.get("Params", {}).get("scCNV", {}).get("tissues")
           or list((config.get("tissue_samples") or {}).keys()))
counters = config.get("Params", {}).get("scCNV", {}).get("counters") or []
units = [(str(t), str(c)) for t in tissues for c in counters]

if method == "copykat":
    plot_names = ["cnv_umap_celltype", "cnv_umap_cnv_leiden", "cnv_umap_burden",
                  "cnv_umap_expression_burden", "cnv_burden_by_celltype",
                  "cnv_umap_copykat_prediction"]
    table_files = ["cnv_scores.tsv", "cnv_celltype_summary.tsv",
                   "cnv_cluster_summary.tsv", "cnv_sample_summary.tsv"]
else:
    plot_names = ["cnv_heatmap_celltype", "cnv_heatmap_cnv_leiden",
                  "cnv_umap_celltype", "cnv_umap_cnv_leiden", "cnv_umap_burden",
                  "cnv_umap_expression_burden", "cnv_burden_by_celltype"]
    table_files = ["cnv_scores.tsv", "cnv_celltype_summary.tsv",
                   "cnv_cluster_summary.tsv", "cnv_sample_summary.tsv",
                   "cnv_celltype_chrom.tsv"]

unit_dir = outdir + "/{tissue}/{counter}"
done_file = outdir + "/scCNV.done"


def scnv_inputs(wildcards):
    """Resolve per-unit inputs; counts h5ad only enters the copykat DAG."""
    base = (f"{config.get('indir') or 'input'}/{wildcards.tissue}"
            f"/{wildcards.tissue}_{wildcards.counter}")
    auto_suffix = (config.get("Params", {}).get("scCNV", {}).get("h5ad_auto_suffix")
                   or "auto")
    files = {
        "h5ad_auto": base + f"_{auto_suffix}.h5ad",
        "gtf": _require(config.get("genome", {}).get("gtf") or "",
                        "genome.references.<genome>.gtf", "scCNV"),
    }
    if (config.get("Params", {}).get("scCNV", {}).get("method") or "infercnv") == "copykat":
        counts_suffix = (config.get("Params", {}).get("scCNV", {}).get("h5ad_counts_suffix")
                         or "merged")
        files["h5ad_counts"] = base + f"_{counts_suffix}.h5ad"
    return files


def _unit_outputs(tissue: str, counter: str):
    dir_path = f"{outdir}/{tissue}/{counter}"
    pfx = f"{dir_path}/{tissue}_{counter}"
    out = [pfx + "_" + name for name in table_files]
    out.append(pfx + "_scCNV.h5ad")
    out.append(dir_path + "/README.md")
    for name in plot_names:
        for fmt in formats:
            out.append(f"{pfx}_{name}.{fmt}")
    return out


all_targets = [f for (t, c) in units for f in _unit_outputs(t, c)]


rule scCNV_run:
    """Infer scRNA-seq CNV, summaries and figures for one (tissue, counter) unit."""
    input:
        unpack(scnv_inputs),
    output:
        tables=[unit_dir + "/{tissue}_{counter}_" + name for name in table_files],
        h5ad=unit_dir + "/{tissue}_{counter}_scCNV.h5ad",
        readme=unit_dir + "/README.md",
        plots=[unit_dir + "/{tissue}_{counter}_" + name + "." + fmt
               for name in plot_names for fmt in formats],
    log:
        logdir + "/scCNV/{tissue}/{counter}/scCNV_run.log"
    benchmark: logdir + "/scCNV/{tissue}/{counter}/scCNV_run.benchmark.tsv"
    threads: rule_res("scCNV_run").get("threads", 8)
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "scCNV_run", input_size=input_size_named(input, "h5ad_auto"),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "scCNV.yaml"
    container:
        sif("scCNV.yaml", "scCNV_run")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/scCNV/bin/scCNV.py",
        method=config.get("Params", {}).get("scCNV", {}).get("method") or "infercnv",
        gtf_gene_field=config.get("Params", {}).get("scCNV", {}).get("gtf_gene_field") or "auto",
        annotation_key=config.get("Params", {}).get("scCNV", {}).get("annotation_key") or "cell_type",
        cluster_key=config.get("Params", {}).get("scCNV", {}).get("cluster_key") or "leiden",
        reference_key=config.get("Params", {}).get("scCNV", {}).get("reference_key") or "cell_type",
        reference_categories=config.get("Params", {}).get("scCNV", {}).get("reference_categories") or [],
        window_size=config.get("Params", {}).get("scCNV", {}).get("window_size", 100),
        step=config.get("Params", {}).get("scCNV", {}).get("step", 10),
        lfc_clip=config.get("Params", {}).get("scCNV", {}).get("lfc_clip", 3.0),
        dynamic_threshold=config.get("Params", {}).get("scCNV", {}).get("dynamic_threshold", 1.5),
        chunksize=config.get("Params", {}).get("scCNV", {}).get("chunksize", 1000),
        exclude_chromosomes=config.get("Params", {}).get("scCNV", {}).get("exclude_chromosomes") or [],
        sex_chromosomes=config.get("genome", {}).get("sex_chroms") or [],
        organism=config.get("genome", {}).get("organism")
        or config.get("Params", {}).get("scCNV", {}).get("organism") or "",
        copykat_segmentation_cut=config.get("Params", {}).get("scCNV", {}).get("copykat_segmentation_cut", 0.1),
        copykat_distance=config.get("Params", {}).get("scCNV", {}).get("copykat_distance") or "euclidean",
        copykat_min_genes_chr=config.get("Params", {}).get("scCNV", {}).get("copykat_min_genes_chr", 5),
        copykat_cell_line=config.get("Params", {}).get("scCNV", {}).get("copykat_cell_line") or "no",
        copykat_window_size=config.get("Params", {}).get("scCNV", {}).get("copykat_window_size", 25),
        cnv_pca_components=config.get("Params", {}).get("scCNV", {}).get("cnv_pca_components", 50),
        cnv_n_neighbors=config.get("Params", {}).get("scCNV", {}).get("cnv_n_neighbors", 15),
        cnv_leiden_resolution=config.get("Params", {}).get("scCNV", {}).get("cnv_leiden_resolution", 1.0),
        burden_threshold=config.get("Params", {}).get("scCNV", {}).get("burden_threshold"),
        heatmap_vmax=config.get("Params", {}).get("scCNV", {}).get("heatmap_vmax", 0.0),
        formats=formats,
        dpi=config.get("Params", {}).get("scCNV", {}).get("dpi", 300),
        seed=config.get("Params", {}).get("scCNV", {}).get("seed", 0),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("scCNV_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start scCNV for {wildcards.tissue}/{wildcards.counter} at {current_time}")
            sample_outdir = os.path.dirname(str(output.h5ad))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(
                f"scCNV_run_{wildcards.tissue}_{wildcards.counter}_{current_time}.sh")
            plain_script = os.path.join(
                sample_outdir, f"scCNV_run_{wildcards.tissue}_{wildcards.counter}.sh")
            cmd = [
                params.python, params.script,
                "-i", str(input.h5ad_auto),
                "-g", str(input.gtf),
                "-o", sample_outdir,
                "-x", f"{wildcards.tissue}_{wildcards.counter}",
                "-m", str(params.method),
                "-I", str(params.gtf_gene_field),
                "-a", str(params.annotation_key),
                "-c", str(params.cluster_key),
                "-r", str(params.reference_key),
                "-w", str(params.window_size),
                "-s", str(params.step),
                "-l", str(params.lfc_clip),
                "-d", "0" if params.dynamic_threshold is None else str(params.dynamic_threshold),
                "-z", str(params.chunksize),
                "-O", str(params.organism),
                "-q", str(params.copykat_segmentation_cut),
                "--copykat-distance", str(params.copykat_distance),
                "--copykat-min-genes-chr", str(params.copykat_min_genes_chr),
                "--copykat-cell-line", str(params.copykat_cell_line),
                "--copykat-window-size", str(params.copykat_window_size),
                "-p", str(params.cnv_pca_components),
                "-n", str(params.cnv_n_neighbors),
                "-k", str(params.cnv_leiden_resolution),
                "-V", str(params.heatmap_vmax if params.heatmap_vmax is not None else 0.0),
                "-D", str(params.dpi),
                "-T", str(threads),
                "-S", str(params.seed),
                "-L", log_path,
            ]
            if params.method == "copykat":
                cmd += ["-C", str(input.h5ad_counts)]
            refs = params.reference_categories
            if isinstance(refs, str):
                refs = [refs]
            if refs:
                cmd += ["-R", *[str(x) for x in refs]]
            if params.exclude_chromosomes:
                cmd += ["-e", *[str(x) for x in params.exclude_chromosomes]]
            if params.sex_chromosomes:
                cmd += ["-X", *[str(x) for x in params.sex_chromosomes]]
            if params.burden_threshold is not None:
                cmd += ["-t", str(params.burden_threshold)]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error during scCNV for {wildcards.tissue}/{wildcards.counter}: {e}\n")
            raise RuntimeError(
                f"Error during scCNV for {wildcards.tissue}/{wildcards.counter}: {e}, "
                f"check the log file {log_path} for details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"scCNV for {wildcards.tissue}/{wildcards.counter} finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")


rule scCNV_done:
    """Write the sentinel node.py registers once every unit finished."""
    input:
        all_targets,
    output:
        done=done_file,
    log:
        logdir + "/scCNV/scCNV_done.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("scCNV_done", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start scCNV_done at {current_time}")
            os.makedirs(os.path.dirname(str(output.done)), exist_ok=True)
            with open(str(output.done), "w") as fh:
                fh.write(current_time + "\n")
            rule_logger.info(f"scCNV analysis completed at {current_time}")
        except Exception as e:
            rule_logger.error(f"Error occurred during scCNV_done: {e}\n")
            raise RuntimeError(
                f"Error occurred during scCNV_done: {e}, check the log file "
                f"{log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"scCNV_done finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule scCNV_result:
    """Panel rule: every unit's outputs plus the sentinel."""
    input:
        units=all_targets,
        done=done_file,
