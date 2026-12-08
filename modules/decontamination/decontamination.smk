include: "../common/common.smk"
import json  # noqa: E402  (common.smk 未导入而本模块需要的包)

outdir = config.get("outdir", "output/decontamination")
logdir = config.get("logdir", "log")
ROOT_DIR = config.get("ROOT_DIR", ".")

decontamination_tissues = [str(t) for t in (config.get("tissues") or [])]
decontamination_formats = (config.get("Params", {}).get("decontamination", {}) or {}).get("formats") or ["png"]


def _decontamination_inputs(wildcards):
    """Resolve the per-tissue input files or fail naming the config key."""
    tissue = str(wildcards.tissue)
    files = {
        "counts_h5ad": _require(
            (config.get("counts_h5ad") or {}).get(tissue),
            f"counts_h5ad.{tissue}", tool="decontamination"),
    }
    annotated = (config.get("h5ad") or {}).get(tissue)
    if annotated:
        files["h5ad"] = annotated
    panels = (config.get("Params", {}).get("decontamination", {}) or {}).get("panels")
    if isinstance(panels, str) and panels:
        files["panels"] = panels
    return files


rule decontamination_run:
    input:
        unpack(_decontamination_inputs),
    output:
        h5ad = outdir + "/{tissue}/decontaminated.h5ad",
        per_cell = outdir + "/{tissue}/table/contamination_per_cell.tsv",
        per_cluster = outdir + "/{tissue}/table/contamination_per_cluster.tsv",
        panel_stats = outdir + "/{tissue}/table/panel_stats.tsv",
        umap_coords = outdir + "/{tissue}/table/umap_coords.tsv",
        summary = outdir + "/{tissue}/run_summary.json",
        fig_rho = [outdir + "/{tissue}/figure/fig1_contamination_rho." + fmt
                   for fmt in decontamination_formats],
        fig_umap = [outdir + "/{tissue}/figure/fig2_umap_before_after." + fmt
                    for fmt in decontamination_formats],
        fig_panel = [outdir + "/{tissue}/figure/fig3_panel_before_after." + fmt
                     for fmt in decontamination_formats],
    log:
        logdir + "/decontamination/{tissue}.log"
    threads: rule_res("decontamination_run").get("threads", 1)
    resources:
        mem_mb = rule_res("decontamination_run").get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules", "decontamination", "bin", "decontamination.py"),
        label_key = config.get("Params", {}).get("decontamination", {}).get("label_key") or "cell_type",
        sample_key = config.get("Params", {}).get("decontamination", {}).get("sample_key") or "sample_id",
        est_gene_min_umis = config.get("Params", {}).get("decontamination", {}).get("est_gene_min_umis"),
        min_rho = config.get("Params", {}).get("decontamination", {}).get("min_rho"),
        rounding = config.get("Params", {}).get("decontamination", {}).get("rounding"),
        panels = config.get("Params", {}).get("decontamination", {}).get("panels"),
        batch_key = config.get("Params", {}).get("decontamination", {}).get("batch_key") or "",
        per_sample = config.get("Params", {}).get("decontamination", {}).get("per_sample"),
        min_source_cells = config.get("Params", {}).get("decontamination", {}).get("min_source_cells") or 20,
        refit_rounds = config.get("Params", {}).get("decontamination", {}).get("refit_rounds") or 2,
        formats = decontamination_formats,
        dpi = config.get("Params", {}).get("decontamination", {}).get("dpi") or 300,
        seed = config.get("Params", {}).get("decontamination", {}).get("seed") or 0,
        cluster_resolution = config.get("Params", {}).get("decontamination", {}).get("cluster_resolution") or 1.0,
    conda:
        "decontamination.yaml"
    container:
        sif("decontamination.yaml", "decontamination_run")
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("decontamination_run", log_file=log_path)
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start decontamination for {wildcards.tissue} at {current_time}")
            tissue_outdir = os.path.dirname(str(output.h5ad))
            os.makedirs(tissue_outdir, exist_ok=True)
            script = receipt_script(f"decontamination_run_{wildcards.tissue}_{current_time}.sh")
            plain_script = os.path.join(tissue_outdir, "decontamination_run.sh")
            cmd = [
                "python", params.script,
                "-c", str(input.counts_h5ad),
                "-o", tissue_outdir,
                "-k", str(params.label_key),
                "-s", str(params.sample_key),
                "-g", str(params.est_gene_min_umis),
                "-m", str(params.min_rho),
                "-r", str(params.rounding),
                "-M", str(params.min_source_cells),
                "-R", str(params.refit_rounds),
                "-b", str(params.batch_key),
                "-q", str(params.cluster_resolution),
                "-D", str(params.dpi),
                "-e", str(params.seed),
                "-l", log_path,
            ]
            if getattr(input, "h5ad", ""):
                cmd += ["-a", str(input.h5ad)]
            if isinstance(params.panels, dict):
                cmd += ["-p", json.dumps(params.panels)]
            else:
                cmd += ["-p", str(input.panels)]
            if params.per_sample:
                cmd.append("--per-sample")
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
                f.write(f'echo "decontamination for {wildcards.tissue} completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"decontamination completed for {wildcards.tissue}")
        except Exception as e:
            rule_logger.error(f"Error during decontamination for {wildcards.tissue}: {e}\n")
            raise RuntimeError(f"Error during decontamination for {wildcards.tissue}: {e}, check the log file {log_path} for more details.\n")


rule decontamination_result:
    input:
        h5ad = expand(outdir + "/{tissue}/decontaminated.h5ad",
                      tissue=decontamination_tissues),
        per_cell = expand(outdir + "/{tissue}/table/contamination_per_cell.tsv",
                          tissue=decontamination_tissues),
        per_cluster = expand(outdir + "/{tissue}/table/contamination_per_cluster.tsv",
                             tissue=decontamination_tissues),
        panel_stats = expand(outdir + "/{tissue}/table/panel_stats.tsv",
                             tissue=decontamination_tissues),
        umap_coords = expand(outdir + "/{tissue}/table/umap_coords.tsv",
                             tissue=decontamination_tissues),
        summary = expand(outdir + "/{tissue}/run_summary.json",
                         tissue=decontamination_tissues),
        figures = expand(outdir + "/{tissue}/figure/{fig}.{fmt}",
                         tissue=decontamination_tissues,
                         fig=["fig1_contamination_rho", "fig2_umap_before_after",
                              "fig3_panel_before_after"],
                         fmt=decontamination_formats),
