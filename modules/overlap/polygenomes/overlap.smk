include: "../../common/common.smk"

indir = config.get("indir") or "output/diff_expression"
outdir = config.get("outdir") or "output/overlap"
logdir = config.get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."
comparisons = config.get("comparisons", {})

# 参数精确到 rule:参数挂在消费它的 rule 名下 (Params.overlap.overlap_run.<key>)。
overlap_params = config.get("Params", {}).get("overlap", {})
run_params = overlap_params.get("overlap_run", {})
_padj_cut = run_params.get("padj_cut", 0.05)
_lfc_cut = run_params.get("lfc_cut", 0.58)
_formats = run_params.get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi = run_params.get("dpi", 300)

_PANELS = ["gene_up", "gene_down", "te_up", "te_down"]


def get_input_for_overlap(wildcards):
    """Resolve per-contrast DESeq2 name tables for one genome.

    Venn/UpSet intersections compare ALL contrasts of a genome, so the rule
    needs >= 2 contrasts; fewer is a config error surfaced at DAG build.
    """
    contrasts = list(comparisons.get(wildcards.genome, {}).keys())
    if len(contrasts) < 2:
        raise ValueError(
            f"overlap needs >= 2 contrasts for genome {wildcards.genome}, "
            f"got {len(contrasts)}: {contrasts}. "
            f"Fill comparisons.{wildcards.genome} in the config.")
    in_dict = {}
    in_dict["gene_names"] = [
        indir + f"/{wildcards.genome}/{c}/TEcount/{c}.TEcount_Gene.name.tsv"
        for c in contrasts]
    in_dict["te_names"] = [
        indir + f"/{wildcards.genome}/{c}/TEcount/{c}.TEcount_TE.name.tsv"
        for c in contrasts]
    return in_dict


rule overlap_run:
    input:
        unpack(get_input_for_overlap)
    output:
        figs = [outdir + "/{genome}/venn_%s." % p + fmt
                for p in _PANELS for fmt in _formats],
        shared = [outdir + "/{genome}/venn_%s_shared.tsv" % p
                  for p in _PANELS],
    log:
        logdir + "/overlap/{genome}.log"
    threads: rule_res("overlap_run").get("threads", 1)
    benchmark: logdir + "/overlap/{genome}.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "overlap_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    params:
        overlap_script = os.path.join(ROOT_DIR, "modules", "overlap", "bin", "venn_intersects.py"),
        contrasts = lambda wildcards: list(comparisons.get(wildcards.genome, {}).keys()),
        padj_cut = _padj_cut,
        lfc_cut = _lfc_cut,
        formats = _formats,
        dpi = _dpi,
    conda:
        "../overlap.yaml"
    container:
        sif("../overlap.yaml", "overlap_run")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("overlap_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start overlap analysis for genome {wildcards.genome} at {current_time}")
            sample_outdir = os.path.dirname(str(output.shared[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"overlap_run_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "overlap_run.sh")
            cmd = [
                "python", params.overlap_script,
                "-o", sample_outdir,
                "-n", "venn",
                "-a", str(params.padj_cut),
                "-c", str(params.lfc_cut),
                "-d", str(params.dpi),
            ]
            for label, path in zip(params.contrasts, input.gene_names):
                cmd += ["--gene-set", f"{label}={path}"]
            for label, path in zip(params.contrasts, input.te_names):
                cmd += ["--te-set", f"{label}={path}"]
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
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"overlap completed for genome {wildcards.genome}")
        except Exception as e:
            rule_logger.error(f"Error occurred during overlap for {wildcards.genome}: {e}\n")
            raise RuntimeError(f"Error occurred during overlap for {wildcards.genome}: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"overlap analysis for genome {wildcards.genome} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule overlap_result:
    input:
        figs = expand(outdir + "/{genome}/venn_{panel}.{fmt}",
                      genome=[g for g, cs in comparisons.items() if len(cs) >= 2],
                      panel=_PANELS, fmt=_formats),
        shared = expand(outdir + "/{genome}/venn_{panel}_shared.tsv",
                        genome=[g for g, cs in comparisons.items() if len(cs) >= 2],
                        panel=_PANELS),
