include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
counts_dir = config.get("counts_dir") or "counts"
genomes = [str(g) for g in (config.get("genomes") or [])]
formats = config.get("Params", {}).get("hUSI", {}).get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]


def _husi_inputs(wildcards):
    """Resolve featureCounts matrix, gene map and SenOCLR features for one genome."""
    genome = wildcards.genome
    gene_map = (config.get("gene_maps") or {}).get(genome)
    features = (config.get("Params", {}).get("hUSI", {})
                .get("features_rdata"))
    return {
        "counts": f"{counts_dir}/{genome}/{genome}_featureCounts.tsv",
        "gene_map": _require(
            gene_map, f"genome.references.{genome}.geneIDAnno", tool="hUSI"),
        "features": _require(
            features, "Params.hUSI.features_rdata", tool="hUSI"),
    }


rule husi_run:
    input:
        unpack(_husi_inputs)
    output:
        tsv = outdir + "/{genome}/hUSI_scores.tsv",
        plots = [outdir + "/{genome}/hUSI_scores_barplot." + fmt
                 for fmt in formats],
    log:
        logdir + "/hUSI/husi_{genome}.log"
    benchmark:
        logdir + "/hUSI/husi_{genome}.benchmark.tsv"
    threads:
        rule_res("husi_run").get("threads", 1)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "husi_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "hUSI.yaml"
    container:
        sif("hUSI.yaml", "husi_run")
    params:
        rscript = config.get("Procedure", {}).get("Rscript") or "Rscript",
        script = os.path.join(ROOT_DIR, "modules", "hUSI", "bin", "husi.R"),
        method = lambda wildcards: config.get("Params", {}).get("hUSI", {}).get("method") or "SSE",
        formats = formats,
        dpi = config.get("Params", {}).get("hUSI", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("husi_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hUSI for {wildcards.genome} at {current_time}")
            out_root = os.path.dirname(str(output.tsv))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(f"husi_run_{wildcards.genome}_{current_time}.sh")
            plain_script = os.path.join(out_root, "husi_run.sh")
            cmd = [
                params.rscript, params.script,
                "-c", str(input.counts),
                "-g", str(input.gene_map),
                "-r", str(input.features),
                "-o", out_root,
                "-m", str(params.method),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during hUSI: {e}\n")
            raise RuntimeError(f"Error occurred during hUSI: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hUSI finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule husi_result:
    input:
        tsv = expand(outdir + "/{genome}/hUSI_scores.tsv", genome=genomes),
        plots = expand(outdir + "/{genome}/hUSI_scores_barplot.{fmt}",
                       genome=genomes, fmt=formats),
