include: "../common/common.smk"

outdir = config.get("outdir") or "output/normalization"
logdir = config.get("logdir") or "logs"
counts_dir = config.get("counts_dir") or "counts"
genomes = [str(g) for g in (config.get("genomes") or [])]
_method = config.get("Params", {}).get("normalization", {}).get("method") or "tpm"

wildcard_constraints:
    genome="[^/]+",


def _normalization_inputs(wildcards):
    """Resolve featureCounts matrix and optional GTF for one genome."""
    files = {
        "counts": f"{counts_dir}/{wildcards.genome}/{wildcards.genome}_featureCounts.tsv",
    }
    convert_gene_name = config.get("Params", {}).get("normalization", {}).get("convert_gene_name", True)
    if convert_gene_name:
        gtf = (config.get("genome", {}).get("references", {})
               .get(wildcards.genome, {}).get("gtf"))
        files["gtf"] = _require(
            gtf, f"genome.references.{wildcards.genome}.gtf", tool="normalization")
    return files


rule normalization_run:
    input:
        unpack(_normalization_inputs)
    output:
        tsv = outdir + "/{genome}/{genome}_" + _method + ".tsv"
    log:
        logdir + "/normalization/normalization_{genome}_" + _method + ".log"
    benchmark: logdir + "/normalization/normalization_{genome}_" + _method + ".benchmark.tsv"
    threads: rule_res("normalization_run").get("threads", 1)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "normalization_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "normalization.yaml"
    container:
        sif("normalization.yaml", "normalization_run")
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        script = os.path.join(ROOT_DIR, "modules", "normalization", "bin", "normalization.py"),
        method = _method,
        convert_gene_name = lambda wildcards: config.get(
            "Params", {}).get("normalization", {}).get("convert_gene_name", True),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("normalization_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start normalization for {wildcards.genome} ({params.method}) at {current_time}")
            out_root = os.path.dirname(str(output.tsv))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(
                f"normalization_run_{wildcards.genome}_{params.method}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(
                out_root, f"normalization_{wildcards.genome}_{params.method}.sh")
            cmd = [
                params.python, params.script,
                "-i", str(input.counts),
                "-o", str(output.tsv),
                "--method", str(params.method),
            ]
            if params.convert_gene_name:
                cmd += ["--gtf", str(input.gtf), "--convert-gene-name"]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during normalization: {e}\n")
            raise RuntimeError(
                f"Error occurred during normalization: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"normalization finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule normalization_result:
    input:
        tsv = expand(outdir + "/{genome}/{genome}_" + _method + ".tsv",
                     genome=genomes),
