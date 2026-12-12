include: "../common/common.smk"


outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
gene_table = config.get("inputs", {}).get("enrichment", {}).get("gene_table") or ""
formats = config.get("Params", {}).get("enrichment", {}).get("formats") or ["png"]
GO_KEGG_KEYS = ["GO_Biological_Process_2021", "GO_Cellular_Component_2021",
                "GO_Molecular_Function_2021", "KEGG"]


def enrichment_genes(wildcards):
    """Gene table for the ORA run (TSV with a gene_name column)."""
    if not gene_table:
        raise ValueError("inputs.enrichment.gene_table is required")
    return [gene_table]


rule enrichment_run:
    """GO/KEGG over-representation analysis + top-N bar plots (gseapy/Enrichr)."""
    input:
        genes = enrichment_genes,
    output:
        kegg = outdir + "/KEGG_enrichment.csv",
        tables = [outdir + "/" + key + "_enrichment.csv"
                  for key in GO_KEGG_KEYS],
        plots = [outdir + "/" + key + "_top10." + fmt
                 for key in GO_KEGG_KEYS for fmt in formats],
    log:
        logdir + "/enrichment/enrichment_run.log"
    threads: rule_res("enrichment_run").get("threads", 2)
    benchmark: logdir + "/enrichment/enrichment_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "enrichment_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "enrichment.yaml"
    container:
        sif("enrichment.yaml", "enrichment_run")
    params:
        script = ROOT_DIR + "/modules/enrichment/bin/go-kegg.py",
        organism = config.get("Params", {}).get("enrichment", {}).get("organism") or "human",
        top_n = config.get("Params", {}).get("enrichment", {}).get("top_n") or 10,
        dpi = config.get("Params", {}).get("enrichment", {}).get("dpi") or 300,
        formats = formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("enrichment_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start enrichment_run at {current_time}")
            out_dir = os.path.dirname(str(output.kegg))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"enrichment_run_{current_time}.sh")
            plain_script = os.path.join(out_dir, "enrichment_run.sh")
            cmd = [
                "python", str(params.script),
                "--genes", str(input.genes),
                "--outdir", out_dir,
                "--organism", str(params.organism),
                "--top-n", str(params.top_n),
                "--dpi", str(params.dpi),
                "-l", log_path,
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
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during enrichment_run: {e}\n")
            raise RuntimeError(f"Error occurred during enrichment_run: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"enrichment_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule enrichment_result:
    input:
        kegg = outdir + "/KEGG_enrichment.csv",
        tables = [outdir + "/" + key + "_enrichment.csv"
                  for key in GO_KEGG_KEYS],
        plots = [outdir + "/" + key + "_top10." + fmt
                 for key in GO_KEGG_KEYS for fmt in formats],
