include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
pseudobulk_dir = config.get("pseudobulk_dir") or ""
counter = config.get("counter") or ""
cell_types_file = config.get("cell_types_file") or ""
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")

# 指令串联所需的派生名
basename = (config.get("Params", {}).get("KrabZfp", {}).get("basename")
            or "krab_zfp_expression")
formats = config.get("Params", {}).get("KrabZfp", {}).get("formats") or ["png"]
tissues = config.get("Params", {}).get("KrabZfp", {}).get("tissues") or []
figures = ([basename + "." + fmt for fmt in formats]
           + [basename + "_panel." + fmt for fmt in formats])


def krabzfp_inputs(wildcards):
    """声明引擎消费的全部文件:基因集 GMT、细胞类型名册、各组织 DEG 表与逐细胞类型计数表。"""
    files = {
        "geneset": config.get("Params", {}).get("KrabZfp", {}).get("geneset"),
        "cell_types_file": cell_types_file,
    }
    for tissue in tissues:
        files[f"deg_{tissue}"] = os.path.join(
            pseudobulk_dir, tissue, counter, "deg_pseudobulk_gene", "all_pseudobulk_DEG.csv")
    if not cell_types_file or not os.path.exists(cell_types_file):
        return files
    with open(cell_types_file, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tissue = (row.get("tissue") or "").strip()
            cell_type = (row.get("cell_type") or "").strip()
            if not tissue or not cell_type or tissue not in tissues:
                continue
            token = cell_type.replace(" ", "_")
            files[f"counts_{tissue}_{token}"] = os.path.join(
                pseudobulk_dir, tissue, counter, "pseudobulk_counts_gene",
                f"{tissue}_{token}_counts.csv")
    return files


rule krabzfp_run:
    input:
        unpack(krabzfp_inputs)
    output:
        summary = outdir + "/krab_zfp_summary_by_celltype.tsv",
        stats = outdir + "/krab_zfp_stats.tsv",
        deg = outdir + "/krab_zfp_deg_significant.tsv",
        focal = outdir + "/krab_zfp_focal_genes.tsv",
        figures = [outdir + "/" + name for name in figures],
    log:
        logdir + "/KrabZfp/krabzfp_run.log"
    benchmark:
        logdir + "/KrabZfp/krabzfp_run.benchmark.tsv"
    threads:
        rule_res("krabzfp_run").get("threads", 1)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "krabzfp_run", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 16000),
    conda:
        "KrabZfp.yaml"
    container:
        sif("KrabZfp.yaml", "krabzfp_run")
    params:
        python = config.get("Procedure", {}).get("python3") or "python3",
        script = os.path.join(ROOT_DIR, "modules", "KrabZfp", "bin", "krab_zfp_quant.py"),
        pseudobulk_dir = lambda wildcards: pseudobulk_dir,
        counter = lambda wildcards: counter,
        cell_types_file = lambda wildcards: cell_types_file,
        geneset = lambda wildcards: config.get("Params", {}).get("KrabZfp", {}).get("geneset"),
        sample_groups = lambda wildcards: config.get("sample_groups") or {},
        tissues = lambda wildcards: list(tissues),
        design = lambda wildcards: config.get("Params", {}).get("KrabZfp", {}).get("design"),
        contrast = lambda wildcards: list(config.get("Params", {}).get("KrabZfp", {}).get("contrast") or []),
        focal_genes = lambda wildcards: list(config.get("Params", {}).get("KrabZfp", {}).get("focal_genes") or []),
        basemean_min = lambda wildcards: config.get("Params", {}).get("KrabZfp", {}).get("basemean_min"),
        padj_cutoff = lambda wildcards: config.get("Params", {}).get("KrabZfp", {}).get("padj_cutoff"),
        basename = lambda wildcards: basename,
        formats = lambda wildcards: list(formats),
        dpi = lambda wildcards: int(config.get("Params", {}).get("KrabZfp", {}).get("dpi") or 300),
        tissue_colors = lambda wildcards: config.get("Params", {}).get("KrabZfp", {}).get("tissue_colors") or {},
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("krabzfp_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start krabzfp run at {current_time}")
            out_root = os.path.dirname(str(output.summary))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(f"krabzfp_run_{current_time}.sh")
            plain_script = os.path.join(out_root, "krabzfp_run.sh")
            cmd = [
                params.python, params.script,
                "-c", params.pseudobulk_dir,
                "-k", params.counter,
                "-C", params.cell_types_file,
                "-g", params.geneset,
                "-G", json.dumps(params.sample_groups, ensure_ascii=False),
                "-t", *[str(x) for x in params.tissues],
                "-D", params.design,
                "-V", *[str(x) for x in params.contrast],
                "-F", *[str(x) for x in params.focal_genes],
                "-B", str(params.basemean_min),
                "-P", str(params.padj_cutoff),
                "-o", out_root,
                "-b", params.basename,
                "-f", *[str(x) for x in params.formats],
                "-d", str(params.dpi),
                "-K", json.dumps(params.tissue_colors, ensure_ascii=False),
            ]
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
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during krabzfp run: {e}\n")
            raise RuntimeError(f"Error occurred during krabzfp run: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"krabzfp run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule krabzfp_result:
    input:
        summary = outdir + "/krab_zfp_summary_by_celltype.tsv",
        stats = outdir + "/krab_zfp_stats.tsv",
        deg = outdir + "/krab_zfp_deg_significant.tsv",
        focal = outdir + "/krab_zfp_focal_genes.tsv",
        figures = [outdir + "/" + name for name in figures],
