include: "../../common/common.smk"
import json  # noqa: E402  (common.smk 未导入而本模块需要的包)

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

pseudobulk_go_params = config.get("Params", {}).get("function", {}).get("pseudobulk_go", {})

root = pseudobulk_go_params.get("root") or indir
modes = pseudobulk_go_params.get("modes") or ["all", "gene", "te"]

go_kegg_params = pseudobulk_go_params.get("go_kegg") or {}
gsea_params = pseudobulk_go_params.get("gsea") or {}
set_focus_params = pseudobulk_go_params.get("set_focus") or {}

go_formats = go_kegg_params.get("formats") or ["png"]
if isinstance(go_formats, str):
    go_formats = [go_formats]
gsea_formats = gsea_params.get("formats") or ["png"]
if isinstance(gsea_formats, str):
    gsea_formats = [gsea_formats]
focus_formats = set_focus_params.get("formats") or ["png"]
if isinstance(focus_formats, str):
    focus_formats = [focus_formats]
focus_figures = set_focus_params.get("figures") or ["ora_vs_gsea", "single_panel", "rank_aligned"]
if isinstance(focus_figures, str):
    focus_figures = [focus_figures]
if not focus_figures or any(
        fig not in ("ora_vs_gsea", "single_panel", "rank_aligned")
        for fig in focus_figures):
    raise ValueError(
        "Params.function.pseudobulk_go.set_focus.figures must be a non-empty "
        "subset of [ora_vs_gsea, single_panel, rank_aligned] "
        f"(got: {focus_figures}).")

mode_dirs = {
    "all": "deg_pseudobulk",
    "gene": "deg_pseudobulk_gene",
    "te": "deg_pseudobulk_te",
}
go_unit_dir = outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}"
gsea_unit_dir = go_unit_dir + "/GSEA"
gsea_gmt = gsea_params.get("gmt") or ""
gsea_value_col = gsea_params.get("value_col") or "stat"
gsea_min_size = gsea_params.get("min_size", 15)
gsea_max_size = gsea_params.get("max_size", 500)
set_focus_sets = set_focus_params.get("sets") or []
set_focus_chain = set_focus_params.get("chain", True)
set_focus_chain_max_labels = set_focus_params.get("chain_max_labels", 14)
prerequisites = config.get("prerequisites") or []


def deg_table(wildcards):
    """DEG table of one unit (pseudobulk 输出契约;缺文件建图期即失败)."""
    return os.path.join(
        root, wildcards.tissue, wildcards.counter,
        mode_dirs[wildcards.mode], f"deg_{wildcards.tissue}",
        wildcards.contrast, wildcards.cell_type,
        f"{wildcards.contrast}_{wildcards.cell_type}_DEG.csv")


def gsea_inputs(wildcards):
    """DEG table + configured GMT of one unit (GSEA 输入契约)."""
    if not gsea_gmt:
        raise ValueError(
            "GSEA requires a GMT file. "
            "Please set Params.function.pseudobulk_go.gsea.gmt in config.")
    return {"deg": deg_table(wildcards), "gmt": gsea_gmt}


def set_focus_inputs(wildcards):
    """DEG table + up/down lists + fgsea table + GMT (set-focus contract)."""
    if not gsea_gmt:
        raise ValueError(
            "ORA vs GSEA focus analysis requires a GMT file. "
            "Please set Params.function.pseudobulk_go.gsea.gmt in config.")
    unit_dir = (outdir + f"/function/go_kegg/{wildcards.counter}"
                f"/{wildcards.mode}/{wildcards.tissue}/{wildcards.contrast}"
                f"/{wildcards.cell_type}")
    return {
        "deg": deg_table(wildcards),
        "up": unit_dir + "/up_genes.txt",
        "down": unit_dir + "/down_genes.txt",
        "gsea": unit_dir + "/GSEA/gsea.csv",
        "gmt": gsea_gmt,
    }


def chain_design_inputs(wildcards):
    """units.txt plus every compare_design.json under the pseudobulk tree."""
    units_file = (checkpoints.function_pseudobulk_go_index
                  .get(**wildcards).output.units)
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    designs = []
    for ln in lines:
        counter, _mode, tissue, _contrast, _cell_type = ln.split("/")
        candidate = os.path.join(root, tissue, counter, "compare_design.json")
        if os.path.isfile(candidate) and candidate not in designs:
            designs.append(candidate)
    return {"units": units_file, "designs": designs}


def set_locus_chain_units(wildcards):
    """Chain files of one comparison x cell type x set (from chains.tsv)."""
    chains_file = (checkpoints.function_pseudobulk_set_locus_chain_index
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    for row in rows:
        if (row[0] == wildcards.counter and row[1] == wildcards.mode
                and row[2] == wildcards.tissue
                and row[3] == wildcards.comparison
                and row[4] == wildcards.cell_type
                and row[5] == wildcards.set):
            contrasts = row[6].split(",")
            design = os.path.join(root, wildcards.tissue, wildcards.counter,
                                  "compare_design.json")
            unit_dir = (outdir + f"/function/go_kegg/{wildcards.counter}"
                        f"/{wildcards.mode}/{wildcards.tissue}")
            focus = (unit_dir + "/{c}/" + wildcards.cell_type
                     + "/set_focus/" + wildcards.set)
            return {
                "design": design,
                "members": [focus.format(c=c)
                            + "/data_ranked_set_members.tsv"
                            for c in contrasts],
                "es": [focus.format(c=c) + "/data_es_curve.tsv"
                       for c in contrasts],
                "ora": [focus.format(c=c) + "/ora.tsv" for c in contrasts],
                "gsea": [unit_dir + f"/{c}/{wildcards.cell_type}/GSEA/gsea.csv"
                         for c in contrasts],
            }
    raise ValueError(
        f"no set_locus_chain row for {wildcards.comparison}/"
        f"{wildcards.cell_type}/{wildcards.set} in {chains_file}")


wildcard_constraints:
    mode="(all|gene|te)",
    set="[A-Za-z0-9._-]+"


checkpoint function_pseudobulk_go_index:
    """Discover enrichment units under the pseudobulk tree (after prereqs)."""
    input:
        prerequisites
    output:
        units = outdir + "/function/go_kegg/units.txt"
    log:
        logdir + "/function/function_pseudobulk_go_index.log"
    threads: rule_res("function_pseudobulk_go_index").get("threads", 1)
    resources:
        mem_mb=rule_res("function_pseudobulk_go_index").get("mem_mb", 8000),
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/pseudobulk_go/bin/discover_units.py",
        root=root,
        modes=modes,
        mode_dirs=mode_dirs,
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("function_pseudobulk_go_index", log_file=log_path)
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pseudobulk GO/KEGG unit discovery at {current_time}")
            out_units = str(output.units)
            os.makedirs(os.path.dirname(out_units), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--root", str(params.root),
                "--modes", json.dumps(params.modes),
                "--mode-dirs", json.dumps(params.mode_dirs),
                "--out", out_units,
            ]
            script = receipt_script(f"function_pseudobulk_go_index_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(out_units), "function_pseudobulk_go_index.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
                f.write('echo "pseudobulk GO/KEGG unit discovery was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during unit discovery: {e}")
            raise RuntimeError(
                f"Error during unit discovery: {e}, you can check the log "
                f"file {log_path} for more details.")


rule function_pseudobulk_go:
    """GO/KEGG enrichment for one pseudobulk DEG table (up and down split)."""
    input:
        deg=deg_table
    output:
        go_up=go_unit_dir + "/go_up.csv",
        go_down=go_unit_dir + "/go_down.csv",
        kegg_up=go_unit_dir + "/kegg_up.csv",
        kegg_down=go_unit_dir + "/kegg_down.csv",
        go_plot=[go_unit_dir + "/go_back_to_back." + fmt for fmt in go_formats],
        kegg_plot=[go_unit_dir + "/kegg_back_to_back." + fmt for fmt in go_formats],
        up_genes=go_unit_dir + "/up_genes.txt",
        down_genes=go_unit_dir + "/down_genes.txt",
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/function_pseudobulk_go.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/function_pseudobulk_go.benchmark.tsv"
    threads: rule_res("function_pseudobulk_go").get("threads", 1)
    resources:
        mem_mb=rule_res("function_pseudobulk_go").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "function_pseudobulk_go")
    params:
        rscript=config.get("Procedure", {}).get("Rscript") or "Rscript",
        go_kegg_script=ROOT_DIR + "/modules/function/bin/go-kegg.r",
        species=go_kegg_params.get("species", "") or "",
        lfc_cut=go_kegg_params.get("lfc_cut", 1),
        p_cut=go_kegg_params.get("p_cut", 0.05),
        top=go_kegg_params.get("top", 10),
        formats=go_formats,
        dpi=go_kegg_params.get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("function_pseudobulk_go", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start GO/KEGG enrichment for {unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.go_up))
            os.makedirs(unit_outdir, exist_ok=True)

            cmd = [
                params.rscript, params.go_kegg_script,
                "-i", input.deg,
                "-o", unit_outdir,
                "-s", params.species,
                "--gene-col", "gene",
                "--value-col", "log2FC",
                "--p-col", "pval_adj",
                "--lfc-cut", str(params.lfc_cut),
                "--p-cut", str(params.p_cut),
                "--top", str(params.top),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"function_pseudobulk_go_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                f"function_pseudobulk_go_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
                f.write(f'echo "GO/KEGG enrichment for {unit} '
                        f'was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during GO/KEGG enrichment for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during GO/KEGG enrichment for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")


rule function_pseudobulk_gsea:
    """Preranked GSEA (fgsea) for one pseudobulk DEG table against a GMT."""
    input:
        unpack(gsea_inputs)
    output:
        gsea_csv=gsea_unit_dir + "/gsea.csv",
        gsea_rnk=gsea_unit_dir + "/gsea.rnk",
        gsea_plot=[gsea_unit_dir + "/gsea." + fmt for fmt in gsea_formats],
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/function_pseudobulk_gsea.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/function_pseudobulk_gsea.benchmark.tsv"
    threads: rule_res("function_pseudobulk_gsea").get("threads", 1)
    resources:
        mem_mb=rule_res("function_pseudobulk_gsea").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "function_pseudobulk_gsea")
    params:
        rscript=config.get("Procedure", {}).get("Rscript") or "Rscript",
        gsea_script=ROOT_DIR + "/modules/function/bin/gsea.r",
        gene_col="gene",
        value_col=gsea_value_col,
        min_size=gsea_min_size,
        max_size=gsea_max_size,
        formats=gsea_formats,
        dpi=gsea_params.get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("function_pseudobulk_gsea", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start GSEA for {unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.gsea_csv))
            os.makedirs(unit_outdir, exist_ok=True)

            cmd = [
                params.rscript, params.gsea_script,
                "-m", "Gene",
                "-g", input.gmt,
                "-i", input.deg,
                "-o", os.path.dirname(unit_outdir),
                "--gene-col", params.gene_col,
                "--value-col", params.value_col,
                "--prefix", "gsea",
                "--min-size", str(params.min_size),
                "--max-size", str(params.max_size),
                "-t", unit,
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"function_pseudobulk_gsea_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                f"function_pseudobulk_gsea_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
                f.write(f'echo "GSEA for {unit} '
                        f'was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during GSEA for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during GSEA for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")


rule function_pseudobulk_set_focus:
    """ORA vs GSEA focus figure for one unit x one configured gene set."""
    input:
        unpack(set_focus_inputs)
    output:
        plots=[outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/" + fig + "." + fmt for fig in focus_figures for fmt in focus_formats],
        ora=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/ora.tsv",
        es_tsv=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/data_es_curve.tsv",
        members_tsv=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/data_ranked_set_members.tsv",
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/function_pseudobulk_set_focus_{set}.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/function_pseudobulk_set_focus_{set}.benchmark.tsv"
    threads: rule_res("function_pseudobulk_set_focus").get("threads", 1)
    resources:
        mem_mb=rule_res("function_pseudobulk_set_focus").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "function_pseudobulk_set_focus")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/pseudobulk_go/bin/ora_vs_gsea.py",
        gene_col="gene",
        value_col=gsea_value_col,
        legend=set_focus_params.get("legend") or "Gene-set",
        figures=focus_figures,
        formats=focus_formats,
        dpi=set_focus_params.get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("function_pseudobulk_set_focus", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start ORA vs GSEA focus analysis for {unit} "
                f"set {wildcards.set} at {current_time}")
            unit_outdir = os.path.dirname(str(output.plots[0]))
            os.makedirs(unit_outdir, exist_ok=True)

            cmd = [
                params.python, params.script,
                "-i", input.deg,
                "-u", input.up,
                "-d", input.down,
                "-g", input.gmt,
                "-s", wildcards.set,
                "-c", input.gsea,
                "--gene-col", params.gene_col,
                "--value-col", params.value_col,
                "--legend-prefix", params.legend,
                "-o", unit_outdir,
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-F"] + [str(fig) for fig in params.figures]
            script = receipt_script(
                f"function_pseudobulk_set_focus_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                f"function_pseudobulk_set_focus_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{wildcards.set}.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
                f.write(f'echo "ORA vs GSEA focus analysis for {unit} '
                        f'set {wildcards.set} was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during ORA vs GSEA focus analysis for {unit} "
                f"set {wildcards.set}: {e}")
            raise RuntimeError(
                f"Error occurred during ORA vs GSEA focus analysis for {unit} "
                f"set {wildcards.set}: {e}, you can check the log file "
                f"{log_path} for more details.")


checkpoint function_pseudobulk_set_locus_chain_index:
    """Discover design comparison chains (>= 2 consecutive contrasts)."""
    input:
        unpack(chain_design_inputs)
    output:
        chains = outdir + "/function/go_kegg/set_locus_chains.tsv"
    log:
        logdir + "/function/function_pseudobulk_set_locus_chain_index.log"
    threads: rule_res("function_pseudobulk_set_locus_chain_index").get("threads", 1)
    resources:
        mem_mb=rule_res("function_pseudobulk_set_locus_chain_index").get("mem_mb", 8000),
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/pseudobulk_go/bin/discover_chains.py",
        sets=set_focus_sets,
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger(
            "function_pseudobulk_set_locus_chain_index", log_file=log_path)
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start set_locus chain discovery at {current_time}")
            out_chains = str(output.chains)
            os.makedirs(os.path.dirname(out_chains), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--units", str(input.units),
                "--sets", *[str(x) for x in params.sets],
                "--out", out_chains,
            ]
            if input.designs:
                cmd += ["--designs", *[str(x) for x in input.designs]]
            script = receipt_script(
                f"function_pseudobulk_set_locus_chain_index_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_chains),
                "function_pseudobulk_set_locus_chain_index.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
                f.write('echo "set_locus chain discovery was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during set_locus chain discovery: {e}")
            raise RuntimeError(
                f"Error during set_locus chain discovery: {e}, you can "
                f"check the log file {log_path} for more details.")


rule function_pseudobulk_set_locus_chain:
    """Stacked set-locus figure for one design comparison chain x cell type x set."""
    input:
        unpack(set_locus_chain_units)
    output:
        plots=[outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/set_locus_chain/{comparison}/{cell_type}/{set}/set_locus_chain." + fmt for fmt in focus_formats],
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{comparison}/{cell_type}/function_pseudobulk_set_locus_chain_{set}.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{comparison}/{cell_type}/function_pseudobulk_set_locus_chain_{set}.benchmark.tsv"
    threads: rule_res("function_pseudobulk_set_locus_chain").get("threads", 1)
    resources:
        mem_mb=rule_res("function_pseudobulk_set_locus_chain").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "function_pseudobulk_set_locus_chain")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/pseudobulk_go/bin/set_locus_chain.py",
        legend=set_focus_params.get("legend") or "Gene-set",
        value_col=gsea_value_col,
        max_labels=set_focus_chain_max_labels,
        formats=focus_formats,
        dpi=set_focus_params.get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger(
            "function_pseudobulk_set_locus_chain", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.comparison}/{wildcards.cell_type}"
                f"/{wildcards.set}")
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start set_locus chain figure for {unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.plots[0]))
            os.makedirs(unit_outdir, exist_ok=True)
            out_base = os.path.join(unit_outdir, "set_locus_chain")
            cmd = [
                params.python, params.script,
                "--design", str(input.design),
                "--tissue", wildcards.tissue,
                "--comparison", wildcards.comparison,
                "--set", wildcards.set,
                "--legend-prefix", params.legend,
                "--members", *[str(x) for x in input.members],
                "--es-curves", *[str(x) for x in input.es],
                "--ora-tables", *[str(x) for x in input.ora],
                "--gsea-tables", *[str(x) for x in input.gsea],
                "--value-col", str(params.value_col),
                "--max-labels", str(params.max_labels),
                "-o", out_base,
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"function_pseudobulk_set_locus_chain_{wildcards.counter}_"
                f"{wildcards.mode}_{wildcards.tissue}_{wildcards.comparison}_"
                f"{wildcards.cell_type}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                f"function_pseudobulk_set_locus_chain_{wildcards.counter}_"
                f"{wildcards.mode}_{wildcards.tissue}_{wildcards.comparison}_"
                f"{wildcards.cell_type}_{wildcards.set}.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
                f.write(f'echo "set_locus chain figure for {unit} '
                        f'was completed successfully"\n')
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during set_locus chain figure for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during set_locus chain figure for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")


def go_kegg_targets(wildcards):
    """go_up.csv of every discovered unit (resolved after the checkpoint)."""
    units_file = checkpoints.function_pseudobulk_go_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return [outdir + f"/function/go_kegg/{u}/go_up.csv" for u in lines]


def gsea_targets(wildcards):
    """gsea.csv of every discovered unit (empty when no GMT configured)."""
    if not gsea_gmt:
        return []
    units_file = checkpoints.function_pseudobulk_go_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return [outdir + f"/function/go_kegg/{u}/GSEA/gsea.csv" for u in lines]


def set_focus_targets(wildcards):
    """Focus plots of every unit x set x figure (empty list = unconfigured)."""
    units_file = checkpoints.function_pseudobulk_go_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return [outdir + f"/function/go_kegg/{u}/set_focus/{s}/{fig}.{focus_formats[0]}"
            for u in lines for s in set_focus_sets for fig in focus_figures]


def set_locus_chain_targets(wildcards):
    """Chain figure of every discovered chain row (empty = unconfigured)."""
    if not (set_focus_sets and set_focus_chain):
        return []
    chains_file = (checkpoints.function_pseudobulk_set_locus_chain_index
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return [outdir + f"/function/go_kegg/{r[0]}/{r[1]}/{r[2]}/"
            f"set_locus_chain/{r[3]}/{r[4]}/{r[5]}/"
            f"set_locus_chain.{focus_formats[0]}" for r in rows]


rule function_pseudobulk_go_done:
    """Write the sentinel node.py registers once every unit finished."""
    input:
        go_kegg_targets,
        gsea_targets,
        set_focus_targets,
        set_locus_chain_targets
    output:
        done = outdir + "/function/go_kegg/enrichment.done"
    log:
        logdir + "/function/function_pseudobulk_go_done.log"
    run:
        log_path = str(log)
        open(log_path, "w").close()
        rule_logger = setup_logger("function_pseudobulk_go_done", log_file=log_path)
        current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
        with open(str(output.done), "w") as fh:
            fh.write(current_time + "\n")
        rule_logger.info(f"pseudobulk GO/KEGG enrichment completed at {current_time}")


rule function_pseudobulk_go_result:
    """Panel rule: every discovered unit's enrichment table plus the sentinel."""
    input:
        units=go_kegg_targets,
        gsea=gsea_targets,
        focus=set_focus_targets,
        chains=set_locus_chain_targets,
        done=outdir + "/function/go_kegg/enrichment.done"
