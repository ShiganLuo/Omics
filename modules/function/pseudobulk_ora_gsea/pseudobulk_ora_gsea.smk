include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

root = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("root") or indir
modes = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("modes") or ["gene"]
counters = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("counters") or []
# modes defaults to the legal universe (all/te are rejected at schema level);
# counters == [] means no restriction: consume every counter scanpy produced

go_formats = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("formats", ["png"])
gsets_list = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("gsets") or []
gsets_mode = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("gsets_mode") or "override"
# gsets_mode=override runs ONLY the custom gene sets: the GO/KEGG
# back-to-back figures are not produced and must not be declared outputs.
gsets_override = bool(gsets_list) and gsets_mode == "override"
gsea_formats = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("gsea", {}).get("formats", ["png"])
focus_formats = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("formats", ["png"])
focus_figures = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("figures", ["ora_vs_gsea", "single_panel", "rank_aligned"])
cross_formats = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("cross_cell", {}).get("formats", ["png"])
cross_row_gate = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("cross_cell", {}).get("row_gate") or "ora_sig"
cross_sig = float(config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("cross_cell", {}).get("sig", 0.05))

mode_dirs = {
    "all": "deg_pseudobulk",
    "gene": "deg_pseudobulk_gene",
    "te": "deg_pseudobulk_te",
}
go_unit_dir = outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}"
gsea_unit_dir = go_unit_dir + "/GSEA"
gsea_value_col = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("gsea", {}).get("value_col") or "stat"
gsea_min_size = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("gsea", {}).get("min_size", 15)
gsea_max_size = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("gsea", {}).get("max_size", 500)


def path_set(name: str) -> str:
    """Filesystem token for a gene-set name in output paths (space -> _).

    Official set names stay verbatim in chains.tsv, tables, figure legends
    and all name-based lookups; only path segments are sanitized (spaces and
    path separators -> _; quote characters dropped -- snakemake eats a
    leading single quote in wildcard values and the declared vs written
    paths diverge)."""
    return name.replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")

def roster_sig_pairs(sig_file: str) -> dict:
    """(counter, mode, tissue, contrast, cell) -> tokens significant there.

    Drives the set_focus figure gate (不显著不出图): figures are drawn only
    for units the roster lists in sig_cells."""
    out = {}
    with open(sig_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            counter, mode, tissue, contrast, _name, token = row[:6]
            cells = row[7].split(",") if len(row) > 7 and row[7] else []
            for cell in cells:
                out.setdefault(
                    (counter, mode, tissue, contrast, cell), []).append(token)
    return out
set_focus_chain = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("chain", True)
include_subclusters = bool(config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("include_subclusters", False))
set_focus_chain_max_labels = config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("chain_max_labels", 14)

prerequisites = config.get("prerequisites") or []


def deg_table(wildcards, contrast=None):
    """DEG table of one unit (pseudobulk 输出契约;缺文件建图期即失败)."""
    name = contrast or wildcards.contrast
    return os.path.join(
        root, wildcards.tissue, wildcards.counter,
        mode_dirs[wildcards.mode], f"deg_{wildcards.tissue}",
        name, wildcards.cell_type,
        f"{name}_{wildcards.cell_type}_DEG.csv")


def gsea_inputs(wildcards):
    """DEG table + the unit's GO/KEGG outputs (GSEA 输入契约).

    Gene sets are data-driven: go-kegg.r exports go_kegg_sets.gmt covering
    every term its six ORA tables tested (the GO+KEGG background universe,
    full annotation membership) plus the custom --gsets gene sets, and the
    six tables carry the ORA statistics gsea.r annotates onto gsea.csv.
    Gene-set rules require gene-level rows: TE-level units are excluded on
    the output side (gsea_targets filters them). A shared-anchor alias unit
    additionally takes the canonical unit's gsea.csv so fgsea runs once and
    only the figures are regenerated under this unit's labels."""
    unit_dir = (outdir + f"/function/go_kegg/{wildcards.counter}"
                f"/{wildcards.mode}/{wildcards.tissue}/{wildcards.contrast}"
                f"/{wildcards.cell_type}")
    inputs = {
        "deg": deg_table(wildcards),
        "gmt": unit_dir + "/go_kegg_sets.gmt",
        "ora_go_up": unit_dir + "/go_up.csv",
        "ora_go_down": unit_dir + "/go_down.csv",
        "ora_kegg_up": unit_dir + "/kegg_up.csv",
        "ora_kegg_down": unit_dir + "/kegg_down.csv",
        "ora_gset_up": unit_dir + "/gset_up.csv",
        "ora_gset_down": unit_dir + "/gset_down.csv",
    }
    canonical = unit_alias(wildcards)
    if canonical:
        inputs["alias_gsea"] = (
            outdir + f"/function/go_kegg/{wildcards.counter}"
            f"/{wildcards.mode}/{wildcards.tissue}/{canonical}"
            f"/{wildcards.cell_type}/GSEA/gsea.csv")
    return inputs


def unit_alias(wildcards):
    """Canonical contrast token of a shared-anchor alias unit, else None.

    Reads the alias map written by the index checkpoint (empty map when the
    design registers no shared contrasts).
    """
    alias_file = (checkpoints.pseudobulk_ora_gsea_index
                  .get(**wildcards).output.alias)
    table = parse_unit_alias(str(alias_file))
    return table.get((wildcards.counter, wildcards.tissue, wildcards.contrast))


def go_inputs(wildcards):
    """Inputs of one GO/KEGG unit.

    A shared-anchor alias unit reuses the canonical unit's outputs (the two
    units' DEG tables are the same contrast), so it takes the canonical
    outputs as inputs instead of recomputing identical enrichment.
    """
    canonical = unit_alias(wildcards)
    if canonical:
        cdir = (outdir + f"/function/go_kegg/{wildcards.counter}"
                f"/{wildcards.mode}/{wildcards.tissue}/{canonical}"
                f"/{wildcards.cell_type}")
        names = (["go_up.csv", "go_down.csv", "kegg_up.csv", "kegg_down.csv",
                  "gset_up.csv", "gset_down.csv",
                  "up_genes.txt", "down_genes.txt", "go_kegg_sets.gmt"]
                 + ([] if gsets_override else
                    [f"go_back_to_back.{fmt}" for fmt in go_formats]
                    + [f"kegg_back_to_back.{fmt}" for fmt in go_formats]))
        return {"srcs": [os.path.join(cdir, n) for n in names]}
    return {"deg": deg_table(wildcards)}


def set_focus_inputs(wildcards):
    """DEG + up/down lists + fgsea table + the unit's GO/KEGG outputs.

    Data-driven gene sets: membership comes from the unit's
    go_kegg_sets.gmt and the ORA statistics are extracted from the unit's
    six go-kegg.r tables (single source of truth). Gene-set rules require
    gene-level rows: TE-level units are excluded on the output side
    (set_focus_targets filters them)."""
    unit_dir = (outdir + f"/function/go_kegg/{wildcards.counter}"
                f"/{wildcards.mode}/{wildcards.tissue}/{wildcards.contrast}"
                f"/{wildcards.cell_type}")
    return {
        "deg": deg_table(wildcards),
        "up": unit_dir + "/up_genes.txt",
        "down": unit_dir + "/down_genes.txt",
        "gsea": unit_dir + "/GSEA/gsea.csv",
        "gmt": unit_dir + "/go_kegg_sets.gmt",
        "ora_go_up": unit_dir + "/go_up.csv",
        "ora_go_down": unit_dir + "/go_down.csv",
        "ora_kegg_up": unit_dir + "/kegg_up.csv",
        "ora_kegg_down": unit_dir + "/kegg_down.csv",
        "ora_gset_up": unit_dir + "/gset_up.csv",
        "ora_gset_down": unit_dir + "/gset_down.csv",
    }


def chain_design_inputs(wildcards):
    """units.txt plus every compare_design.json under the pseudobulk tree."""
    units_file = (checkpoints.pseudobulk_ora_gsea_index
                  .get(**wildcards).output.units)
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    designs = []
    for ln in lines:
        counter, _mode, tissue, _contrast, _cell_type = ln.split("/")
        candidate = os.path.join(root, tissue, counter, "compare_design.json")
        if os.path.isfile(candidate) and candidate not in designs:
            designs.append(candidate)
    return {"units": units_file, "designs": designs,
            "sig_sets": (checkpoints.pseudobulk_ora_gsea_sig_sets
                         .get(**wildcards).output.sig_sets)}


def set_locus_chain_units(wildcards, figure=None):
    """Chain files of one comparison x cell type x set (from chains.tsv).

    `figure` selects the method row ("set_locus" / "concordance"); rows the
    discovery policy assigned to another method or skipped fail fast.
    """
    chains_file = (checkpoints.pseudobulk_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    for row in rows:
        if (row[0] == wildcards.counter and row[1] == wildcards.mode
                and row[2] == wildcards.tissue
                and row[3] == wildcards.comparison
                and row[4] == wildcards.cell_type
                and path_set(row[5]) == wildcards.set):
            if figure is not None and row[7] != figure:
                raise ValueError(
                    f"chain row {wildcards.comparison}/"
                    f"{wildcards.cell_type}/{wildcards.set} uses figure "
                    f"{row[7]!r} ({row[10]}), not {figure!r}")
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
                "degs": [deg_table(wildcards, c) for c in contrasts],
                "ups": [unit_dir + f"/{c}/{wildcards.cell_type}/up_genes.txt"
                        for c in contrasts],
                "downs": [unit_dir + f"/{c}/{wildcards.cell_type}/down_genes.txt"
                          for c in contrasts],
            }
    raise ValueError(
        f"no set_locus_chain row for {wildcards.comparison}/"
        f"{wildcards.cell_type}/{wildcards.set} in {chains_file}")


wildcard_constraints:
    mode="(all|gene|te)",
    set="[^/]+",
    stem="(set_locus_chain|set_locus_concordance)"


checkpoint pseudobulk_ora_gsea_index:
    """Discover enrichment units under the pseudobulk tree (after prereqs)."""
    input:
        prerequisites
    output:
        units = outdir + "/function/go_kegg/units.txt",
        alias = outdir + "/function/go_kegg/unit_alias.tsv",
    log:
        logdir + "/function/pseudobulk_ora_gsea_index.log"
    threads: rule_res("pseudobulk_ora_gsea_index").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_index").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_index")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_units.py",
        root=root,
        modes=modes,
        counters=counters,
        mode_dirs=mode_dirs,
        include_subclusters=include_subclusters,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pseudobulk GO/KEGG unit discovery at {current_time}")
            out_units = str(output.units)
            os.makedirs(os.path.dirname(out_units), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--root", str(params.root),
                "--modes", json.dumps(params.modes),
                "--counters", json.dumps(params.counters),
                "--mode-dirs", json.dumps(params.mode_dirs),
            ]
            if params.include_subclusters:
                cmd.append("--include-subclusters")
            cmd += [
                "--out", out_units,
                "--alias-out", str(output.alias),
            ]
            script = receipt_script(f"pseudobulk_ora_gsea_index_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(out_units), "pseudobulk_ora_gsea_index.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during unit discovery: {e}")
            raise RuntimeError(
                f"Error during unit discovery: {e}, you can check the log "
                f"file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk GO/KEGG unit discovery finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")

rule pseudobulk_ora_gsea_go_kegg:
    """GO/KEGG enrichment for one pseudobulk DEG table (up and down split).

    A shared-anchor alias unit (identical contrast registered under several
    comparison keys) copies the canonical unit's outputs instead of
    recomputing identical enrichment.
    """
    input:
        unpack(go_inputs)
    output:
        go_up=go_unit_dir + "/go_up.csv",
        go_down=go_unit_dir + "/go_down.csv",
        kegg_up=go_unit_dir + "/kegg_up.csv",
        kegg_down=go_unit_dir + "/kegg_down.csv",
        gset_up=go_unit_dir + "/gset_up.csv",
        gset_down=go_unit_dir + "/gset_down.csv",
        go_plot=[] if gsets_override else [go_unit_dir + "/go_back_to_back." + fmt for fmt in go_formats],
        kegg_plot=[] if gsets_override else [go_unit_dir + "/kegg_back_to_back." + fmt for fmt in go_formats],
        up_genes=go_unit_dir + "/up_genes.txt",
        down_genes=go_unit_dir + "/down_genes.txt",
        sets_gmt=go_unit_dir + "/go_kegg_sets.gmt",
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_go_kegg.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_go_kegg.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_go_kegg").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_go_kegg").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_go_kegg")
    params:
        rscript=config.get("Procedure", {}).get("Rscript") or "Rscript",
        python=config.get("Procedure", {}).get("python") or "python",
        go_kegg_script=ROOT_DIR + "/modules/function/bin/go-kegg.r",
        reuse_script=ROOT_DIR + "/modules/function/bin/reuse_unit.py",
        species=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("species", "") or "",
        lfc_cut=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("lfc_cut", 1),
        p_cut=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("p_cut", 0.05),
        top=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("top", 10),
        formats=go_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("dpi", 300),
        gsets=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("go_kegg", {}).get("gsets") or [],
        gsets_mode=gsets_mode,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_go_kegg", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start GO/KEGG enrichment for {unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.go_up))
            os.makedirs(unit_outdir, exist_ok=True)

            srcs = getattr(input, "srcs", None)
            if srcs is not None:
                cmd_groups = [[
                    params.python, params.reuse_script,
                    "--dest", unit_outdir,
                    "--copy", *[str(src) for src in srcs],
                ]]
                done_msg = (f"GO/KEGG enrichment for {unit} reused the "
                            f"identical contrast unit outputs")
            else:
                if not params.species:
                    raise ValueError(
                        "Params.function.pseudobulk_ora_gsea.go_kegg.species is empty; "
                        "set it in the config JSON (workflow runs get it derived "
                        "from genome.default by node.py)")
                cmd_groups = [[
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
                ]]
                for fmt in params.formats:
                    cmd_groups[0] += ["--format", str(fmt)]
                cmd_groups[0] += ["--dpi", str(params.dpi)]
                for gset in params.gsets:
                    cmd_groups[0] += ["--gsets", str(gset)]
                cmd_groups[0] += ["--gsets-mode", str(params.gsets_mode)]
                done_msg = (f"GO/KEGG enrichment for {unit} "
                            f"was completed successfully")
            script = receipt_script(
                f"pseudobulk_ora_gsea_go_kegg_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_go_kegg_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                for group in cmd_groups:
                    f.write(" ".join(shlex.quote(str(item))
                                     for item in group) + "\n")
            rule_logger.info("Executing: " + "; ".join(
                " ".join(str(item) for item in group) for group in cmd_groups))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during GO/KEGG enrichment for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during GO/KEGG enrichment for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"GO/KEGG enrichment for {unit} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pseudobulk_ora_gsea_gsea:
    """Preranked GSEA (fgsea) for one pseudobulk DEG table over the GO/KEGG
    universe of the unit's go-kegg.r tables (data-driven gene sets; ORA
    statistics annotated onto gsea.csv)."""
    input:
        unpack(gsea_inputs)
    output:
        gsea_csv=gsea_unit_dir + "/gsea.csv",
        gsea_rnk=gsea_unit_dir + "/gsea.rnk",
        gsea_plot=[gsea_unit_dir + "/gsea." + fmt for fmt in gsea_formats],
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_gsea.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_gsea.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_gsea").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_gsea").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_gsea")
    params:
        rscript=config.get("Procedure", {}).get("Rscript") or "Rscript",
        python=config.get("Procedure", {}).get("python") or "python",
        gsea_script=ROOT_DIR + "/modules/function/bin/gsea.r",
        reuse_script=ROOT_DIR + "/modules/function/bin/reuse_unit.py",
        gene_col="gene",
        value_col=gsea_value_col,
        min_size=gsea_min_size,
        max_size=gsea_max_size,
        formats=gsea_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("gsea", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_gsea", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start GSEA for {unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.gsea_csv))
            os.makedirs(unit_outdir, exist_ok=True)

            alias_gsea = getattr(input, "alias_gsea", None)
            gsea_cmd = [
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
                "--ora-up", input.ora_go_up,
                "--ora-up", input.ora_kegg_up,
                "--ora-up", input.ora_gset_up,
                "--ora-down", input.ora_go_down,
                "--ora-down", input.ora_kegg_down,
                "--ora-down", input.ora_gset_down,
            ]
            for fmt in params.formats:
                gsea_cmd += ["--format", str(fmt)]
            gsea_cmd += ["--dpi", str(params.dpi)]
            if alias_gsea is not None:
                # alias unit: one receipt command -- copy the canonical
                # gsea.csv, then re-render this unit's figures.
                cmd = [
                    params.python, params.reuse_script,
                    "--dest", unit_outdir,
                    "--copy", f"{alias_gsea}:"
                              f"{os.path.basename(str(output.gsea_csv))}",
                    "--then", " ".join(shlex.quote(str(x))
                                       for x in gsea_cmd),
                ]
            else:
                cmd = gsea_cmd
            script = receipt_script(
                f"pseudobulk_ora_gsea_gsea_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_gsea_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during GSEA for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during GSEA for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"GSEA for {unit} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def sig_sets_inputs(wildcards):
    """Every unit's six GO/KEGG ORA tables plus its set GMT (roster source)."""
    units_file = (checkpoints.pseudobulk_ora_gsea_index
                  .get(**wildcards).output.units)
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    tables, gmts = [], []
    for u in lines:
        base = outdir + f"/function/go_kegg/{u}"
        tables += [f"{base}/{n}" for n in
                   ("go_up.csv", "go_down.csv", "kegg_up.csv",
                    "kegg_down.csv", "gset_up.csv", "gset_down.csv")]
        gmts.append(f"{base}/go_kegg_sets.gmt")
    return {"units": units_file, "tables": tables, "gmts": gmts}


checkpoint pseudobulk_ora_gsea_sig_sets:
    """Roster the significant GO/KEGG sets per comparison (data-driven).

    Every contrast of a comparison carries the comparison's union of
    ORA-significant sets so set_focus data exist chain-wide; n_sig_units
    scopes the cross-cell universe to the contrast's own significant sets."""
    input:
        unpack(sig_sets_inputs)
    output:
        sig_sets = outdir + "/function/go_kegg/sig_sets.tsv"
    log:
        logdir + "/function/pseudobulk_ora_gsea_sig_sets.log"
    threads: rule_res("pseudobulk_ora_gsea_sig_sets").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_sig_sets").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_sig_sets")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_sig_sets.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_sig_sets",
                                   log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start significant-set roster at {current_time}")
            out_tsv = str(output.sig_sets)
            os.makedirs(os.path.dirname(out_tsv), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--tables", *[str(x) for x in input.tables],
                "--gmts", *[str(x) for x in input.gmts],
                "--out", out_tsv,
            ]
            script = receipt_script(
                f"pseudobulk_ora_gsea_sig_sets_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_tsv), "pseudobulk_ora_gsea_sig_sets.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during significant-set roster: {e}")
            raise RuntimeError(
                f"Error during significant-set roster: {e}, you can check "
                f"the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"significant-set roster finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pseudobulk_ora_gsea_set_focus:
    """ORA vs GSEA focus tables for one unit x one rostered gene set.

    Figures live in pseudobulk_ora_gsea_set_focus_fig (significant pairs
    only); this table pass feeds the chain and cross-cell statistics."""
    input:
        unpack(set_focus_inputs)
    output:
        ora=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/ora.tsv",
        es_tsv=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/data_es_curve.tsv",
        members_tsv=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/data_ranked_set_members.tsv",
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_set_focus_{set}.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_set_focus_{set}.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_set_focus").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_set_focus").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_set_focus")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/ora_vs_gsea.py",
        gene_col="gene",
        value_col=gsea_value_col,
        legend=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("legend") or "Gene-set",
        set_name=lambda wildcards: wildcards.set,
        figures=focus_figures,
        formats=focus_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_set_focus", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start ORA vs GSEA focus analysis for {unit} "
                f"set {wildcards.set} at {current_time}")
            unit_outdir = os.path.dirname(str(output.ora))
            os.makedirs(unit_outdir, exist_ok=True)

            cmd = [
                params.python, params.script,
                "-i", input.deg,
                "-u", input.up,
                "-d", input.down,
                "-g", input.gmt,
                "-s", params.set_name,
                "-c", input.gsea,
                "--ora-up", input.ora_go_up,
                "--ora-up", input.ora_kegg_up,
                "--ora-up", input.ora_gset_up,
                "--ora-down", input.ora_go_down,
                "--ora-down", input.ora_kegg_down,
                "--ora-down", input.ora_gset_down,
                "--gene-col", params.gene_col,
                "--value-col", params.value_col,
                "--legend-prefix", params.legend,
                "-o", unit_outdir,
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-F", "none"]
            script = receipt_script(
                f"pseudobulk_ora_gsea_set_focus_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_set_focus_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{wildcards.set}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during ORA vs GSEA focus analysis for {unit} "
                f"set {wildcards.set}: {e}")
            raise RuntimeError(
                f"Error occurred during ORA vs GSEA focus analysis for {unit} "
                f"set {wildcards.set}: {e}, you can check the log file "
                f"{log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_set_focus finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pseudobulk_ora_gsea_set_focus_fig:
    """Focus figures of one unit x one significant roster pair.

    Scheduled only for (unit x set) pairs the roster marks significant in
    that unit (sig_cells gate; 不显著不出图).  The engine renders figures
    only (--skip-tables); the table pass owns ora.tsv / data tables."""
    input:
        unpack(set_focus_inputs),
        ora_tsv=go_unit_dir + "/set_focus/{set}/ora.tsv",
        es_tsv=go_unit_dir + "/set_focus/{set}/data_es_curve.tsv",
        members_tsv=go_unit_dir + "/set_focus/{set}/data_ranked_set_members.tsv",
    output:
        plots=[outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/set_focus/{set}/" + fig + "." + fmt for fig in focus_figures for fmt in focus_formats],
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_set_focus_fig_{set}.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/{cell_type}/pseudobulk_ora_gsea_set_focus_fig_{set}.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_set_focus_fig").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_set_focus_fig").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_set_focus_fig")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/ora_vs_gsea.py",
        gene_col="gene",
        value_col=gsea_value_col,
        legend=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("legend") or "Gene-set",
        set_name=lambda wildcards: wildcards.set,
        figures=focus_figures,
        formats=focus_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_set_focus_fig",
                                   log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}/{wildcards.cell_type}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start ORA vs GSEA focus figures for {unit} "
                f"set {wildcards.set} at {current_time}")
            unit_outdir = os.path.dirname(str(input.ora_tsv))
            os.makedirs(unit_outdir, exist_ok=True)

            cmd = [
                params.python, params.script,
                "-i", input.deg,
                "-u", input.up,
                "-d", input.down,
                "-g", input.gmt,
                "-s", params.set_name,
                "-c", input.gsea,
                "--ora-up", input.ora_go_up,
                "--ora-up", input.ora_kegg_up,
                "--ora-up", input.ora_gset_up,
                "--ora-down", input.ora_go_down,
                "--ora-down", input.ora_kegg_down,
                "--ora-down", input.ora_gset_down,
                "--gene-col", params.gene_col,
                "--value-col", params.value_col,
                "--legend-prefix", params.legend,
                "-o", unit_outdir,
                "--dpi", str(params.dpi),
                "--skip-tables",
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-F"] + [str(fig) for fig in params.figures]
            script = receipt_script(
                f"pseudobulk_ora_gsea_set_focus_fig_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_set_focus_fig_{wildcards.counter}_{wildcards.mode}_"
                f"{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.cell_type}_{wildcards.set}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error during ORA vs GSEA focus figures for {unit} "
                f"set {wildcards.set}: {e}")
            raise RuntimeError(
                f"Error during ORA vs GSEA focus figures for {unit} "
                f"set {wildcards.set}: {e}, you can check the log file "
                f"{log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_set_focus_fig finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
checkpoint pseudobulk_ora_gsea_set_locus_chain_index:
    """Discover design comparison chains (>= 2 consecutive contrasts)."""
    input:
        unpack(chain_design_inputs)
    output:
        chains = outdir + "/function/go_kegg/set_locus_chains_raw.tsv"
    log:
        logdir + "/function/pseudobulk_ora_gsea_set_locus_chain_index.log"
    threads: rule_res("pseudobulk_ora_gsea_set_locus_chain_index").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_set_locus_chain_index").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_set_locus_chain_index")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_chains.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "pseudobulk_ora_gsea_set_locus_chain_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start set_locus chain discovery at {current_time}")

            out_chains = str(output.chains)
            os.makedirs(os.path.dirname(out_chains), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--units", str(input.units),
                "--sig-sets", str(input.sig_sets),
                "--out", out_chains,
            ]
            if input.designs:
                cmd += ["--designs", *[str(x) for x in input.designs]]
            script = receipt_script(
                f"pseudobulk_ora_gsea_set_locus_chain_index_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_chains),
                "pseudobulk_ora_gsea_set_locus_chain_index.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during set_locus chain discovery: {e}")
            raise RuntimeError(
                f"Error during set_locus chain discovery: {e}, you can "
                f"check the log file {log_path} for more details.")



        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_set_focus_fig finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def set_locus_policy_inputs(wildcards):
    """Stats files of the raw chain rows' units (TE-level rows excluded:
    gene sets do not apply to TE-level DEG tables).  Per unit: the six
    go-kegg.r ORA tables plus GSEA gsea.csv.  Per-set set_focus ora.tsv
    files exist only for ORA-significant units (不显著不出表) and are never
    policy inputs -- ora_source reads the six tables for every unit."""
    rows_file = (checkpoints.pseudobulk_ora_gsea_set_locus_chain_index
                 .get(**wildcards).output.chains)
    stat_oras, stat_gseas, stat_gmts = [], [], []
    seen = set()
    with open(rows_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            counter, mode, tissue, _comp, cell_type, _set_name, contrasts = \
                row[:7]
            if mode == "te":
                continue
            for contrast in contrasts.split(","):
                key = (counter, mode, tissue, contrast, cell_type)
                if key in seen:
                    continue
                seen.add(key)
                unit_dir = (outdir + f"/function/go_kegg/{counter}/{mode}"
                            f"/{tissue}/{contrast}/{cell_type}")
                stat_gseas.append(unit_dir + "/GSEA/gsea.csv")
                stat_gmts.append(unit_dir + "/go_kegg_sets.gmt")
                stat_oras += [unit_dir + f"/{stem}.csv" for stem in
                              ("go_up", "go_down", "kegg_up", "kegg_down",
                               "gset_up", "gset_down")]
    return {"rows": rows_file, "stat_oras": stat_oras,
            "stat_gseas": stat_gseas, "stat_gmts": stat_gmts}


checkpoint pseudobulk_ora_gsea_set_locus_policy:
    """Annotate chain rows with figure selection from real statistics.

    Output policy: only ORA-significant sets (every contrast padj < 0.05);
    figure = set_locus for chains >= 3 contrasts or GSEA significant in
    every contrast, concordance otherwise."""
    input:
        unpack(set_locus_policy_inputs)
    output:
        chains = outdir + "/function/go_kegg/set_locus_chains.tsv",
        stats = outdir + "/function/go_kegg/set_locus_stats_manifest.tsv"
    log:
        logdir + "/function/pseudobulk_ora_gsea_set_locus_policy.log"
    threads: rule_res("pseudobulk_ora_gsea_set_locus_policy").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_set_locus_policy").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_set_locus_policy")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_chains.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "pseudobulk_ora_gsea_set_locus_policy", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start set_locus chain policy annotation at {current_time}")
            out_chains = str(output.chains)
            os.makedirs(os.path.dirname(out_chains), exist_ok=True)
            out_stats = str(output.stats)
            with open(out_stats, "w") as fh:
                fh.write("unit\tgsea\tgmt\tgo_up\tgo_down\tkegg_up"
                         "\tkegg_down\tgset_up\tgset_down\n")
                for gsea_path in input.stat_gseas:
                    unit_dir = os.path.dirname(
                        os.path.dirname(str(gsea_path)))
                    rel = os.path.relpath(gsea_path,
                                          os.path.dirname(out_chains))
                    unit = rel.split("/GSEA/")[0]
                    row = [unit, str(gsea_path),
                           os.path.join(unit_dir, "go_kegg_sets.gmt")] + [
                        os.path.join(unit_dir, f"{stem}.csv")
                        for stem in ("go_up", "go_down", "kegg_up",
                                     "kegg_down", "gset_up", "gset_down")]
                    fh.write("\t".join(row) + "\n")
            cmd = [
                params.python, params.script,
                "--policy-in", str(input.rows),
                "--stat-manifest", out_stats,
                "--out", out_chains,
            ]
            script = receipt_script(
                f"pseudobulk_ora_gsea_set_locus_policy_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_chains),
                "pseudobulk_ora_gsea_set_locus_policy.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during set_locus policy annotation: {e}")
            raise RuntimeError(
                f"Error during set_locus policy annotation: {e}, you can "
                f"check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_set_focus_fig finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pseudobulk_ora_gsea_set_locus:
    """Set-locus figure for one design comparison chain x cell type x set.

    One rule serves both methods the discovery policy may assign in
    chains.tsv: {stem}=set_locus_chain (stacked set-locus panels; policy
    reason "chain >= 3 contrasts" or "GSEA significant in every contrast")
    and {stem}=set_locus_concordance (single coordinate system A x B log2FC,
    ORA significant but GSEA not). The policy decides the stem, the engine
    renders accordingly (--figures set_locus|concordance)."""
    input:
        unpack(lambda wildcards: set_locus_chain_units(
            wildcards,
            "set_locus" if wildcards.stem == "set_locus_chain"
            else "concordance"))
    output:
        plots=[outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/set_locus_chain/{comparison}/{cell_type}/{set}/{stem}." + fmt for fmt in focus_formats],
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{comparison}/{cell_type}/pseudobulk_ora_gsea_set_locus_{stem}_{set}.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{comparison}/{cell_type}/pseudobulk_ora_gsea_set_locus_{stem}_{set}.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_set_locus").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_set_locus").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_set_locus")
    params:
        set_name=lambda wildcards: wildcards.set,
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/set_locus_chain.py",
        legend=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("legend") or "Gene-set",
        value_col=gsea_value_col,
        max_labels=set_focus_chain_max_labels,
        formats=focus_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
        figure=lambda wildcards: ("set_locus" if wildcards.stem == "set_locus_chain"
                                  else "concordance"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "pseudobulk_ora_gsea_set_locus", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.comparison}/{wildcards.cell_type}"
                f"/{wildcards.set}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start set_locus figure ({wildcards.stem}) for {unit} "
                f"at {current_time}")
            unit_outdir = os.path.dirname(str(output.plots[0]))
            os.makedirs(unit_outdir, exist_ok=True)
            out_base = os.path.join(unit_outdir, wildcards.stem)
            cmd = [
                params.python, params.script,
                "--design", str(input.design),
                "--tissue", wildcards.tissue,
                "--comparison", wildcards.comparison,
                "--set", params.set_name,
                "--legend-prefix", params.legend,
                "--members", *[str(x) for x in input.members],
                "--es-curves", *[str(x) for x in input.es],
                "--ora-tables", *[str(x) for x in input.ora],
                "--gsea-tables", *[str(x) for x in input.gsea],
                "--figures", params.figure,
                "--degs", *[str(x) for x in input.degs],
                "--up-lists", *[str(x) for x in input.ups],
                "--down-lists", *[str(x) for x in input.downs],
                "--concordance-out", out_base,
                "--value-col", str(params.value_col),
                "--max-labels", str(params.max_labels),
                "-o", out_base,
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"pseudobulk_ora_gsea_set_locus_{wildcards.stem}_"
                f"{wildcards.counter}_{wildcards.mode}_{wildcards.tissue}_"
                f"{wildcards.comparison}_{wildcards.cell_type}_"
                f"{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_set_locus_{wildcards.stem}_"
                    f"{wildcards.counter}_{wildcards.mode}_{wildcards.tissue}_"
                    f"{wildcards.comparison}_{wildcards.cell_type}_"
                    f"{wildcards.set}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during set_locus figure for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during set_locus figure for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_set_locus finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def set_locus_overview_inputs(wildcards):
    """Selected chain rows' stats of one comparison x set (overview figures)."""
    policy = checkpoints.pseudobulk_ora_gsea_set_locus_policy.get(**wildcards)
    chains_file = policy.output.chains
    manifest = policy.output.stats
    design = os.path.join(root, wildcards.tissue, wildcards.counter,
                          "compare_design.json")
    stat_oras, stat_gseas, stat_gmts = [], [], []
    seen = set()
    with open(chains_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            if (row[0] == wildcards.counter and row[1] == wildcards.mode
                    and row[2] == wildcards.tissue
                    and row[3] == wildcards.comparison
                    and path_set(row[5]) == wildcards.set
                    and row[7] in ("set_locus", "concordance")):
                for contrast in row[6].split(","):
                    key = (contrast, row[4])
                    if key in seen:
                        continue
                    seen.add(key)
                    unit_dir = (outdir + f"/function/go_kegg/{row[0]}"
                                f"/{row[1]}/{row[2]}/{contrast}/{row[4]}")
                    stat_gseas.append(unit_dir + "/GSEA/gsea.csv")
                    stat_gmts.append(unit_dir + "/go_kegg_sets.gmt")
                    stat_oras += [unit_dir + f"/{stem}.csv" for stem in
                                  ("go_up", "go_down", "kegg_up",
                                   "kegg_down", "gset_up", "gset_down")]
    return {"chains": chains_file, "manifest": manifest, "design": design,
            "stat_oras": stat_oras, "stat_gseas": stat_gseas,
            "stat_gmts": stat_gmts}


rule pseudobulk_ora_gsea_set_locus_overview:
    """Chain response-pattern overview of one gene set across cell types.

    NES trajectory slope panel + ORA padj matrix (nes_slope_matrix) over
    the discovery policy's selected rows, plus summary.tsv with the
    plotted statistics. Legend entries render only categories present."""
    input:
        unpack(set_locus_overview_inputs)
    output:
        plots=[outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/set_locus_chain/{comparison}/_overview/{set}/" + stem + "." + fmt
               for stem in ("nes_slope_matrix",)
               for fmt in focus_formats],
        summary=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/set_locus_chain/{comparison}/_overview/{set}/summary.tsv",
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{comparison}/pseudobulk_ora_gsea_set_locus_overview_{set}.log"
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{comparison}/pseudobulk_ora_gsea_set_locus_overview_{set}.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_set_locus_overview").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_set_locus_overview").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_set_locus_overview")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/overview_patterns.py",
        set_name=lambda wildcards: wildcards.set,
        formats=focus_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "pseudobulk_ora_gsea_set_locus_overview", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.comparison}/{wildcards.set}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start set_locus pattern overview for {unit} "
                f"at {current_time}")
            out_dir = os.path.dirname(str(output.summary))
            os.makedirs(out_dir, exist_ok=True)
            cmd = [
                params.python, params.script,
                "--set", params.set_name,
                "--chains", str(input.chains),
                "--stat-manifest", str(input.manifest),
                "--design", str(input.design),
                "--comparison", wildcards.comparison,
                "--counter", wildcards.counter,
                "--mode", wildcards.mode,
                "--tissue", wildcards.tissue,
                "--outdir", out_dir,
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            script = receipt_script(
                f"pseudobulk_ora_gsea_set_locus_overview_"
                f"{wildcards.counter}_{wildcards.mode}_{wildcards.tissue}_"
                f"{wildcards.comparison}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                out_dir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_set_locus_overview_"
                f"{wildcards.counter}_{wildcards.mode}_{wildcards.tissue}_"
                f"{wildcards.comparison}_{wildcards.set}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error during set_locus pattern overview for {unit}: {e}")
            raise RuntimeError(
                f"Error during set_locus pattern overview for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")



        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_set_locus_overview finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def cross_cell_inputs(wildcards):
    """gsea.csv + the six go-kegg.r ORA tables of this contrast's units.

    Units absent from units.txt are not collected.  Statistics are read
    through ora_source from the six per-unit tables (they exist for every
    unit); per-set set_focus ora.tsv files exist only for ORA-significant
    units (不显著不出表) and are never inputs here.
    """
    units_file = (checkpoints.pseudobulk_ora_gsea_index
                  .get(**wildcards).output.units)
    prefix = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
              f"/{wildcards.contrast}/")
    unit_dir = (outdir + f"/function/go_kegg/{wildcards.counter}"
                f"/{wildcards.mode}/{wildcards.tissue}/{wildcards.contrast}")
    gsea, ora, gmts = [], [], []
    with open(units_file) as fh:
        for ln in fh:
            line = ln.strip()
            if not line.startswith(prefix):
                continue
            cell_type = line.split("/")[4]
            gsea.append(unit_dir + f"/{cell_type}/GSEA/gsea.csv")
            gmts.append(unit_dir + f"/{cell_type}/go_kegg_sets.gmt")
            ora += [unit_dir + f"/{cell_type}/{stem}.csv" for stem in
                    ("go_up", "go_down", "kegg_up", "kegg_down",
                     "gset_up", "gset_down")]
    if not gsea:
        raise ValueError(f"no unit of {prefix.rstrip('/')} in {units_file}")
    return {"gsea": gsea, "ora": ora, "gmt": gmts}


rule pseudobulk_ora_gsea_cross_cell:
    """Cross-cell NES overview of one gene set (gene-level units only).

    Cell types of one contrast x one set: ORA up/down padj heat strips plus
    an NES lollipop, row-gated by ORA significance. Statistics are read from
    the units' GSEA/gsea.csv and the six go-kegg.r ORA tables (ora_source,
    never recomputed).
    Which combinations reach this rule is decided by the cross_cell index
    (product=figure) and aggregated in cross_cell_targets; the gene-mode gate
    lives there too, not in the input function. Combinations with nothing to
    draw produce no output (the index row keeps the reason)."""
    input:
        unpack(cross_cell_inputs)
    output:
        plots=[outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/cross_cell/{set}/cross_cell_NES_overview." + fmt for fmt in cross_formats],
        tsv=outdir + "/function/go_kegg/{counter}/{mode}/{tissue}/{contrast}/cross_cell/{set}/cross_cell_NES_overview.tsv",
    log:
        logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/pseudobulk_ora_gsea_cross_cell_{set}.log",
    benchmark: logdir + "/function/{counter}/{mode}/{tissue}/{contrast}/pseudobulk_ora_gsea_cross_cell_{set}.benchmark.tsv",
    threads: rule_res("pseudobulk_ora_gsea_cross_cell").get("threads", 1),
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_cross_cell").get("mem_mb", 8000),
    conda:
        "../function.yaml",
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_cross_cell"),
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/cross_cell_overview.py",
        set_name=lambda wildcards: wildcards.set,
        formats=cross_formats,
        dpi=config.get("Params", {}).get("function", {}).get("pseudobulk_ora_gsea", {}).get("cross_cell", {}).get("dpi", 300),
        row_gate=cross_row_gate,
        sig=cross_sig,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "pseudobulk_ora_gsea_cross_cell", log_file=log_path)
        unit = (f"{wildcards.counter}/{wildcards.mode}/{wildcards.tissue}"
                f"/{wildcards.contrast}")
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start cross-cell NES overview for {unit} "
                f"set {wildcards.set} at {current_time}")
            out_dir = os.path.dirname(str(output.tsv))
            os.makedirs(out_dir, exist_ok=True)
            contrast_dir = os.path.dirname(os.path.dirname(out_dir))
            cmd = [
                params.python, params.script,
                "--contrast-dir", contrast_dir,
                "--set", params.set_name,
                "--gsea-tables", *[str(x) for x in input.gsea],
                "--ora-tables", *[str(x) for x in input.ora],
                "-o", out_dir,
                "--sig", str(params.sig),
                "--row-gate", params.row_gate,
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"pseudobulk_ora_gsea_cross_cell_{wildcards.counter}_"
                f"{wildcards.mode}_{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                out_dir,
                receipt_basename(
                    f"pseudobulk_ora_gsea_cross_cell_{wildcards.counter}_"
                f"{wildcards.mode}_{wildcards.tissue}_{wildcards.contrast}_"
                f"{wildcards.set}.sh"))
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during cross-cell NES overview for {unit} "
                f"set {wildcards.set}: {e}")
            raise RuntimeError(
                f"Error occurred during cross-cell NES overview for {unit} "
                f"set {wildcards.set}: {e}, you can check the log file "
                f"{log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_cross_cell finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def cross_cell_index_inputs(wildcards):
    """Every unit's gsea.csv plus its six go-kegg.r ORA tables.

    The index is read-only over the statistics the tree carries.  The row
    gate reads the six tables through ora_source for every rostered set;
    per-set set_focus ora.tsv files exist only for ORA-significant units
    (不显著不出表) and are never inputs here, so no table job is pulled.
    A set with no membership in the unit is untestable there and comes back
    padded (padj=1), failing the row gate like any ns set."""
    units_file = (checkpoints.pseudobulk_ora_gsea_index
                  .get(**wildcards).output.units)
    sig_file = (checkpoints.pseudobulk_ora_gsea_sig_sets
                .get(**wildcards).output.sig_sets)
    gsea, ora, gmts = [], [], []
    with open(units_file) as fh:
        for ln in fh:
            unit = ln.strip()
            if not unit:
                continue
            unit_dir = outdir + "/function/go_kegg/" + unit
            gsea.append(unit_dir + "/GSEA/gsea.csv")
            gmts.append(unit_dir + "/go_kegg_sets.gmt")
            ora += [unit_dir + f"/{stem}.csv" for stem in
                    ("go_up", "go_down", "kegg_up", "kegg_down",
                     "gset_up", "gset_down")]
    tc_pairs = sorted({(ln.strip().split("/")[0], ln.strip().split("/")[2])
                       for ln in open(units_file) if ln.strip()})
    designs = [os.path.join(root, tissue, counter, "compare_design.json")
               for counter, tissue in tc_pairs]
    designs = [p for p in designs if os.path.isfile(p)]
    return {"gsea": gsea, "ora": ora, "gmt": gmts, "designs": designs,
            "sig_sets": sig_file}


checkpoint pseudobulk_ora_gsea_cross_cell_index:
    """Decide figure vs skipped for every contrast x gene set."""
    input:
        unpack(cross_cell_index_inputs)
    output:
        index = outdir + "/function/go_kegg/cross_cell_index.tsv",
        gsea_list = (outdir + "/function/go_kegg/"
                     "cross_cell_index_gsea_tables.txt"),
        ora_list = (outdir + "/function/go_kegg/"
                    "cross_cell_index_ora_tables.txt"),
    log:
        logdir + "/function/pseudobulk_ora_gsea_cross_cell_index.log"
    benchmark: logdir + "/function/pseudobulk_ora_gsea_cross_cell_index.benchmark.tsv"
    threads: rule_res("pseudobulk_ora_gsea_cross_cell_index").get("threads", 1)
    resources:
        mem_mb=rule_res("pseudobulk_ora_gsea_cross_cell_index").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_cross_cell_index")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_cross_cell.py",
        sig=cross_sig,
        row_gate=cross_row_gate,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "pseudobulk_ora_gsea_cross_cell_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start cross-cell index discovery at {current_time}")
            out_index = str(output.index)
            os.makedirs(os.path.dirname(out_index), exist_ok=True)
            gsea_tables = list(getattr(input, "gsea", None) or [])
            ora_tables = list(getattr(input, "ora", None) or [])
            design_files = list(getattr(input, "designs", None) or [])
            # Whole-tree rosters exceed the exec ARG_MAX (~2 MB) when splatted
            # into argv; hand the engine the lists as files instead.
            gsea_list_file = str(output.gsea_list)
            ora_list_file = str(output.ora_list)
            for list_file, paths in ((gsea_list_file, gsea_tables),
                                     (ora_list_file, ora_tables)):
                with open(list_file, "w") as fh:
                    for table_path in paths:
                        fh.write(f"{table_path}\n")
            cmd = [
                params.python, params.script,
                "--sig", str(params.sig),
                "--row-gate", params.row_gate,
                "--out", out_index,
            ]
            if design_files:
                cmd += ["--designs", *[str(x) for x in design_files]]
            cmd += [
                "--gsea-tables-file", gsea_list_file,
                "--ora-tables-file", ora_list_file,
                "--sig-sets", str(input.sig_sets),
            ]
            script = receipt_script(
                f"pseudobulk_ora_gsea_cross_cell_index_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_index),
                "pseudobulk_ora_gsea_cross_cell_index.sh")
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(item)) for item in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during cross-cell index discovery: {e}")
            raise RuntimeError(
                f"Error during cross-cell index discovery: {e}, you can check "
                f"the log file {log_path} for more details.")



        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_cross_cell finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def cross_cell_targets(wildcards):
    """cross_cell figure products of the index, gene mode only.

    product=figure -> every configured figure format plus the data TSV;
    product=skipped -> no target (the index row keeps the reason).  Index
    rows carry every mode the unit discovery found, and gene sets do not
    apply to TE-level units, so the mode gate lives here on the output side
    (never in an input function).  Unconfigured modules self-guard through
    the empty index the checkpoint writes.
    """
    index_file = (checkpoints.pseudobulk_ora_gsea_cross_cell_index
                  .get(**wildcards).output.index)
    targets = []
    with open(index_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            counter, mode, tissue, contrast, set_name = row[:5]
            if mode != "gene":
                continue
            base = (outdir + f"/function/go_kegg/{counter}/{mode}/{tissue}"
                    f"/{contrast}/cross_cell/{path_set(set_name)}"
                    "/cross_cell_NES_overview")
            if row[7] == "figure":
                targets += [f"{base}.{fmt}" for fmt in cross_formats]
                targets.append(base + ".tsv")
    return targets


def go_kegg_targets(wildcards):
    """go_up.csv, the GO/KEGG set GMT and both back-to-back figures of every
    discovered unit (resolved after the checkpoint; all go_kegg formats)."""
    units_file = checkpoints.pseudobulk_ora_gsea_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return ([outdir + f"/function/go_kegg/{u}/go_up.csv" for u in lines]
            + [outdir + f"/function/go_kegg/{u}/go_kegg_sets.gmt" for u in lines]
            + [outdir + f"/function/go_kegg/{u}/{stem}.{fmt}"
               for u in lines
               for stem in ("go_back_to_back", "kegg_back_to_back")
               for fmt in go_formats])


def gsea_targets(wildcards):
    """gsea.csv plus the waterfall figures of every discovered unit within the
    configured modes (all gsea formats). Gene sets are data-driven (the
    unit's go_kegg_sets.gmt), so no GMT guard is needed here."""
    units_file = checkpoints.pseudobulk_ora_gsea_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return [outdir + f"/function/go_kegg/{u}/{name}"
            for u in lines if (not modes or u.split("/")[1] in modes) and (not counters or u.split("/")[0] in counters)
            for name in (["GSEA/gsea.csv"]
                         + [f"GSEA/gsea.{fmt}" for fmt in gsea_formats])]


def set_focus_targets(wildcards):
    """Focus figures of every significant unit x set x figure x format within
    the configured modes (roster sig_cells gate; 不显著不出图)."""
    units_file = checkpoints.pseudobulk_ora_gsea_index.get(**wildcards).output.units
    sig_file = (checkpoints.pseudobulk_ora_gsea_sig_sets
                .get(**wildcards).output.sig_sets)
    pairs = roster_sig_pairs(sig_file)
    targets = []
    with open(units_file) as fh:
        for ln in fh:
            unit = ln.strip()
            if not unit or (modes and unit.split("/")[1] not in modes) \
                    or (counters and unit.split("/")[0] not in counters):
                continue
            for token in pairs.get(tuple(unit.split("/")), []):
                targets += [outdir + f"/function/go_kegg/{unit}/set_focus/"
                            f"{token}/{fig}.{fmt}"
                            for fig in focus_figures
                            for fmt in focus_formats]
    return targets


def set_locus_chain_targets(wildcards):
    """Chain figure of every discovered chain row (empty = unconfigured)."""
    if not set_focus_chain:
        return []
    chains_file = (checkpoints.pseudobulk_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    stem_by_figure = {"set_locus": "set_locus_chain",
                      "concordance": "set_locus_concordance"}
    return [outdir + f"/function/go_kegg/{r[0]}/{r[1]}/{r[2]}/"
            f"set_locus_chain/{r[3]}/{r[4]}/{path_set(r[5])}/"
            f"{stem_by_figure[r[7]]}.{fmt}"
            for r in rows if r[7] in stem_by_figure
            for fmt in focus_formats]


def set_locus_overview_targets(wildcards):
    """Pattern-overview figures of every comparison x set with selected rows
    covering >= 2 cell types.

    A single significant cell type carries no cross-cell pattern story, so
    (comparison x set) combos below two cell types get no target at all --
    neither nes_slope_matrix nor summary.tsv (same skip semantics as the
    cross_cell single_significant_cell rows; the chains.tsv rows keep the
    record, no marker files)."""
    if not set_focus_chain:
        return []
    chains_file = (checkpoints.pseudobulk_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    cells = {}
    with open(chains_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            if row[7] in ("set_locus", "concordance"):
                key = (row[0], row[1], row[2], row[3], path_set(row[5]))
                cells.setdefault(key, set()).add(row[4])
    return [outdir + f"/function/go_kegg/{c}/{m}/{t}/set_locus_chain/"
            f"{comp}/_overview/{s}/{stem}.{fmt}"
            for (c, m, t, comp, s) in sorted(k for k, cs in cells.items()
                                             if len(cs) >= 2)
            for stem in ("nes_slope_matrix",)
            for fmt in focus_formats]


rule pseudobulk_ora_gsea_done:
    """Write the sentinel node.py registers once every unit finished."""
    input:
        go_kegg_targets,
        gsea_targets,
        set_focus_targets,
        set_locus_chain_targets,
        set_locus_overview_targets,
        cross_cell_targets
    output:
        done = outdir + "/function/go_kegg/enrichment.done"
    log:
        logdir + "/function/pseudobulk_ora_gsea_done.log"
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "pseudobulk_ora_gsea_done")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_ora_gsea_done", log_file=log_path)
        start_ts = time.time()
        try:
            open(log_path, "a").close()
            rule_logger = setup_logger("pseudobulk_ora_gsea_done", log_file=log_path)
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pseudobulk_ora_gsea_done at {current_time}")
            with open(str(output.done), "w") as fh:
                fh.write(current_time + "\n")
            rule_logger.info(f"pseudobulk GO/KEGG enrichment completed at {current_time}")


        except Exception as e:
            rule_logger.error(f"Error occurred during pseudobulk_ora_gsea_done: {e}\n")
            raise RuntimeError(f"Error occurred during pseudobulk_ora_gsea_done: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_ora_gsea_done finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pseudobulk_ora_gsea_result:
    """Panel rule: every discovered unit's enrichment table plus the sentinel."""
    input:
        units=go_kegg_targets,
        gsea=gsea_targets,
        focus=set_focus_targets,
        chains=set_locus_chain_targets,
        overview=set_locus_overview_targets,
        cross_cell=cross_cell_targets,
        done=outdir + "/function/go_kegg/enrichment.done"