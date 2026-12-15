include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
comparisons = config.get("comparisons") or {}

prerequisites = config.get("prerequisites") or []

go_root = outdir + "/function/rnaseq_ora_gsea"
go_unit_dir = go_root + "/{genome}/{contrast}"
gsea_unit_dir = go_unit_dir + "/GSEA"


def path_set(name: str) -> str:
    """Filesystem token for a gene-set name in output paths (space -> _).

    Official set names stay verbatim in chains.tsv, tables, figure legends
    and all name-based lookups; only path segments are sanitized (spaces and
    path separators -> _; quote characters dropped -- snakemake eats a
    leading single quote in wildcard values and the declared vs written
    paths diverge)."""
    return name.replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")


def module_genomes():
    """Genomes with Params.function.<genome>.rnaseq_ora_gsea.enabled set."""
    out = []
    for genome, block in (config.get("Params", {}).get("function", {})
                          or {}).items():
        if not isinstance(block, dict):
            continue
        if (block.get("rnaseq_ora_gsea", {}) or {}).get("enabled"):
            out.append(genome)
    return sorted(out)


def uniform_list(section, key, default):
    """One parse-time list shared by every enabled genome.

    Rule output lists expand at parse time, so the value behind an output
    (formats, set_focus.figures) must be identical across genomes; a
    divergence is a config error and fails the parse with the key path."""
    found = {}
    for genome in module_genomes():
        fmts = (config.get("Params", {}).get("function", {}).get(genome, {})
                .get("rnaseq_ora_gsea", {}).get(section, {}).get(key))
        if fmts:
            found[genome] = [str(x) for x in fmts] if not isinstance(
                fmts, str) else [fmts]
    distinct = {tuple(v) for v in found.values()}
    if len(distinct) > 1:
        raise ValueError(
            f"Params.function.<genome>.rnaseq_ora_gsea.{section}.{key} must "
            f"be identical across genomes (rule outputs expand at parse "
            f"time): {found}")
    return list(next(iter(distinct))) if distinct else list(default)


def gsets_override_uniform():
    """Whether every enabled genome runs ONLY its custom gene sets.

    gsets_mode=override with a non-empty gsets list drops the GO/KEGG
    back-to-back figures from the declared outputs; the state must be
    uniform across genomes (output lists expand at parse time) and gsets
    emptiness decides it (empty gsets always run GO/KEGG)."""
    states = {}
    for genome in module_genomes():
        block = (config.get("Params", {}).get("function", {}).get(genome, {})
                 .get("rnaseq_ora_gsea", {}).get("go_kegg", {}))
        gsets = block.get("gsets") or []
        mode = block.get("gsets_mode") or "override"
        states[genome] = bool(gsets) and mode == "override"
    if len(set(states.values())) > 1:
        raise ValueError(
            "Params.function.<genome>.rnaseq_ora_gsea.go_kegg.gsets/"
            "gsets_mode must put every genome in the same override state "
            f"(rule outputs expand at parse time): {states}")
    return bool(states) and all(states.values())


def chains_map():
    """genome -> configured chain entries (Params chains knob)."""
    out = {}
    for genome in module_genomes():
        entries = (config.get("Params", {}).get("function", {}).get(genome, {})
                   .get("rnaseq_ora_gsea", {}).get("chains") or [])
        out[genome] = entries
    return out


go_formats = uniform_list("go_kegg", "formats", ["png"])
gsea_formats = uniform_list("gsea", "formats", ["png"])
focus_formats = uniform_list("set_focus", "formats", ["png"])
focus_figures = uniform_list(
    "set_focus", "figures",
    ["ora_vs_gsea", "single_panel", "rank_aligned"])
gsets_override = gsets_override_uniform()


def deg_table(wildcards, contrast=None):
    """DEG table of one unit (RNAseq DESeq2 TEcount gene contract)."""
    name = contrast or wildcards.contrast
    return os.path.join(
        indir, wildcards.genome, name, "TEcount",
        f"{name}.TEcount_Gene.name.tsv")


def roster_sig_pairs(sig_file: str) -> dict:
    """(genome, contrast) -> tokens significant there.

    Drives the set_focus figure gate (不显著不出图): figures are drawn only
    for units the roster marks significant."""
    out = {}
    with open(sig_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            genome, contrast, _name, token = row[:4]
            out.setdefault((genome, contrast), []).append(token)
    return out


def go_inputs(wildcards):
    """Inputs of one GO/KEGG unit (the unit's DEG table)."""
    return {"deg": deg_table(wildcards)}


def gsea_inputs(wildcards):
    """DEG table + the unit's GO/KEGG outputs (GSEA 输入契约).

    Gene sets are data-driven: go-kegg.r exports go_kegg_sets.gmt covering
    every term its six ORA tables tested (the GO+KEGG background universe,
    full annotation membership) plus the custom --gsets gene sets, and the
    six tables carry the ORA statistics gsea.r annotates onto gsea.csv."""
    unit_dir = go_root + f"/{wildcards.genome}/{wildcards.contrast}"
    return {
        "deg": deg_table(wildcards),
        "gmt": unit_dir + "/go_kegg_sets.gmt",
        "ora_go_up": unit_dir + "/go_up.csv",
        "ora_go_down": unit_dir + "/go_down.csv",
        "ora_kegg_up": unit_dir + "/kegg_up.csv",
        "ora_kegg_down": unit_dir + "/kegg_down.csv",
        "ora_gset_up": unit_dir + "/gset_up.csv",
        "ora_gset_down": unit_dir + "/gset_down.csv",
    }


def set_focus_inputs(wildcards):
    """DEG + up/down lists + fgsea table + the unit's GO/KEGG outputs.

    Data-driven gene sets: membership comes from the unit's
    go_kegg_sets.gmt and the ORA statistics are extracted from the unit's
    six go-kegg.r tables (single source of truth)."""
    unit_dir = go_root + f"/{wildcards.genome}/{wildcards.contrast}"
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


def set_locus_chain_units(wildcards, figure=None):
    """Chain files of one genome x chain x set (from chains.tsv).

    `figure` selects the method row ("set_locus" / "concordance"); rows the
    discovery policy assigned to another method or skipped fail fast.
    """
    chains_file = (checkpoints.rnaseq_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    for row in rows:
        if (row[0] == wildcards.genome
                and (row[1] == wildcards.chain
                     or path_set(row[1]) == wildcards.chain)
                and path_set(row[2]) == wildcards.set):
            if figure is not None and row[4] != figure:
                raise ValueError(
                    f"chain row {wildcards.chain}/{wildcards.set} uses "
                    f"figure {row[4]!r} ({row[7]}), not {figure!r}")
            contrasts = row[3].split(",")
            unit_dir = go_root + "/" + wildcards.genome
            focus = (unit_dir + "/{c}/set_focus/" + wildcards.set)
            return {
                "chains_table": chains_file,
                "members": [focus.format(c=c)
                            + "/data_ranked_set_members.tsv"
                            for c in contrasts],
                "es": [focus.format(c=c) + "/data_es_curve.tsv"
                       for c in contrasts],
                "ora": [focus.format(c=c) + "/ora.tsv" for c in contrasts],
                "gsea": [unit_dir + f"/{c}/GSEA/gsea.csv"
                         for c in contrasts],
                "degs": [deg_table(wildcards, c) for c in contrasts],
                "ups": [unit_dir + f"/{c}/up_genes.txt"
                        for c in contrasts],
                "downs": [unit_dir + f"/{c}/down_genes.txt"
                          for c in contrasts],
            }
    raise ValueError(
        f"no set_locus_chain row for {wildcards.chain}/"
        f"{wildcards.set} in {chains_file}")


def set_locus_overview_inputs(wildcards):
    """Selected chain rows' stats of one genome x chain (overview figures)."""
    policy = checkpoints.rnaseq_ora_gsea_set_locus_policy.get(**wildcards)
    chains_file = policy.output.chains
    manifest = policy.output.stats
    stat_oras, stat_gseas, stat_gmts = [], [], []
    seen = set()
    with open(chains_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            if (row[0] == wildcards.genome
                    and (row[1] == wildcards.chain
                         or path_set(row[1]) == wildcards.chain)
                    and row[4] in ("set_locus", "concordance")):
                for contrast in row[3].split(","):
                    key = (contrast, row[2])
                    if key in seen:
                        continue
                    seen.add(key)
                    unit_dir = go_root + f"/{row[0]}/{contrast}"
                    stat_gseas.append(unit_dir + "/GSEA/gsea.csv")
                    stat_gmts.append(unit_dir + "/go_kegg_sets.gmt")
                    stat_oras += [unit_dir + f"/{stem}.csv" for stem in
                                  ("go_up", "go_down", "kegg_up",
                                   "kegg_down", "gset_up", "gset_down")]
    return {"chains": chains_file, "manifest": manifest,
            "stat_oras": stat_oras, "stat_gseas": stat_gseas,
            "stat_gmts": stat_gmts}


def chain_labels_json(wildcards):
    """Ordered chain items of one chains.tsv row for the figure engine."""
    chains_file = (checkpoints.rnaseq_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    for row in rows:
        if (row[0] == wildcards.genome
                and (row[1] == wildcards.chain
                     or path_set(row[1]) == wildcards.chain)
                and path_set(row[2]) == wildcards.set):
            genome_cmp = comparisons.get(wildcards.genome, {})
            items = []
            for contrast in row[3].split(","):
                info = genome_cmp.get(contrast)
                if not info:
                    raise ValueError(
                        f"contrast {contrast!r} of chain "
                        f"{row[1]!r} missing from the workflow comparisons "
                        f"config (genome {wildcards.genome})")
                items.append({
                    "contrast": contrast,
                    "control": info["control_group_name"],
                    "experimental": info["experimental_group_name"],
                })
            return json.dumps(items)
    raise ValueError(
        f"no set_locus_chain row for {wildcards.chain}/"
        f"{wildcards.set} in {chains_file}")


wildcard_constraints:
    genome="[^/]+",
    contrast="[^/]+",
    set="[^/]+",
    chain="[^/]+",
    stem="(set_locus_chain|set_locus_concordance)"


checkpoint rnaseq_ora_gsea_index:
    """Discover enrichment units under the diff_expression tree (enabled genomes)."""
    input:
        prerequisites
    output:
        units = go_root + "/units.txt",
    log:
        logdir + "/rnaseq_ora_gsea/rnaseq_ora_gsea_index.log"
    threads: rule_res("rnaseq_ora_gsea_index").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_index").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_index")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_rnaseq_units.py",
        indir=indir,
        genomes=module_genomes(),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start RNAseq ORA/GSEA unit discovery at {current_time}")
            out_units = str(output.units)
            os.makedirs(os.path.dirname(out_units), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--indir", str(params.indir),
                "--genomes", *[str(g) for g in params.genomes],
                "--out", out_units,
            ]
            script = receipt_script(f"rnaseq_ora_gsea_index_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_units), "rnaseq_ora_gsea_index.sh")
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
            rule_logger.info(f"RNAseq ORA/GSEA unit discovery finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule rnaseq_ora_gsea_go_kegg:
    """GO/KEGG enrichment for one RNAseq DEG table (up and down split)."""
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
        logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_go_kegg.log"
    benchmark: logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_go_kegg.benchmark.tsv"
    threads: rule_res("rnaseq_ora_gsea_go_kegg").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_go_kegg").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_go_kegg")
    params:
        rscript=config.get("Procedure", {}).get("Rscript") or "Rscript",
        go_kegg_script=ROOT_DIR + "/modules/function/bin/go-kegg.r",
        species=lambda wildcards: (config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("species", "") or ""),
        lfc_cut=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("lfc_cut", 1),
        p_cut=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("p_cut", 0.05),
        top=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("top", 10),
        formats=go_formats,
        dpi=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("dpi", 300),
        gsets=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("gsets") or [],
        gsets_mode=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("go_kegg", {}).get("gsets_mode") or "override",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_go_kegg", log_file=log_path)
        unit = f"{wildcards.genome}/{wildcards.contrast}"
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start GO/KEGG enrichment for {unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.go_up))
            os.makedirs(unit_outdir, exist_ok=True)
            if not params.species:
                raise ValueError(
                    f"Params.function.{wildcards.genome}.rnaseq_ora_gsea."
                    f"go_kegg.species is empty; set it in the config JSON")
            cmd = [
                params.rscript, params.go_kegg_script,
                "-i", input.deg,
                "-o", unit_outdir,
                "-s", params.species,
                "--gene-col", "gene_name",
                "--value-col", "log2FoldChange",
                "--p-col", "padj",
                "--lfc-cut", str(params.lfc_cut),
                "--p-cut", str(params.p_cut),
                "--top", str(params.top),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            for gset in params.gsets:
                cmd += ["--gsets", str(gset)]
            cmd += ["--gsets-mode", str(params.gsets_mode)]
            script = receipt_script(
                f"rnaseq_ora_gsea_go_kegg_{wildcards.genome}_"
                f"{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"rnaseq_ora_gsea_go_kegg_{wildcards.genome}_"
                    f"{wildcards.contrast}.sh"))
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
            rule_logger.error(f"Error occurred during GO/KEGG enrichment for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during GO/KEGG enrichment for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"GO/KEGG enrichment for {unit} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule rnaseq_ora_gsea_gsea:
    """Preranked GSEA (fgsea) for one RNAseq DEG table over the GO/KEGG
    universe of the unit's go-kegg.r tables (data-driven gene sets; ORA
    statistics annotated onto gsea.csv)."""
    input:
        unpack(gsea_inputs)
    output:
        gsea_csv=gsea_unit_dir + "/gsea.csv",
        gsea_rnk=gsea_unit_dir + "/gsea.rnk",
        gsea_plot=[gsea_unit_dir + "/gsea." + fmt for fmt in gsea_formats],
    log:
        logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_gsea.log"
    benchmark: logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_gsea.benchmark.tsv"
    threads: rule_res("rnaseq_ora_gsea_gsea").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_gsea").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_gsea")
    params:
        rscript=config.get("Procedure", {}).get("Rscript") or "Rscript",
        gsea_script=ROOT_DIR + "/modules/function/bin/gsea.r",
        gene_col="gene_name",
        value_col=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("value_col", "stat") or "stat",
        min_size=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("min_size", 15),
        max_size=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("max_size", 500),
        formats=gsea_formats,
        dpi=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_gsea", log_file=log_path)
        unit = f"{wildcards.genome}/{wildcards.contrast}"
        start_ts = time.time()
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
                "--ora-up", input.ora_go_up,
                "--ora-up", input.ora_kegg_up,
                "--ora-up", input.ora_gset_up,
                "--ora-down", input.ora_go_down,
                "--ora-down", input.ora_kegg_down,
                "--ora-down", input.ora_gset_down,
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"rnaseq_ora_gsea_gsea_{wildcards.genome}_"
                f"{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"rnaseq_ora_gsea_gsea_{wildcards.genome}_"
                    f"{wildcards.contrast}.sh"))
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
    units_file = (checkpoints.rnaseq_ora_gsea_index
                  .get(**wildcards).output.units)
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    tables, gmts = [], []
    for u in lines:
        base = go_root + f"/{u}"
        tables += [f"{base}/{n}" for n in
                   ("go_up.csv", "go_down.csv", "kegg_up.csv",
                    "kegg_down.csv", "gset_up.csv", "gset_down.csv")]
        gmts.append(f"{base}/go_kegg_sets.gmt")
    return {"units": units_file, "tables": tables, "gmts": gmts}


checkpoint rnaseq_ora_gsea_sig_sets:
    """Roster the significant GO/KEGG sets per unit (data-driven).

    Without a cell-type dimension one roster row IS one significant
    (genome, contrast, set) pair: set_focus products are scheduled for
    exactly these pairs and chain discovery unions the per-contrast sets."""
    input:
        unpack(sig_sets_inputs)
    output:
        sig_sets = go_root + "/sig_sets.tsv"
    log:
        logdir + "/rnaseq_ora_gsea/rnaseq_ora_gsea_sig_sets.log"
    threads: rule_res("rnaseq_ora_gsea_sig_sets").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_sig_sets").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_sig_sets")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_rnaseq_sig_sets.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_sig_sets",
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
                f"rnaseq_ora_gsea_sig_sets_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_tsv), "rnaseq_ora_gsea_sig_sets.sh")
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


rule rnaseq_ora_gsea_set_focus:
    """ORA vs GSEA focus tables for one unit x one rostered gene set.

    Figures live in rnaseq_ora_gsea_set_focus_fig (significant pairs
    only); this table pass feeds the chain statistics."""
    input:
        unpack(set_focus_inputs)
    output:
        ora=go_unit_dir + "/set_focus/{set}/ora.tsv",
        es_tsv=go_unit_dir + "/set_focus/{set}/data_es_curve.tsv",
        members_tsv=go_unit_dir + "/set_focus/{set}/data_ranked_set_members.tsv",
    log:
        logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_set_focus_{set}.log"
    benchmark: logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_set_focus_{set}.benchmark.tsv"
    threads: rule_res("rnaseq_ora_gsea_set_focus").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_set_focus").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_set_focus")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/ora_vs_gsea.py",
        gene_col="gene_name",
        value_col=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("value_col", "stat") or "stat",
        legend=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("legend") or "Gene-set",
        set_name=lambda wildcards: wildcards.set,
        figures=focus_figures,
        formats=focus_formats,
        dpi=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_set_focus", log_file=log_path)
        unit = f"{wildcards.genome}/{wildcards.contrast}"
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
                "--logfc-col", "log2FoldChange",
                "--stat-col", "stat",
                "--p-col", "pvalue",
                "--padj-col", "padj",
                "--legend-prefix", params.legend,
                "-o", unit_outdir,
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-F", "none"]
            script = receipt_script(
                f"rnaseq_ora_gsea_set_focus_{wildcards.genome}_"
                f"{wildcards.contrast}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"rnaseq_ora_gsea_set_focus_{wildcards.genome}_"
                    f"{wildcards.contrast}_{wildcards.set}.sh"))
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
            rule_logger.info(f"ORA vs GSEA focus analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule rnaseq_ora_gsea_set_focus_fig:
    """Focus figures of one unit x one significant roster pair.

    Scheduled only for (unit x set) pairs the roster marks significant in
    that unit (不显著不出图).  The engine renders figures only
    (--skip-tables); the table pass owns ora.tsv / data tables."""
    input:
        unpack(set_focus_inputs),
        ora_tsv=go_unit_dir + "/set_focus/{set}/ora.tsv",
        es_tsv=go_unit_dir + "/set_focus/{set}/data_es_curve.tsv",
        members_tsv=go_unit_dir + "/set_focus/{set}/data_ranked_set_members.tsv",
    output:
        plots=[go_unit_dir + "/set_focus/{set}/" + fig + "." + fmt for fig in focus_figures for fmt in focus_formats],
    log:
        logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_set_focus_fig_{set}.log"
    benchmark: logdir + "/rnaseq_ora_gsea/{genome}/{contrast}/rnaseq_ora_gsea_set_focus_fig_{set}.benchmark.tsv"
    threads: rule_res("rnaseq_ora_gsea_set_focus_fig").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_set_focus_fig").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_set_focus_fig")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/ora_vs_gsea.py",
        gene_col="gene_name",
        value_col=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("value_col", "stat") or "stat",
        legend=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("legend") or "Gene-set",
        set_name=lambda wildcards: wildcards.set,
        figures=focus_figures,
        formats=focus_formats,
        dpi=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_set_focus_fig",
                                   log_file=log_path)
        unit = f"{wildcards.genome}/{wildcards.contrast}"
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
                "--logfc-col", "log2FoldChange",
                "--stat-col", "stat",
                "--p-col", "pvalue",
                "--padj-col", "padj",
                "--legend-prefix", params.legend,
                "-o", unit_outdir,
                "--dpi", str(params.dpi),
                "--skip-tables",
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-F"] + [str(fig) for fig in params.figures]
            script = receipt_script(
                f"rnaseq_ora_gsea_set_focus_fig_{wildcards.genome}_"
                f"{wildcards.contrast}_{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"rnaseq_ora_gsea_set_focus_fig_{wildcards.genome}_"
                    f"{wildcards.contrast}_{wildcards.set}.sh"))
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
                f"Error occurred during ORA vs GSEA focus figures for {unit} "
                f"set {wildcards.set}: {e}")
            raise RuntimeError(
                f"Error occurred during ORA vs GSEA focus figures for {unit} "
                f"set {wildcards.set}: {e}, you can check the log file "
                f"{log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ORA vs GSEA focus figures finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


def chain_index_inputs(wildcards):
    """units.txt plus the significant-set roster (chain discovery)."""
    return {
        "units": (checkpoints.rnaseq_ora_gsea_index
                  .get(**wildcards).output.units),
        "sig_sets": (checkpoints.rnaseq_ora_gsea_sig_sets
                     .get(**wildcards).output.sig_sets),
    }


checkpoint rnaseq_ora_gsea_set_locus_chain_index:
    """Discover configured comparison chains (>= 2 consecutive contrasts)."""
    input:
        unpack(chain_index_inputs)
    output:
        chains = go_root + "/set_locus_chains_raw.tsv"
    log:
        logdir + "/rnaseq_ora_gsea/rnaseq_ora_gsea_set_locus_chain_index.log"
    threads: rule_res("rnaseq_ora_gsea_set_locus_chain_index").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_set_locus_chain_index").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_set_locus_chain_index")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_rnaseq_chains.py",
        comparisons=json.dumps(comparisons),
        chains=json.dumps(chains_map()),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "rnaseq_ora_gsea_set_locus_chain_index", log_file=log_path)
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
                "--comparisons", str(params.comparisons),
                "--chains", str(params.chains),
                "--out", out_chains,
            ]
            script = receipt_script(
                f"rnaseq_ora_gsea_set_locus_chain_index_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_chains),
                "rnaseq_ora_gsea_set_locus_chain_index.sh")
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
            rule_logger.info(f"set_locus chain discovery finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


def set_locus_policy_inputs(wildcards):
    """Stats files of the raw chain rows' units.  Per unit: the six
    go-kegg.r ORA tables plus GSEA gsea.csv.  Per-set set_focus ora.tsv
    files exist only for ORA-significant units (不显著不出表) and are never
    policy inputs -- the six tables carry every unit's statistics."""
    rows_file = (checkpoints.rnaseq_ora_gsea_set_locus_chain_index
                 .get(**wildcards).output.chains)
    stat_oras, stat_gseas, stat_gmts = [], [], []
    seen = set()
    with open(rows_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            genome, _chain, _set_name, contrasts = row[:4]
            for contrast in contrasts.split(","):
                key = (genome, contrast)
                if key in seen:
                    continue
                seen.add(key)
                unit_dir = go_root + f"/{genome}/{contrast}"
                stat_gseas.append(unit_dir + "/GSEA/gsea.csv")
                stat_gmts.append(unit_dir + "/go_kegg_sets.gmt")
                stat_oras += [unit_dir + f"/{stem}.csv" for stem in
                              ("go_up", "go_down", "kegg_up", "kegg_down",
                               "gset_up", "gset_down")]
    return {"rows": rows_file, "stat_oras": stat_oras,
            "stat_gseas": stat_gseas, "stat_gmts": stat_gmts}


checkpoint rnaseq_ora_gsea_set_locus_policy:
    """Annotate chain rows with figure selection from real statistics.

    Output policy: only ORA-significant sets (every contrast padj < 0.05);
    figure = set_locus for chains >= 3 contrasts or GSEA significant in
    every contrast, concordance otherwise."""
    input:
        unpack(set_locus_policy_inputs)
    output:
        chains = go_root + "/set_locus_chains.tsv",
        stats = go_root + "/set_locus_stats_manifest.tsv"
    log:
        logdir + "/rnaseq_ora_gsea/rnaseq_ora_gsea_set_locus_policy.log"
    threads: rule_res("rnaseq_ora_gsea_set_locus_policy").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_set_locus_policy").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_set_locus_policy")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/discover_rnaseq_chains.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "rnaseq_ora_gsea_set_locus_policy", log_file=log_path)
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
                f"rnaseq_ora_gsea_set_locus_policy_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(out_chains),
                "rnaseq_ora_gsea_set_locus_policy.sh")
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
            rule_logger.info(f"set_locus chain policy annotation finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule rnaseq_ora_gsea_set_locus:
    """Set-locus figure for one chain x set.

    One rule serves both methods the discovery policy may assign in
    chains.tsv: {stem}=set_locus_chain (stacked set-locus panels; policy
    reason "chain >= 3 contrasts" or "GSEA significant in every contrast")
    and {stem}=set_locus_concordance (single coordinate system A x B
    log2FC, ORA significant but GSEA not). The policy decides the stem,
    the engine renders accordingly (--figures set_locus|concordance)."""
    input:
        unpack(lambda wildcards: set_locus_chain_units(
            wildcards,
            "set_locus" if wildcards.stem == "set_locus_chain"
            else "concordance"))
    output:
        plots=[go_root + "/{genome}/set_locus_chain/{chain}/{set}/{stem}." + fmt for fmt in focus_formats],
    log:
        logdir + "/rnaseq_ora_gsea/{genome}/{chain}/rnaseq_ora_gsea_set_locus_{stem}_{set}.log"
    benchmark: logdir + "/rnaseq_ora_gsea/{genome}/{chain}/rnaseq_ora_gsea_set_locus_{stem}_{set}.benchmark.tsv"
    threads: rule_res("rnaseq_ora_gsea_set_locus").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_set_locus").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_set_locus")
    params:
        set_name=lambda wildcards: wildcards.set,
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/set_locus_chain.py",
        legend=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("legend") or "Gene-set",
        value_col=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("gsea", {}).get("value_col", "stat") or "stat",
        max_labels=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("chain_max_labels", 14),
        formats=focus_formats,
        dpi=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
        figure=lambda wildcards: ("set_locus" if wildcards.stem == "set_locus_chain"
                                  else "concordance"),
        chain_json=lambda wildcards: chain_labels_json(wildcards),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "rnaseq_ora_gsea_set_locus", log_file=log_path)
        unit = (f"{wildcards.genome}/{wildcards.chain}"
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
                "--chain-json", str(params.chain_json),
                "--comparison", wildcards.chain,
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
                "--gene-col", "gene_name",
                "--logfc-col", "log2FoldChange",
                "--padj-col", "padj",
                "--value-col", str(params.value_col),
                "--max-labels", str(params.max_labels),
                "-o", out_base,
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            script = receipt_script(
                f"rnaseq_ora_gsea_set_locus_{wildcards.stem}_"
                f"{wildcards.genome}_{wildcards.chain}_"
                f"{wildcards.set}_{current_time}.sh")
            plain_script = os.path.join(
                unit_outdir,
                receipt_basename(
                    f"rnaseq_ora_gsea_set_locus_{wildcards.stem}_"
                    f"{wildcards.genome}_{wildcards.chain}_"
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
            rule_logger.info(f"set_locus figure finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule rnaseq_ora_gsea_set_locus_overview:
    """Chain response-pattern overview of one chain across gene sets.

    NES trajectory slope panel + ORA padj matrix (nes_slope_matrix) over
    the discovery policy's selected rows of the chain (rows = gene sets;
    bulk RNAseq has no cell-type dimension), plus summary.tsv with the
    plotted statistics. Legend entries render only categories present."""
    input:
        unpack(set_locus_overview_inputs)
    output:
        plots=[go_root + "/{genome}/set_locus_chain/{chain}/_overview/nes_slope_matrix." + fmt
               for fmt in focus_formats],
        summary=go_root + "/{genome}/set_locus_chain/{chain}/_overview/summary.tsv",
    log:
        logdir + "/rnaseq_ora_gsea/{genome}/{chain}/rnaseq_ora_gsea_set_locus_overview.log"
    benchmark: logdir + "/rnaseq_ora_gsea/{genome}/{chain}/rnaseq_ora_gsea_set_locus_overview.benchmark.tsv"
    threads: rule_res("rnaseq_ora_gsea_set_locus_overview").get("threads", 1)
    resources:
        mem_mb=rule_res("rnaseq_ora_gsea_set_locus_overview").get("mem_mb", 8000),
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_set_locus_overview")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/function/bin/rnaseq_chain_overview.py",
        comparisons=lambda wildcards: json.dumps(comparisons.get(wildcards.genome, {})),
        formats=focus_formats,
        dpi=lambda wildcards: config.get("Params", {}).get("function", {}).get(wildcards.genome, {}).get("rnaseq_ora_gsea", {}).get("set_focus", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(
            "rnaseq_ora_gsea_set_locus_overview", log_file=log_path)
        unit = f"{wildcards.genome}/{wildcards.chain}"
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
                "--genome", wildcards.genome,
                "--chain", wildcards.chain,
                "--chains", str(input.chains),
                "--stat-manifest", str(input.manifest),
                "--comparisons", str(params.comparisons),
                "--outdir", out_dir,
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            script = receipt_script(
                f"rnaseq_ora_gsea_set_locus_overview_"
                f"{wildcards.genome}_{wildcards.chain}_{current_time}.sh")
            plain_script = os.path.join(
                out_dir,
                receipt_basename(
                    f"rnaseq_ora_gsea_set_locus_overview_"
                    f"{wildcards.genome}_{wildcards.chain}.sh"))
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
                f"Error occurred during set_locus pattern overview for {unit}: {e}")
            raise RuntimeError(
                f"Error occurred during set_locus pattern overview for {unit}: "
                f"{e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"set_locus pattern overview finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


def go_kegg_targets(wildcards):
    """go_up.csv, the GO/KEGG set GMT and both back-to-back figures of every
    discovered unit (resolved after the checkpoint; all go_kegg formats)."""
    units_file = checkpoints.rnaseq_ora_gsea_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return ([go_root + f"/{u}/go_up.csv" for u in lines]
            + [go_root + f"/{u}/go_kegg_sets.gmt" for u in lines]
            + [go_root + f"/{u}/{stem}.{fmt}"
               for u in lines
               for stem in ("go_back_to_back", "kegg_back_to_back")
               for fmt in go_formats])


def gsea_targets(wildcards):
    """gsea.csv plus the waterfall figures of every discovered unit
    (all gsea formats; gene sets are data-driven)."""
    units_file = checkpoints.rnaseq_ora_gsea_index.get(**wildcards).output.units
    with open(units_file) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    return [go_root + f"/{u}/{name}"
            for u in lines
            for name in (["GSEA/gsea.csv"]
                         + [f"GSEA/gsea.{fmt}" for fmt in gsea_formats])]


def set_focus_targets(wildcards):
    """Focus figures of every significant unit x set x figure x format
    (roster gate; 不显著不出图)."""
    units_file = checkpoints.rnaseq_ora_gsea_index.get(**wildcards).output.units
    sig_file = (checkpoints.rnaseq_ora_gsea_sig_sets
                .get(**wildcards).output.sig_sets)
    pairs = roster_sig_pairs(sig_file)
    targets = []
    with open(units_file) as fh:
        for ln in fh:
            unit = ln.strip()
            if not unit:
                continue
            for token in pairs.get(tuple(unit.split("/")), []):
                targets += [go_root + f"/{unit}/set_focus/"
                            f"{token}/{fig}.{fmt}"
                            for fig in focus_figures
                            for fmt in focus_formats]
    return targets


def set_locus_chain_targets(wildcards):
    """Chain figure of every selected chain row (empty = unconfigured)."""
    chains_file = (checkpoints.rnaseq_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    with open(chains_file) as fh:
        fh.readline()
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    stem_by_figure = {"set_locus": "set_locus_chain",
                      "concordance": "set_locus_concordance"}
    return [go_root + f"/{r[0]}/set_locus_chain/{path_set(r[1])}/"
            f"{path_set(r[2])}/{stem_by_figure[r[4]]}.{fmt}"
            for r in rows if r[4] in stem_by_figure
            for fmt in focus_formats]


def set_locus_overview_targets(wildcards):
    """Pattern-overview figures of every chain whose selected rows cover
    >= 2 gene sets.

    A single selected gene set carries no cross-set pattern story, so
    chains below two sets get no target at all -- neither nes_slope_matrix
    nor summary.tsv (the chains.tsv rows keep the record, no marker files)."""
    chains_file = (checkpoints.rnaseq_ora_gsea_set_locus_policy
                   .get(**wildcards).output.chains)
    sets = {}
    with open(chains_file) as fh:
        fh.readline()
        for ln in fh:
            if not ln.strip():
                continue
            row = ln.rstrip("\n").split("\t")
            if row[4] in ("set_locus", "concordance"):
                key = (row[0], path_set(row[1]))
                sets.setdefault(key, set()).add(row[2])
    return [go_root + f"/{g}/set_locus_chain/{c}/_overview/"
            f"nes_slope_matrix.{fmt}"
            for (g, c) in sorted(k for k, ss in sets.items() if len(ss) >= 2)
            for fmt in focus_formats]


rule rnaseq_ora_gsea_done:
    """Write the sentinel node.py registers once every unit finished."""
    input:
        go_kegg_targets,
        gsea_targets,
        set_focus_targets,
        set_locus_chain_targets,
        set_locus_overview_targets
    output:
        done = go_root + "/enrichment.done"
    log:
        logdir + "/rnaseq_ora_gsea/rnaseq_ora_gsea_done.log"
    conda:
        "../function.yaml"
    container:
        sif("../function.yaml", "rnaseq_ora_gsea_done")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("rnaseq_ora_gsea_done", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start rnaseq_ora_gsea_done at {current_time}")
            with open(str(output.done), "w") as fh:
                fh.write(current_time + "\n")
            rule_logger.info(f"RNAseq ORA/GSEA enrichment completed at {current_time}")

        except Exception as e:
            rule_logger.error(f"Error occurred during rnaseq_ora_gsea_done: {e}\n")
            raise RuntimeError(f"Error occurred during rnaseq_ora_gsea_done: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"rnaseq_ora_gsea_done finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule rnaseq_ora_gsea_result:
    """Panel rule: every discovered unit's enrichment products plus the sentinel."""
    input:
        units=go_kegg_targets,
        gsea=gsea_targets,
        focus=set_focus_targets,
        chains=set_locus_chain_targets,
        overview=set_locus_overview_targets,
        done=go_root + "/enrichment.done"
