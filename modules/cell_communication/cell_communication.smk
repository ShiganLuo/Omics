include: "../common/common.smk"
import csv  # noqa: E402  (common.smk 未导入而本模块需要的包)
import json  # noqa: E402

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

formats = config.get("Params", {}).get("cell_communication", {}).get("formats") or ["png"]
prerequisites = config.get("prerequisites") or []

cc_root = outdir + "/function/cell_communication/{tissue}/{counter}"
cc_cmp = cc_root + "/{comparison}"
cc_done = outdir + "/function/cell_communication/cell_communication.done"
lr_dir = cc_root + "/lr"

wildcard_constraints:
    counter="[^/]+",
    tissue="[^/]+",
    sample_id="[^/]+",
    comparison="[^/]+",
    contrast="[^/]+",


def cc_rows(path):
    with open(path) as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")]


def cc_index_samples(wildcards):
    return checkpoints.cell_communication_index.get(**wildcards).output.samples


def cc_index_contrasts(wildcards):
    return checkpoints.cell_communication_index.get(**wildcards).output.contrasts


def cc_in_scope(row):
    """Drop checkpoint rows outside the configured scope lists.

    Reads tissues/counters/comparisons with full nested config paths at
    each read site; an empty list disables filtering for that key, and the
    comparisons key only applies to rows that carry a 'comparison' field.
    """
    tissues = config.get("Params", {}).get("cell_communication", {}).get("tissues") or []
    counters = config.get("Params", {}).get("cell_communication", {}).get("counters") or []
    comparisons = config.get("Params", {}).get("cell_communication", {}).get("comparisons") or []
    if tissues and row.get("tissue") not in tissues:
        return False
    if counters and row.get("counter") not in counters:
        return False
    if comparisons and "comparison" in row and row.get("comparison") not in comparisons:
        return False
    return True


def liana_inputs(wildcards):
    h5ad_suffix = config.get("Params", {}).get("cell_communication", {}).get("h5ad_suffix") or "auto"
    return {
        "h5ad": (indir + f"/{wildcards.tissue}"
                 f"/{wildcards.tissue}_{wildcards.counter}_{h5ad_suffix}.h5ad"),
        "resource": _require(config.get("Params", {}).get("cell_communication", {}).get("lr_resource") or "",
                             "Params.cell_communication.lr_resource",
                             "cell_communication"),
    }


def liana_targets(wildcards):
    rows = cc_rows(cc_index_samples(wildcards))
    return [
        (lr_dir.format(tissue=r["tissue"], counter=r["counter"])
         + f"/liana_{r['sample_id']}.tsv")
        for r in rows if cc_in_scope(r)]


def diff_inputs(wildcards):
    """Per-sample LR tables of this contrast + the unit index."""
    rows = cc_rows(cc_index_contrasts(wildcards))
    row = [r for r in rows
           if r["contrast_token"] == wildcards.contrast
           and r["counter"] == wildcards.counter
           and r["tissue"] == wildcards.tissue
           and cc_in_scope(r)]
    if len(row) != 1:
        raise ValueError(
            f"cell_communication_diff: contrasts.tsv rows for "
            f"{wildcards.contrast!r} = {len(row)}, expected 1")
    row = row[0]
    samples = (row["control_samples"].split(",")
               + row["experimental_samples"].split(","))
    return {
        "lrs": [f"{lr_dir.format(tissue=wildcards.tissue, counter=wildcards.counter)}/liana_{s}.tsv"
                for s in samples],
        "contrasts": cc_index_contrasts(wildcards),
        "resource": _require(config.get("Params", {}).get("cell_communication", {}).get("lr_resource") or "",
                             "Params.cell_communication.lr_resource",
                             "cell_communication"),
    }


def diff_targets(wildcards):
    rows = cc_rows(cc_index_contrasts(wildcards))
    return [
        (outdir + f"/function/cell_communication/{r['tissue']}/{r['counter']}"
         f"/{r['comparison']}/lr_diff_{r['contrast_token']}.tsv")
        for r in rows if cc_in_scope(r)]


def chain_inputs(wildcards):
    rows = [r for r in cc_rows(cc_index_contrasts(wildcards))
            if r["comparison"] == wildcards.comparison
            and r["counter"] == wildcards.counter
            and r["tissue"] == wildcards.tissue
            and cc_in_scope(r)]
    if not rows:
        raise ValueError(
            f"cell_communication_chain: no contrast rows for "
            f"{wildcards.comparison!r}")
    base = (outdir + f"/function/cell_communication/{wildcards.tissue}"
            f"/{wildcards.counter}/{wildcards.comparison}")
    return {
        "diffs": [f"{base}/lr_diff_{r['contrast_token']}.tsv" for r in rows],
        "contrasts": cc_index_contrasts(wildcards),
        "resource": _require(config.get("Params", {}).get("cell_communication", {}).get("lr_resource") or "",
                             "Params.cell_communication.lr_resource",
                             "cell_communication"),
    }


def chain_targets(wildcards):
    targets = []
    seen = []
    for r in cc_rows(cc_index_contrasts(wildcards)):
        if not cc_in_scope(r):
            continue
        key = (r["counter"], r["tissue"], r["comparison"])
        if key in seen:
            continue
        seen.append(key)
        counter, tissue, comparison = key
        base = (outdir + f"/function/cell_communication/{tissue}/{counter}"
                f"/{comparison}")
        targets.append(base + "/lr_chain.tsv")
        targets.append(base + "/sender_receiver_score.tsv")
        targets.append(base + "/README.md")
        for fmt in formats:
            targets.append(base + f"/sender_receiver_diff_dot.{fmt}")
            targets.append(base + f"/lr_top_edges_dumbbell.{fmt}")
    return targets


def judge_inputs(wildcards):
    base = (outdir + f"/function/cell_communication/{wildcards.tissue}"
            f"/{wildcards.counter}/{wildcards.comparison}")
    summaries = config.get("Params", {}).get("cell_communication", {}).get("judge", {}).get("summaries") or {}
    return {
        "chain": base + "/lr_chain.tsv",
        "summaries": [str(v) for v in summaries.values()],
    }


def judge_targets(wildcards):
    if not config.get("Params", {}).get("cell_communication", {}).get("judge", {}).get("enabled"):
        return []
    targets = []
    for r in cc_rows(cc_index_contrasts(wildcards)):
        if not cc_in_scope(r):
            continue
        base = (outdir + f"/function/cell_communication/{r['tissue']}"
                f"/{r['counter']}/{r['comparison']}")
        targets.append(base + "/judge_table.tsv")
        targets.append(base + "/judge_table.md")
    return targets


def all_targets(wildcards):
    if not config.get("Params", {}).get("cell_communication", {}).get("enabled", False):
        return []
    targets = liana_targets(wildcards) + diff_targets(wildcards)
    targets += chain_targets(wildcards) + judge_targets(wildcards)
    return targets


checkpoint cell_communication_index:
    """Discover sample/contrast units from compare_design.json (after prereqs)."""
    input:
        prerequisites
    output:
        samples = outdir + "/function/cell_communication/units/samples.tsv",
        contrasts = outdir + "/function/cell_communication/units/contrasts.tsv",
    log:
        logdir + "/cell_communication/cell_communication_index.log"
    threads: rule_res("cell_communication_index").get("threads", 1)
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "cell_communication_index",
            input_size=input_size_mb(input), attempt=attempt
        ).get("mem_mb", 8000),
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/cell_communication/bin/discover_units.py",
        tissues=config.get("Params", {}).get("cell_communication", {}).get("tissues") or [],
        counters=config.get("Params", {}).get("cell_communication", {}).get("counters") or [],
        comparisons=config.get("Params", {}).get("cell_communication", {}).get("comparisons") or [],
        design_root=lambda wildcards: _require(
            config.get("Params", {}).get("cell_communication", {}).get("design_root") or "",
            "Params.cell_communication.design_root",
            "cell_communication"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cell_communication_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cell-communication unit discovery at {current_time}")
            os.makedirs(os.path.dirname(str(output.samples)), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--tissues", json.dumps(params.tissues),
                "--counters", json.dumps(params.counters),
                "--comparisons", json.dumps(params.comparisons),
                "--design-root", str(params.design_root),
                "--samples-out", str(output.samples),
                "--contrasts-out", str(output.contrasts),
            ]
            script = receipt_script(f"cell_communication_index_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(str(output.samples)),
                "cell_communication_index.sh")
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
            rule_logger.info(f"cell-communication unit discovery finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")

rule cell_communication_liana:
    """Per-sample ligand-receptor consensus inference (LIANA rank_aggregate)."""
    input:
        unpack(liana_inputs)
    output:
        lr=cc_root + "/lr/liana_{sample_id}.tsv",
        stats=cc_root + "/lr/liana_{sample_id}.stats.tsv",
    log:
        logdir + "/cell_communication/{counter}/{tissue}/{sample_id}/cell_communication_liana.log"
    benchmark: logdir + "/cell_communication/{counter}/{tissue}/{sample_id}/cell_communication_liana.benchmark.tsv"
    threads: rule_res("cell_communication_liana").get("threads", 1)
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "cell_communication_liana",
            input_size=input_size_named(input, "h5ad"), attempt=attempt
        ).get("mem_mb", 32000),
    conda:
        "cell_communication.yaml"
    container:
        sif("cell_communication.yaml", "cell_communication_liana")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/cell_communication/bin/liana_run.py",
        cell_type_key=config.get("Params", {}).get("cell_communication", {}).get("cell_type_key") or "cell_type",
        sample_key=config.get("Params", {}).get("cell_communication", {}).get("sample_key") or "sample_id",
        expr_prop=config.get("Params", {}).get("cell_communication", {}).get("expr_prop", 0.1),
        min_cells=config.get("Params", {}).get("cell_communication", {}).get("min_cells", 10),
        n_perms=config.get("Params", {}).get("cell_communication", {}).get("n_perms", 500),
        seed=config.get("Params", {}).get("cell_communication", {}).get("seed", 1337),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cell_communication_liana", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start LIANA inference for {wildcards.sample_id} at {current_time}")
            os.makedirs(os.path.dirname(str(output.lr)), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--h5ad", str(input.h5ad),
                "--sample-id", str(wildcards.sample_id),
                "--resource", str(input.resource),
                "--out", str(output.lr),
                "--stats-out", str(output.stats),
                "--cell-type-key", str(params.cell_type_key),
                "--sample-key", str(params.sample_key),
                "--expr-prop", str(params.expr_prop),
                "--min-cells", str(params.min_cells),
                "--n-perms", str(params.n_perms),
                "--seed", str(params.seed),
                "--threads", str(threads),
            ]
            script = receipt_script(
                f"cell_communication_liana_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(str(output.lr)),
                f"cell_communication_liana_{wildcards.sample_id}.sh")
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
            rule_logger.error(f"Error during LIANA inference: {e}")
            raise RuntimeError(
                f"Error during LIANA inference: {e}, you can check the log "
                f"file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cell_communication_liana finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule cell_communication_diff:
    """Differential LR table of one contrast (control vs experimental)."""
    input:
        unpack(diff_inputs)
    output:
        diff=cc_cmp + "/lr_diff_{contrast}.tsv",
    log:
        logdir + "/cell_communication/{counter}/{tissue}/{comparison}/{contrast}/cell_communication_diff.log"
    benchmark: logdir + "/cell_communication/{counter}/{tissue}/{comparison}/{contrast}/cell_communication_diff.benchmark.tsv"
    threads: rule_res("cell_communication_diff").get("threads", 1)
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "cell_communication_diff",
            input_size=input_size_named(input, "lrs"), attempt=attempt
        ).get("mem_mb", 8000),
    conda:
        "cell_communication.yaml"
    container:
        sif("cell_communication.yaml", "cell_communication_diff")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/cell_communication/bin/ccc_diff.py",
        lr_dir=lr_dir,
        eps=config.get("Params", {}).get("cell_communication", {}).get("eps", 0.1),
        p_cut=config.get("Params", {}).get("cell_communication", {}).get("p_cut", 0.05),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cell_communication_diff", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start differential communication for {wildcards.contrast} "
                f"at {current_time}")
            os.makedirs(os.path.dirname(str(output.diff)), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--lr-dir", str(params.lr_dir),
                "--contrasts-tsv", str(input.contrasts),
                "--contrast", str(wildcards.contrast),
                "--out", str(output.diff),
                "--resource-annotation", str(input.resource),
                "--eps", str(params.eps),
                "--p-cut", str(params.p_cut),
            ]
            script = receipt_script(
                f"cell_communication_diff_{wildcards.contrast}_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(str(output.diff)),
                f"cell_communication_diff_{wildcards.contrast}.sh")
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
            rule_logger.error(f"Error during differential communication: {e}")
            raise RuntimeError(
                f"Error during differential communication: {e}, you can check "
                f"the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cell_communication_diff finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule cell_communication_chain:
    """Chain table, sender/receiver scores, figures and README of one comparison."""
    input:
        unpack(chain_inputs)
    output:
        chain=cc_cmp + "/lr_chain.tsv",
        score=cc_cmp + "/sender_receiver_score.tsv",
        readme=cc_cmp + "/README.md",
        dots=[cc_cmp + "/sender_receiver_diff_dot." + fmt
              for fmt in formats],
        dumbbells=[cc_cmp + "/lr_top_edges_dumbbell." + fmt
                   for fmt in formats],
    log:
        logdir + "/cell_communication/{counter}/{tissue}/{comparison}/cell_communication_chain.log"
    benchmark: logdir + "/cell_communication/{counter}/{tissue}/{comparison}/cell_communication_chain.benchmark.tsv"
    threads: rule_res("cell_communication_chain").get("threads", 1)
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "cell_communication_chain",
            input_size=input_size_named(input, "diffs"), attempt=attempt
        ).get("mem_mb", 8000),
    conda:
        "cell_communication.yaml"
    container:
        sif("cell_communication.yaml", "cell_communication_chain")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/cell_communication/bin/ccc_chain.py",
        focus_cell_types=config.get("Params", {}).get("cell_communication", {}).get("focus_cell_types") or [],
        counter=lambda wildcards: wildcards.counter,
        tissue=lambda wildcards: wildcards.tissue,
        resource_name=config.get("Params", {}).get("cell_communication", {}).get("resource_name") or "custom LR resource",
        resource_url=config.get("Params", {}).get("cell_communication", {}).get("resource_url") or "",
        p_cut=config.get("Params", {}).get("cell_communication", {}).get("p_cut", 0.05),
        eps=config.get("Params", {}).get("cell_communication", {}).get("eps", 0.1),
        top_edges=config.get("Params", {}).get("cell_communication", {}).get("top_edges", 14),
        formats=formats,
        dpi=config.get("Params", {}).get("cell_communication", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cell_communication_chain", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start communication chain analysis for {wildcards.comparison} "
                f"at {current_time}")
            os.makedirs(os.path.dirname(str(output.chain)), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--diff-dir", os.path.dirname(str(output.chain)),
                "--contrasts-tsv", str(input.contrasts),
                "--comparison", str(wildcards.comparison),
                "--counter", str(wildcards.counter),
                "--tissue", str(wildcards.tissue),
                "--outdir", os.path.dirname(str(output.chain)),
                "--resource-annotation", str(input.resource),
                "--focus-cell-types", *params.focus_cell_types,
                "--resource-name", str(params.resource_name),
                "--resource-url", str(params.resource_url),
                "--p-cut", str(params.p_cut),
                "--eps", str(params.eps),
                "--top-edges", str(params.top_edges),
                "--formats", *params.formats,
                "--dpi", str(params.dpi),
            ]
            script = receipt_script(
                f"cell_communication_chain_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(str(output.chain)),
                f"cell_communication_chain_{wildcards.comparison}.sh")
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
            rule_logger.error(f"Error during chain analysis: {e}")
            raise RuntimeError(
                f"Error during chain analysis: {e}, you can check the log "
                f"file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cell_communication_chain finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule cell_communication_judge:
    """Decision table linking pathway responder profiles to communication edges."""
    input:
        unpack(judge_inputs)
    output:
        judge=cc_cmp + "/judge_table.tsv",
        doc=cc_cmp + "/judge_table.md",
    log:
        logdir + "/cell_communication/{counter}/{tissue}/{comparison}/cell_communication_judge.log"
    benchmark: logdir + "/cell_communication/{counter}/{tissue}/{comparison}/cell_communication_judge.benchmark.tsv"
    threads: rule_res("cell_communication_judge").get("threads", 1)
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res(
            "cell_communication_judge",
            input_size=input_size_named(input, "chain"), attempt=attempt
        ).get("mem_mb", 8000),
    conda:
        "cell_communication.yaml"
    container:
        sif("cell_communication.yaml", "cell_communication_judge")
    params:
        python=config.get("Procedure", {}).get("python") or "python",
        script=ROOT_DIR + "/modules/cell_communication/bin/judge_table.py",
        summaries=config.get("Params", {}).get("cell_communication", {}).get("judge", {}).get("summaries") or {},
        top_leaders=config.get("Params", {}).get("cell_communication", {}).get("judge", {}).get("top_leaders", 2),
        padj_cut=config.get("Params", {}).get("cell_communication", {}).get("judge", {}).get("padj_cut", 0.05),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cell_communication_judge", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start judge table for {wildcards.comparison} at {current_time}")
            os.makedirs(os.path.dirname(str(output.judge)), exist_ok=True)
            cmd = [
                params.python, params.script,
                "--chain-tsv", str(input.chain),
                "--out", str(output.judge),
                "--doc-out", str(output.doc),
                "--top-leaders", str(params.top_leaders),
                "--padj-cut", str(params.padj_cut),
            ]
            cmd += ["--summaries", json.dumps(params.summaries)]
            script = receipt_script(
                f"cell_communication_judge_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(
                os.path.dirname(str(output.judge)),
                f"cell_communication_judge_{wildcards.comparison}.sh")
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
            rule_logger.error(f"Error during judge table build: {e}")
            raise RuntimeError(
                f"Error during judge table build: {e}, you can check the log "
                f"file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cell_communication_judge finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule cell_communication_done:
    """Write the sentinel node.py registers once every unit finished."""
    input:
        all_targets
    output:
        done = cc_done
    log:
        logdir + "/cell_communication/cell_communication_done.log"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cell_communication_done", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cell_communication_done at {current_time}")
            with open(str(output.done), "w") as fh:
                fh.write(current_time + "\n")
            rule_logger.info(
                f"cell-communication analysis completed at {current_time}")


        except Exception as e:
            rule_logger.error(f"Error occurred during cell_communication_done: {e}\n")
            raise RuntimeError(f"Error occurred during cell_communication_done: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cell_communication_done finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule cell_communication_result:
    """Panel rule: every unit's outputs plus the sentinel."""
    input:
        units=all_targets,
        done=cc_done,
