include: "../common/common.smk"


outdir = config.get("outdir") or "aging_remodel_analysis"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
_inputs = config.get("inputs", {}).get("aging_remodel", {})
_contacts = _inputs.get("contacts") or {}
_contacts_100k = _inputs.get("contacts_100k") or {}
_formats_te = config.get("Params", {}).get("aging_remodel", {}).get(
    "aging_remodel_te", {}).get("formats") or ["png"]
if isinstance(_formats_te, str):
    _formats_te = [_formats_te]
_formats_compartment = config.get("Params", {}).get(
    "aging_remodel", {}).get("aging_remodel_compartment", {}).get(
    "formats") or ["png"]
if isinstance(_formats_compartment, str):
    _formats_compartment = [_formats_compartment]


def _aging_remodel_te_inputs(wildcards):
    """Required TE methylation long table."""
    return {
        "table": _require(
            config.get("Params", {}).get("aging_remodel", {}).get("te_table"),
            "Params.aging_remodel.te_table",
            tool="aging_remodel"),
    }


rule aging_remodel_te:
    """TE demethylation typing + cluster drift (Zeng et al. 2026)."""
    input:
        unpack(_aging_remodel_te_inputs),
    output:
        clusters = outdir + "/te_clusters.tsv",
        drift = outdir + "/te_cluster_drift.tsv",
        plots = [outdir + "/te_demeth_heatmap." + fmt
                 for fmt in _formats_te],
    log:
        logdir + "/aging_remodel_te.log"
    threads: rule_res("aging_remodel").get("threads", 4)
    benchmark: logdir + "/aging_remodel_te.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "aging_remodel", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "aging_remodel.yaml"
    container:
        sif("aging_remodel.yaml", "aging_remodel_te")
    params:
        script = ROOT_DIR + "/modules/aging_remodel/bin/te_demeth.py",
        ages = config.get("Params", {}).get("aging_remodel", {}).get("ages"),
        formats = _formats_te,
        p = config.get("Params", {}).get("aging_remodel", {}).get(
            "aging_remodel_te", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("aging_remodel_te", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start TE demethylation analysis at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"aging_remodel_te_{current_time}.sh")
            plain_script = os.path.join(outdir, "aging_remodel_te.sh")
            cmd = [
                "python", params.script,
                "-t", str(input.table),
                "-a", str(params.ages),
                "-o", outdir,
                "--meth-thresh", str(params.p.get("meth_thresh", 0.75)),
                "--n-comp", str(params.p.get("n_comp", 30)),
                "-r", str(params.p.get("resolution", 1.0)),
                "--seed", str(params.p.get("seed", 0)),
                "--dpi", str(params.p.get("dpi", 300)),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during aging_remodel_te: {e}\n")
            raise RuntimeError(f"Error occurred during aging_remodel_te: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TE demethylation analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def _aging_remodel_tad_inputs(wildcards):
    """Contacts matrices (GROUP=PATH channels collected as files)."""
    return [path for path in _contacts.values() if path]


rule aging_remodel_tad:
    """Insulation / boundary probability / age-differential boundaries."""
    input:
        contacts = _aging_remodel_tad_inputs,
    output:
        insulation = outdir + "/insulation.tsv",
        boundaries = outdir + "/boundaries.tsv",
        boundary_probability = outdir + "/boundary_probability.tsv",
        age_db = outdir + "/age_db.tsv",
        domain_counts = outdir + "/domain_counts.tsv",
    log:
        logdir + "/aging_remodel_tad.log"
    threads: rule_res("aging_remodel").get("threads", 4)
    benchmark: logdir + "/aging_remodel_tad.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "aging_remodel", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "aging_remodel.yaml"
    container:
        sif("aging_remodel.yaml", "aging_remodel_tad")
    params:
        script = ROOT_DIR + "/modules/aging_remodel/bin/tad_boundary.py",
        ages = config.get("Params", {}).get("aging_remodel", {}).get("ages"),
        contacts = _contacts,
        p = config.get("Params", {}).get("aging_remodel", {}).get(
            "aging_remodel_tad", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("aging_remodel_tad", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start TAD boundary analysis at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"aging_remodel_tad_{current_time}.sh")
            plain_script = os.path.join(outdir, "aging_remodel_tad.sh")
            cmd = [
                "python", params.script,
                "-a", str(params.ages),
                "-o", outdir,
                "-b", str(params.p.get("bin_size", 25000)),
                "-w", str(params.p.get("window", 10)),
                "--smooth", str(params.p.get("smooth", 3)),
                "--db-fdr", str(params.p.get("db_fdr", 0.001)),
                "--db-prob-diff", str(params.p.get("db_prob_diff", 0.05)),
            ]
            for group, path in params.contacts.items():
                cmd += ["--contacts", f"{group}={path}"]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during aging_remodel_tad: {e}\n")
            raise RuntimeError(f"Error occurred during aging_remodel_tad: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TAD boundary analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def _aging_remodel_compartment_inputs(wildcards):
    """100 kb contacts channels + optional GC/CpG track."""
    files = {"contacts": [path for path in _contacts_100k.values() if path]}
    gc_track = config.get("Params", {}).get(
        "aging_remodel", {}).get("gc_track")
    if gc_track:
        files["gc"] = gc_track
    return files


rule aging_remodel_compartment:
    """Compartment PC1 per group + age delta."""
    input:
        unpack(_aging_remodel_compartment_inputs),
    output:
        scores = outdir + "/compartment_scores.tsv",
        delta = outdir + "/compartment_delta.tsv",
        plots = [outdir + "/compartment_pc1." + fmt
                 for fmt in _formats_compartment],
    log:
        logdir + "/aging_remodel_compartment.log"
    threads: rule_res("aging_remodel").get("threads", 4)
    benchmark: logdir + "/aging_remodel_compartment.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "aging_remodel", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "aging_remodel.yaml"
    container:
        sif("aging_remodel.yaml", "aging_remodel_compartment")
    params:
        script = ROOT_DIR + "/modules/aging_remodel/bin/compartment.py",
        ages = config.get("Params", {}).get("aging_remodel", {}).get("ages"),
        contacts = _contacts_100k,
        formats = _formats_compartment,
        p = config.get("Params", {}).get("aging_remodel", {}).get(
            "aging_remodel_compartment", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("aging_remodel_compartment", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start compartment analysis at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"aging_remodel_compartment_{current_time}.sh")
            plain_script = os.path.join(outdir, "aging_remodel_compartment.sh")
            cmd = [
                "python", params.script,
                "-a", str(params.ages),
                "-o", outdir,
                "-b", str(params.p.get("bin_size", 100000)),
                "--min-contacts", str(params.p.get("min_contacts", 5)),
                "--dpi", str(params.p.get("dpi", 300)),
            ]
            for group, path in params.contacts.items():
                cmd += ["--contacts", f"{group}={path}"]
            if getattr(input, "gc", None):
                cmd += ["--gc", str(input.gc)]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during aging_remodel_compartment: {e}\n")
            raise RuntimeError(f"Error occurred during aging_remodel_compartment: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"compartment analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule aging_remodel_result:
    input:
        clusters = outdir + "/te_clusters.tsv",
        drift = outdir + "/te_cluster_drift.tsv",
        insulation = outdir + "/insulation.tsv",
        boundaries = outdir + "/boundaries.tsv",
        boundary_probability = outdir + "/boundary_probability.tsv",
        age_db = outdir + "/age_db.tsv",
        domain_counts = outdir + "/domain_counts.tsv",
        scores = outdir + "/compartment_scores.tsv",
        delta = outdir + "/compartment_delta.tsv",
