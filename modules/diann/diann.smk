include: "../common/common.smk"


indir = config.get("indir") or "common/2_raw2mzml"
outdir = config.get("outdir") or "common/3_diann"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
genome_cfg = config.get("genome", {})

def _require(value, key):
    if not value:
        raise ValueError(
            f"Missing file for DIA-NN: set '{key}' in the workflow config JSON, "
            f"then rerun."
        )
    return value

def _mzml_inputs(wildcards=None):
    return [f"{indir}/{s}/{s}.mzML" for s in samples]

rule diann_run:
    """DIA-NN library-free (or library) analysis over all DIA runs jointly.

    One job for the whole cohort: DIA-NN aligns runs and controls FDR across
    them, which is the recommended usage. Outputs the main report plus stats.
    """
    input:
        mzmls = _mzml_inputs,
        fasta = lambda wildcards: _require(genome_cfg.get("protein_fasta"),
                                           "genome.protein_fasta"),
    output:
        report = outdir + "/diann.report.tsv",
        stats = outdir + "/diann.report.stats.tsv",
    log:
        logdir + "/group/diann_run.log"
    threads: rule_res("diann_run").get("threads", 16)
    benchmark: logdir + "/group/diann_run.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "diann_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "diann.yaml"
    container:
        sif("diann.yaml", "diann_run")
    params:
        diann = config.get("Procedure", {}).get("diann") or "diann",
        qvalue = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("qvalue", 0.01),
        matrix_qvalue = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("matrix_qvalue", 0.01),
        mass_acc_ms1 = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("mass_acc_ms1", 20),
        mass_acc = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("mass_acc", 20),
        min_fr_mz = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("min_fr_mz", 200),
        max_fr_mz = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("max_fr_mz", 1800),
        min_pept_len = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("min_pept_len", 7),
        max_pept_len = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("max_pept_len", 30),
        fixed_mod = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("fixed_mod", "Carbamidomethyl (C),57.0215"),
        var_mods = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("var_mods", "Oxidation (M),15.9949"),
        library = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("library", None),
        gen_spec_lib = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("gen_spec_lib", True),
        predictor = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("predictor", True),
        verbose = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("verbose", True),
        extra = config.get("Params", {}).get("diann", {}).get("diann_run", {}).get("extra", ""),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("diann_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DIA-NN over {len(samples)} runs at {current_time}")
            group_outdir = outdir
            os.makedirs(group_outdir, exist_ok=True)
            script = receipt_script(f"diann_run_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(group_outdir, f"diann_run.sh")
            cmd = [
                params.diann,
                "--out", str(output.report),
                "--fasta", str(input.fasta),
                "--threads", str(threads),
                "--qvalue", str(params.qvalue),
                "--matrix-qvalue", str(params.matrix_qvalue),
                "--mass-acc-ms1", str(params.mass_acc_ms1),
                "--mass-acc", str(params.mass_acc),
                "--min-fr-mz", str(params.min_fr_mz),
                "--max-fr-mz", str(params.max_fr_mz),
                "--min-pept-len", str(params.min_pept_len),
                "--max-pept-len", str(params.max_pept_len),
                "--fixed-mod", str(params.fixed_mod),
                "--var-mods", str(params.var_mods),
            ]
            if params.library:
                cmd += ["--lib", str(params.library)]
            else:
                if params.gen_spec_lib:
                    cmd.append("--gen-spec-lib")
                if params.predictor:
                    cmd.append("--predictor")
            if params.verbose:
                cmd.append("--verbose")
            if params.extra:
                cmd += str(params.extra).split()
            cmd += [str(m) for m in input.mzmls]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during diann_run: {e}\n")
            raise RuntimeError(f"Error occurred during diann_run: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DIA-NN over {len(samples)} runs finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule diann_summary:
    """Per-run QC summary and protein matrix from the DIA-NN report."""
    input:
        report = outdir + "/diann.report.tsv",
    output:
        qc = outdir + "/diann_qc.tsv",
        matrix = outdir + "/diann_protein_matrix.tsv",
    log:
        logdir + "/group/diann_summary.log"
    threads: rule_res("diann_summary").get("threads", 1)
    benchmark: logdir + "/group/diann_summary.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "diann_summary", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "diann.yaml"
    container:
        sif("diann.yaml", "diann_summary")
    params:
        script = ROOT_DIR + "/modules/diann/bin/diann_summary.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("diann_summary", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start DIA-NN summary at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"diann_summary_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"diann_summary.sh")
            cmd = [
                "python", params.script,
                "-i", str(input.report),
                "-o", str(outdir),
                "-l", log_path,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during diann_summary: {e}\n")
            raise RuntimeError(f"Error occurred during diann_summary: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"DIA-NN summary finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule diann_result:
    input:
        report = outdir + "/diann.report.tsv",
        stats = outdir + "/diann.report.stats.tsv",
        qc = outdir + "/diann_qc.tsv",
        matrix = outdir + "/diann_protein_matrix.tsv",
