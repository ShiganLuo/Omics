include: "../common/common.smk"


outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
plink2 = config.get("Procedure", {}).get("plink2") or "plink2"
input_vcf = config.get("input_vcf") or outdir + "/variants/filtered/population_snps.vcf.gz"
prefix = outdir + "/analysis/plink/population_snps"


def _gwas_inputs(wildcards):
    """GWAS input files; phenotype is mandatory when this rule runs.

    Parameters
    ----------
    wildcards : snakemake.io.Wildcards
        Rule wildcards (unused; signature required by snakemake).

    Returns
    -------
    dict
        Named inputs for plink2_population_gwas (bed/bim/fam, phenotype and
        optionally covariates).

    Raises
    ------
    ValueError
        If Params.analysis.phenotype is not configured.
    """
    phenotype = config.get("Params", {}).get("analysis", {}).get("phenotype")
    if not phenotype:
        raise ValueError(
            "Params.analysis.phenotype must be set for plink2_population_gwas")
    files = {
        "bed": [prefix + ".bed", prefix + ".bim", prefix + ".fam"],
        "phenotype": phenotype,
    }
    covariates = config.get("Params", {}).get("analysis", {}).get("covariates") or []
    if covariates:
        files["covariates"] = list(covariates)
    return files


rule plink2_population_pgen:
    input:
        vcf = input_vcf,
        tbi = input_vcf + ".tbi",
    output:
        pgen = maybe_temp(prefix + ".pgen", "plink2_population"),
        pvar = maybe_temp(prefix + ".pvar", "plink2_population"),
        psam = maybe_temp(prefix + ".psam", "plink2_population"),
    log:
        logdir + "/plink2/plink2_population_pgen.log"
    threads: rule_res("plink2_population_pgen").get("threads", 1)
    benchmark: logdir + "/plink2/plink2_population_pgen.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "plink2_population_pgen", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "plink2_population.yaml"
    container:
        sif("plink2_population.yaml", "plink2_population_pgen")
    params:
        plink2 = plink2,
        prefix = prefix,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("plink2_population_pgen", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start plink2_population_pgen at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"plink2_population_pgen_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"plink2_population_pgen.sh")
            cmd = [
                params.plink2, "--vcf", str(input.vcf), "dosage=DS",
                "--make-pgen", "--out", params.prefix,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during plink2_population_pgen: {e}\n")
            raise RuntimeError(f"Error occurred during plink2_population_pgen: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"plink2_population_pgen finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule plink2_population_bed:
    input:
        pgen = prefix + ".pgen",
        pvar = prefix + ".pvar",
        psam = prefix + ".psam",
    output:
        bed = maybe_temp(prefix + ".bed", "plink2_population"),
        bim = maybe_temp(prefix + ".bim", "plink2_population"),
        fam = maybe_temp(prefix + ".fam", "plink2_population"),
    log:
        logdir + "/plink2/plink2_population_bed.log"
    threads: rule_res("plink2_population_bed").get("threads", 1)
    benchmark: logdir + "/plink2/plink2_population_bed.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "plink2_population_bed", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "plink2_population.yaml"
    container:
        sif("plink2_population.yaml", "plink2_population_bed")
    params:
        plink2 = plink2,
        prefix = prefix,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("plink2_population_bed", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start plink2_population_bed at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"plink2_population_bed_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"plink2_population_bed.sh")
            cmd = [
                params.plink2, "--pfile", params.prefix,
                "--make-bed", "--out", params.prefix,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during plink2_population_bed: {e}\n")
            raise RuntimeError(f"Error occurred during plink2_population_bed: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"plink2_population_bed finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule plink2_population_pca:
    input:
        pgen = [prefix + ".pgen", prefix + ".pvar", prefix + ".psam"],
    output:
        eigenvec = prefix + ".eigenvec",
        eigenval = prefix + ".eigenval",
    log:
        logdir + "/plink2/plink2_population_pca.log"
    threads: rule_res("plink2_population_pca").get("threads", 1)
    benchmark: logdir + "/plink2/plink2_population_pca.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "plink2_population_pca", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "plink2_population.yaml"
    container:
        sif("plink2_population.yaml", "plink2_population_pca")
    params:
        plink2 = plink2,
        prefix = prefix,
        components = config.get("Params", {}).get("analysis", {}).get("pca_components", 10),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("plink2_population_pca", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start plink2_population_pca at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"plink2_population_pca_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"plink2_population_pca.sh")
            cmd = [
                params.plink2, "--pfile", params.prefix,
                "--pca", str(params.components), "approx",
                "--out", params.prefix,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during plink2_population_pca: {e}\n")
            raise RuntimeError(f"Error occurred during plink2_population_pca: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"plink2_population_pca finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule plink2_population_gwas:
    input:
        unpack(_gwas_inputs),
    output:
        done = outdir + "/analysis/gwas/gwas.done",
    log:
        logdir + "/plink2/plink2_population_gwas.log"
    threads: rule_res("plink2_population_gwas").get("threads", 1)
    benchmark: logdir + "/plink2/plink2_population_gwas.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "plink2_population_gwas", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "plink2_population.yaml"
    container:
        sif("plink2_population.yaml", "plink2_population_gwas")
    params:
        plink2 = plink2,
        prefix = prefix,
        pheno_name = config.get("Params", {}).get("analysis", {}).get("phenotype_name"),
        covar_names = config.get("Params", {}).get("analysis", {}).get("covariate_names"),
        gwas_prefix = outdir + "/analysis/gwas/population",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("plink2_population_gwas", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start plink2_population_gwas at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"plink2_population_gwas_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"plink2_population_gwas.sh")
            cmd = [
                params.plink2, "--bfile", params.prefix,
                "--pheno", str(input.phenotype),
            ]
            if params.pheno_name:
                cmd += ["--pheno-name", params.pheno_name]
            if getattr(input, "covariates", None):
                cmd += ["--covar", str(input.covariates[0])]
            if params.covar_names:
                cmd += ["--covar-name", params.covar_names]
            cmd += ["--glm", "hide-covar", "allow-no-covars",
                    "--out", params.gwas_prefix]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
                f.write("touch " + shlex.quote(str(output.done)) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during plink2_population_gwas: {e}\n")
            raise RuntimeError(f"Error occurred during plink2_population_gwas: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"plink2_population_gwas finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule plink2_population_result:
    input:
        pgen = prefix + ".pgen",
        pvar = prefix + ".pvar",
        psam = prefix + ".psam",
        bed = prefix + ".bed",
        bim = prefix + ".bim",
        fam = prefix + ".fam",
