include: "../../common/common.smk"
openms = config.get("Procedure", {}).get("openms") or "FalseDiscoveryRate"

indir = config.get("indir") or "data/psm_rescoring"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
samples = config.get("samples", [])


rule psm_fdr:
    input:
        idxml = indir + "/{sample_id}/{sample_id}_scored.idXML"
    output:
        filtered_idxml = outdir + "/{sample_id}/{sample_id}_filtered.idXML"
    log:
        logdir + "/{sample_id}/psm_fdr.log"
    benchmark: logdir + "/{sample_id}/psm_fdr.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "psm_fdr", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../openms.yaml"
    container:
        sif("../openms.yaml", "psm_fdr")
    params:
        openms = openms,
        fdr = config.get("Params", {}).get("psm_fdr_control", {}).get("psm_fdr", {}).get("fdr", 0.01),
        method = config.get("Params", {}).get("psm_fdr_control", {}).get("psm_fdr", {}).get("method", "BH")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("psm_fdr", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start PSM FDR control for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"psm_fdr_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/psm_fdr.sh")
            cmd = [
                params.openms,
                "-in", input.idxml,
                "-out", output.filtered_idxml,
                "-FDR:PSM", str(params.fdr),
                "-protein", "false",
            ]
            if str(params.method).lower() in ("bh", "qvalue"):
                pass
            elif str(params.method).lower() == "strict":
                cmd.append("-algorithm:no_qvalues")
            else:
                raise ValueError(
                    f"Params.psm_fdr_control.psm_fdr.method={params.method!r} is not "
                    "supported: use 'BH' (q-values) or 'strict'"
                )
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"rule psm_fdr was call failed,error: {e}")
            raise RuntimeError(f"rule psm_fdr was call failed,error: {e}")
        

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"PSM FDR control for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule psm_fdr_result:
    input:
        filtered_idxml = outdir + "/{sample_id}/{sample_id}_filtered.idXML"
