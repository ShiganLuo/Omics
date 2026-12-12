
include: "../common/common.smk"

outdir=config.get("outdir") or "output"; logdir=config.get("logdir") or "logs"; admixture=config.get("Procedure",{}).get("admixture") or "admixture"; prefix=outdir+"/analysis/plink/population_snps"; ks=config.get("Params",{}).get("analysis",{}).get("admixture_k",[2,3,4,5,6])
rule admixture_population:
 input: bed=prefix+".bed",bim=prefix+".bim",fam=prefix+".fam"
 output: q=outdir+"/analysis/structure/admixture.K{k}.Q",p=outdir+"/analysis/structure/admixture.K{k}.P"
 log: logdir+"/analysis/admixture.K{k}.log"
 conda: "admixture_population.yaml"
 container:
     sif("admixture_population.yaml", "admixture_population")
 threads: rule_res("admixture_population").get("threads", 4)
 benchmark: logdir+"/analysis/admixture.K{k}.benchmark.tsv",
 resources:
  mem_mb = lambda wildcards, input, attempt: rule_res(
   "admixture_population", input_size=input_size_mb(input),
   attempt=attempt).get("mem_mb", 8000),
 run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("admixture_population", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start admixture_population at {current_time}")
            os.makedirs(os.path.dirname(str(log)), exist_ok=True)
            os.makedirs(os.path.dirname(str(output.q)), exist_ok=True)
            script = receipt_script(f"admixture_population_{wildcards.k}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(str(output.q)), f"admixture_population_{wildcards.k}.sh")
            cmd = [params.admixture, "--seed", str(params.seed), f"-j{threads}", params.bed, str(wildcards.k)]
            with open(script, "w") as h:
                h.write("#!/bin/bash\nset -euo pipefail\n" + " ".join(str(x) for x in cmd) + "\nmv " + params.bed + "." + str(wildcards.k) + ".Q " + str(output.q) + "\nmv " + params.bed + "." + str(wildcards.k) + ".P " + str(output.p) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during admixture_population: {e}\n")
            raise RuntimeError(f"Error occurred during admixture_population: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"admixture_population finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")