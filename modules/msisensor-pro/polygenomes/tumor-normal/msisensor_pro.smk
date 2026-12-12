include: "../../../common/common.smk"

import json  # noqa: E402  (not in common.smk; results map -> engine CLI JSON)
import pandas as pd  # noqa: E402  (not in common.smk; sample table at parse time)


outdir = config["outdir"]
outdir = outdir if outdir.endswith("/") else outdir + "/"
samples = pd.read_table(f"{config['sample_path']}", index_col=0)
msisensor_pro = config["msisensor-pro"]
genome_version = config["genome_version"]
genome_reference = {config["genome_version"]: config["reference"]}
ROOT_DIR = config.get("ROOT_DIR") or "."


rule scan:
    input:
        ref = lambda wildcards: genome_reference[wildcards.genome_version],
    output:
        scan_list = outdir + "/reference/{genome_version}.msisensor.scan.list",
    log:
        outdir + "/reference/{genome_version}.msisensor.scan.log"
    threads: rule_res("scan").get("threads", 1)
    benchmark: outdir + "/reference/{genome_version}.msisensor.scan.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "scan", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "scan")
    params:
        msisensor_pro = msisensor_pro,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("scan", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start scan at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"scan_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"scan_{wildcards.genome_version}.sh")
            cmd = [
                params.msisensor_pro, "scan",
                "-d", str(input.ref),
                "-o", str(output.scan_list),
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
            rule_logger.error(f"Error occurred during scan: {e}\n")
            raise RuntimeError(f"Error occurred during scan: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"scan finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule msisensor_msi:
    input:
        t = lambda wildcards: samples.loc[wildcards.case, "tumor_path"],
        n = lambda wildcards: samples.loc[wildcards.case, "normal_path"],
        ms = outdir + "/reference/{genome_version}.msisensor.scan.list",
        ref = lambda wildcards: genome_reference[wildcards.genome_version],
    output:
        msi = outdir + "/tumor_normal_output/{case}/{case}.{genome_version}.msisensor",
    log:
        outdir + "/tumor_normal_output/{case}/{case}.{genome_version}.msisensor.log"
    threads: rule_res("msisensor_msi").get("threads", 1)
    benchmark: outdir + "/tumor_normal_output/{case}/{case}.{genome_version}.msisensor.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "msisensor_msi", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "msisensor_msi")
    params:
        msisensor_pro = msisensor_pro,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("msisensor_msi", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start msisensor_msi at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"msisensor_msi_{wildcards.case}_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"msisensor_msi_{wildcards.case}_{wildcards.genome_version}.sh")
            cmd = [
                params.msisensor_pro, "msi",
                "-d", str(input.ms),
                "-n", str(input.n),
                "-t", str(input.t),
                "-g", str(input.ref),
                "-o", str(output.msi),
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
            rule_logger.error(f"Error occurred during msisensor_msi: {e}\n")
            raise RuntimeError(f"Error occurred during msisensor_msi: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"msisensor_msi finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule merge_msi_result:
    input:
        files = expand(outdir + "/tumor_normal_output/{case}/{case}.{{genome_version}}.msisensor", case=samples.index),
    output:
        merged = outdir + "/tumor_normal_output.{genome_version}.merge.tsv",
    log:
        outdir + "/tumor_normal_output.{genome_version}.merge.tsv.log"
    threads: rule_res("merge_msi_result").get("threads", 1)
    benchmark: outdir + "/tumor_normal_output.{genome_version}.merge.tsv.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "merge_msi_result", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "merge_msi_result")
    params:
        script = ROOT_DIR + "/modules/msisensor-pro/bin/merge_msi_result.py",
        cases = list(samples.index),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("merge_msi_result", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start merge_msi_result at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"merge_msi_result_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"merge_msi_result_{wildcards.genome_version}.sh")
            results = dict(zip(params.cases, [str(x) for x in input.files]))
            cmd = [
                "python", str(params.script),
                "--results", json.dumps(results),
                "--output", str(output.merged),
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
            rule_logger.error(f"Error occurred during merge_msi_result: {e}\n")
            raise RuntimeError(f"Error occurred during merge_msi_result: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"merge_msi_result finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule msisensor_pro_result:
    input:
        merged = outdir + f"/tumor_normal_output.{genome_version}.merge.tsv",
