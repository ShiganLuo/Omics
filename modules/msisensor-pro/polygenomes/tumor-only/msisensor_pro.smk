include: "../../../common/common.smk"

import json  # noqa: E402  (not in common.smk; results map -> engine CLI JSON)
import pandas as pd  # noqa: E402  (not in common.smk; sample tables at parse time)


outdir = config["outdir"]
outdir = outdir if outdir.endswith("/") else outdir + "/"
baseline_samples = pd.read_table(f"{config['samples4baseline']}", index_col=0)
samples = pd.read_table(f"{config['samples4test']}", index_col=0)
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


rule pro_pre:
    input:
        bam = lambda wildcards: baseline_samples.loc[wildcards.sample, "bam_path"],
        ms = outdir + "/reference/{genome_version}.msisensor.scan.list",
        ref = lambda wildcards: genome_reference[wildcards.genome_version],
    output:
        detail = outdir + "/baselines/details/{sample}.{genome_version}.baseline.out",
    log:
        outdir + "/baselines/details/{sample}.{genome_version}.baseline.out.log"
    threads: rule_res("pro_pre").get("threads", 2)
    benchmark: outdir + "/baselines/details/{sample}.{genome_version}.baseline.out.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "pro_pre", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "pro_pre")
    params:
        msisensor_pro = msisensor_pro,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pro_pre", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pro_pre at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"pro_pre_{wildcards.sample}_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"pro_pre_{wildcards.sample}_{wildcards.genome_version}.sh")
            cmd = [
                params.msisensor_pro, "pro",
                "-d", str(input.ms),
                "-t", str(input.bam),
                "-g", str(input.ref),
                "-o", str(output.detail),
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
            rule_logger.error(f"Error occurred during pro_pre: {e}\n")
            raise RuntimeError(f"Error occurred during pro_pre: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pro_pre finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule merge:
    input:
        details = expand(outdir + "/baselines/details/{sample}.{{genome_version}}.baseline.out", sample=baseline_samples.index),
    output:
        list = outdir + "/baselines/{genome_version}.baseline.samples.list",
    log:
        outdir + "/baselines/{genome_version}.baseline.samples.list.log"
    threads: rule_res("merge").get("threads", 1)
    benchmark: outdir + "/baselines/{genome_version}.baseline.samples.list.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "merge", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "merge")
    params:
        script = ROOT_DIR + "/modules/msisensor-pro/bin/merge_baseline_list.py",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("merge", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start merge at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"merge_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"merge_{wildcards.genome_version}.sh")
            cmd = [
                "python", str(params.script),
                "--output", str(output.list),
                "--inputs", *[str(x) for x in input.details],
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
            rule_logger.error(f"Error occurred during merge: {e}\n")
            raise RuntimeError(f"Error occurred during merge: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"merge finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule baseline:
    input:
        conf = outdir + "/baselines/{genome_version}.baseline.samples.list",
        ms = outdir + "/reference/{genome_version}.msisensor.scan.list",
    output:
        tsv = outdir + "/baselines/{genome_version}.baseline.tsv",
    log:
        outdir + "/baselines/{genome_version}.baseline.tsv.log"
    threads: rule_res("baseline").get("threads", 1)
    benchmark: outdir + "/baselines/{genome_version}.baseline.tsv.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "baseline", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "baseline")
    params:
        msisensor_pro = msisensor_pro,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("baseline", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start baseline at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"baseline_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"baseline_{wildcards.genome_version}.sh")
            cmd = [
                params.msisensor_pro, "baseline",
                "-d", str(input.ms),
                "-i", str(input.conf),
                "-o", str(output.tsv),
                "-s", "1",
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
            rule_logger.error(f"Error occurred during baseline: {e}\n")
            raise RuntimeError(f"Error occurred during baseline: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"baseline finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule run_pro:
    input:
        ms = outdir + "/baselines/{genome_version}.baseline.tsv",
        t = lambda wildcards: samples.loc[wildcards.case, "tumor_path"],
        ref = lambda wildcards: genome_reference[wildcards.genome_version],
    output:
        msi = outdir + "/tumor_only_output/{case}/{case}.{genome_version}.msisensor-pro",
    log:
        outdir + "/tumor_only_output/{case}/{case}.{genome_version}.msisensor-pro.log"
    threads: rule_res("run_pro").get("threads", 1)
    benchmark: outdir + "/tumor_only_output/{case}/{case}.{genome_version}.msisensor-pro.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "run_pro", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../msisensor-pro.yaml"
    container:
        sif("../../msisensor-pro.yaml", "run_pro")
    params:
        msisensor_pro = msisensor_pro,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("run_pro", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start run_pro at {current_time}")
            sample_outdir = os.path.dirname(str(output[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"run_pro_{wildcards.case}_{wildcards.genome_version}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"run_pro_{wildcards.case}_{wildcards.genome_version}.sh")
            cmd = [
                params.msisensor_pro, "pro",
                "-d", str(input.ms),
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
            rule_logger.error(f"Error occurred during run_pro: {e}\n")
            raise RuntimeError(f"Error occurred during run_pro: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"run_pro finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule merge_msi_result:
    input:
        files = expand(outdir + "/tumor_only_output/{case}/{case}.{{genome_version}}.msisensor-pro", case=samples.index),
    output:
        merged = outdir + "/tumor_only_output.{genome_version}.merge.tsv",
    log:
        outdir + "/tumor_only_output.{genome_version}.merge.tsv.log"
    threads: rule_res("merge_msi_result").get("threads", 1)
    benchmark: outdir + "/tumor_only_output.{genome_version}.merge.tsv.benchmark.tsv"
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
        merged = outdir + f"/tumor_only_output.{genome_version}.merge.tsv",
