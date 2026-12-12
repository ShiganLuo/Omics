include: "../common/common.smk"


indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."

igv_config = config.get("igv", {})
if not igv_config:
    logger.warning("IGV configuration is missing in config under 'igv'. IGV track rules will fail if triggered.")

rule ucsc_track_single:
    input:
        bigwigs = expand("{indir}/{sample_id}/{sample_id}.bigwig", indir=indir, sample_id=samples)
    output:
        track = outdir + "/ucsc_track.txt"
    log:
        logdir + "/track/ucsc_track_single.log"
    benchmark: logdir + "/track/ucsc_track_single.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ucsc_track_single", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "track.yaml"
    container:
        sif("track.yaml", "ucsc_track_single")
    params:
        track_script = ROOT_DIR + "/modules/track/bin/track.py"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="ucsc_track_bedtools", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start ucsc_track_bedtools at {current_time}")

            sample_outdir = os.path.dirname(str(output.track))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"ucsc_track_bedtools_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"ucsc_track_bedtools.sh")

            cmd = [
                "python", params.track_script,
                "--mode", "ucsc",
                "-i",
            ]
            cmd += list(input.bigwigs)
            cmd += ["-o", str(output.track)]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"ucsc_track_bedtools failed with error: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ucsc_track_bedtools finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule ucsc_track_iclip:
    input:
        plus_bw = expand("{indir}/{sample_id}/{sample_id}.plus.bw", indir=indir, sample_id=samples),
        minus_bw = expand("{indir}/{sample_id}/{sample_id}.minus.bw", indir=indir, sample_id=samples)
    output:
        track = outdir + "/ucsc_track_iclip.txt"
    log:
        logdir + "/track/ucsc_track_iclip.log"
    benchmark: logdir + "/track/ucsc_track_iclip.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ucsc_track_iclip", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "track.yaml"
    container:
        sif("track.yaml", "ucsc_track_iclip")
    params:
        track_script = ROOT_DIR + "/modules/track/bin/track.py"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="ucsc_track_iclip", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start ucsc_track_iclip at {current_time}")

            sample_outdir = os.path.dirname(str(output.track))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"ucsc_track_iclip_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"ucsc_track_iclip.sh")

            cmd = [
                "python", params.track_script,
                "--mode", "ucsc",
                "-i",
            ]
            cmd += list(input.plus_bw)
            cmd += list(input.minus_bw)
            cmd += ["-o", str(output.track)]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"ucsc_track_iclip failed with error: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ucsc_track_iclip finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule igv_track_single:
    input:
        bigwigs = expand("{indir}/{sample_id}/{sample_id}.bigwig", indir=indir, sample_id=samples)
    output:
        html = outdir + "/igv_track.html"
    log:
        logdir + "/track/igv_track_single.log"
    benchmark: logdir + "/track/igv_track_single.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "igv_track_single", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "track.yaml"
    container:
        sif("track.yaml", "igv_track_single")
    params:
        track_script = ROOT_DIR + "/modules/track/bin/track.py",
        igv_config = igv_config,
        config_json = outdir + "/igv_track_bedtools_config.json",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="igv_track_bedtools", log_file=log_path)
        start_ts = time.time()
        try:
            import json
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start igv_track_bedtools at {current_time}")
            if not params.igv_config:
                rule_logger.error("IGV configuration is missing in config under 'igv'. Please provide the necessary configuration for IGV track generation.")
                raise ValueError(
                    "IGV configuration is missing in config under 'igv'. "
                    "Please provide the necessary configuration for IGV track generation."
                )
            sample_outdir = os.path.dirname(str(output.html))
            os.makedirs(sample_outdir, exist_ok=True)
            config_json_path = str(params.config_json)
            script = receipt_script(f"igv_track_bedtools_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"igv_track_bedtools.sh")

            rule_logger.info(f"Writing IGV config JSON to {config_json_path}")
            with open(config_json_path, "w") as f:
                json.dump(params.igv_config, f, indent=2)

            cmd = [
                "python", params.track_script,
                "--mode", "igv",
                "--config", config_json_path,
                "-i",
            ]
            cmd += list(input.bigwigs)
            cmd += ["-o", str(output.html)]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"igv_track_bedtools failed with error: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"igv_track_bedtools finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule igv_track_iclip:
    input:
        plus_bw = expand("{indir}/{sample_id}/{sample_id}.plus.bw", indir=indir, sample_id=samples),
        minus_bw = expand("{indir}/{sample_id}/{sample_id}.minus.bw", indir=indir, sample_id=samples)
    output:
        html = outdir + "/igv_track_iclip.html"
    log:
        logdir + "/track/igv_track_iclip.log"
    benchmark: logdir + "/track/igv_track_iclip.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "igv_track_iclip", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda: "track.yaml"
    container:
        sif("track.yaml", "igv_track_iclip")
    params:
        track_script = ROOT_DIR + "/modules/track/bin/track.py",
        igv_config = igv_config,
        config_json = outdir + "/igv_track_iclip_config.json",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="igv_track_iclip", log_file=log_path)
        start_ts = time.time()
        try:
            import json
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start igv_track_iclip at {current_time}")
            if not params.igv_config:
                rule_logger.error("IGV configuration is missing in config under 'igv'. Please provide the necessary configuration for IGV track generation.")
                raise ValueError(
                    "IGV configuration is missing in config under 'igv'. "
                    "Please provide the necessary configuration for IGV track generation."
                )
            sample_outdir = os.path.dirname(str(output.html))
            os.makedirs(sample_outdir, exist_ok=True)
            config_json_path = str(params.config_json)
            script = receipt_script(f"igv_track_iclip_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"igv_track_iclip.sh")

            rule_logger.info(f"Writing IGV config JSON to {config_json_path}")
            with open(config_json_path, "w") as f:
                json.dump(params.igv_config, f, indent=2)

            cmd = [
                "python", params.track_script,
                "--mode", "igv",
                "--config", config_json_path,
                "-i",
            ]
            cmd += list(input.plus_bw)
            cmd += list(input.minus_bw)
            cmd += ["-o", str(output.html)]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"igv_track_iclip failed with error: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"igv_track_iclip finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
