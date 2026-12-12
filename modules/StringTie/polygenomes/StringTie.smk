include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine") or "log"
genome_samples = config.get("genome_samples") or {}
sample_groups = config.get("sample_groups") or {}


ROOT_DIR = config.get("ROOT_DIR") or "."

_formats = config.get("Params", {}).get("StringTie", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi_stringtie = int(config.get("Params", {}).get("StringTie", {}).get("dpi") or 300)

def get_input_for_stringTie(wildcards):
    logger.debug(f"[get_input_for_stringTie] called with wildcards: {wildcards}")
    bam_path = indir + f"/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.bam"
    gtf = config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('gtf')
    if not gtf or not os.path.exists(gtf):
        raise ValueError(f"GTF file for genome {wildcards.genome} is not specified or does not exist in the configuration.")
    in_dict = {
        "bam": bam_path,
        "gtf": gtf
    }
    return in_dict

rule stringTie:
    input:
        unpack(get_input_for_stringTie)
    output:
        gtf = maybe_temp(outdir + "/{genome}/raw/{sample_id}/{sample_id}.gtf", "StringTie")
    log:
        logdir + "/{sample_id}/{genome}/stringTie.log"
    params:
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    threads: rule_res("stringTie").get("threads", 5)
    benchmark: logdir + "/{sample_id}/{genome}/stringTie.benchmark.tsv",
    resources:
        mem_mb=rule_res("stringTie").get("mem_mb", 16000),
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "stringTie")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="stringTie_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start stringTie run for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(output.gtf)
            script = receipt_script(f"stringTie_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/stringTie.sh"
            cmd = [params.stringtie, "-o", output.gtf, input.bam, "-G", input.gtf, "-p", str(threads)]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during stringTie run: {e}")
            raise RuntimeError(f"Error occurred during stringTie run for sample {wildcards.sample_id}: {e}, you can check the log file for more details: {log_path}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"stringTie run for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_TEChimericTranscripts(wildcards):
    logger.debug(f"[get_input_for_TEChimericTranscripts] called with wildcards: {wildcards}")
    gtf_path = outdir + f"/{wildcards.genome}/raw/{wildcards.sample_id}/{wildcards.sample_id}.gtf"
    te_gtf = config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('TE_gtf')
    if not te_gtf or not os.path.exists(te_gtf):
        raise ValueError(f"TE GTF file for genome {wildcards.genome} is not specified or does not exist in the configuration.")
    in_dict = {
        "gtf": gtf_path,
        "te_gtf": te_gtf
    }
    return in_dict

rule TEChimericTranscripts:
    input:
        unpack(get_input_for_TEChimericTranscripts)
    output:
        txt = outdir + "/{genome}/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt"
    log:
        logdir + "/{sample_id}/{genome}/TEChimericTranscripts.log"
    params:
        TEChimericTranscripts = ROOT_DIR + "/modules/StringTie/bin/TEChimericTranscripts.py"
    threads: rule_res("TEChimericTranscripts").get("threads", 5)
    benchmark: logdir + "/{sample_id}/{genome}/TEChimericTranscripts.benchmark.tsv",
    resources:
        mem_mb=rule_res("TEChimericTranscripts").get("mem_mb", 8000),
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "TEChimericTranscripts")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="TEChimericTranscripts_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            rule_logger.info(f"Start TEChimericTranscripts run for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(output.txt)
            script = receipt_script(f"TEChimericTranscripts_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/TEChimericTranscripts.sh"
            cmd = [
                "python", params.TEChimericTranscripts,
                "-s", input.gtf,
                "-t", input.te_gtf,
                "-o", output.txt
            ]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during TEChimericTranscripts: {e}")
            raise RuntimeError(f"Error occurred during TEChimericTranscripts for sample {wildcards.sample_id}: {e}, you can check the log file for more details: {log_path}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TEChimericTranscripts run for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_TEChimericPlot(wildcards):
    logger.debug(f"[get_input_for_TEChimericPlot] called with wildcards: {wildcards}")
    if wildcards.genome not in genome_samples:
        raise ValueError(f"Genome {wildcards.genome} not found in genome_samples configuration.")
    txts = []
    for genome, samples in genome_samples.items():
        if genome == wildcards.genome:
            txts += [outdir + f"/{genome}/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt" for sample_id in samples]
    if len(txts) == 0:
        raise ValueError(f"No TE chimeric transcript files found for genome {wildcards.genome}.")
    return txts

rule TEChimericPlot:
    input:
        txts = get_input_for_TEChimericPlot
    output:
        group_stack = [outdir + "/{genome}/TE_chimeric/TE_chimeric_group_stacked." + fmt for fmt in _formats],
        type_top = [outdir + "/{genome}/TE_chimeric/TE_chimeric_te_type_top." + fmt for fmt in _formats],
        type_by_group = [outdir + "/{genome}/TE_chimeric/TE_chimeric_te_type_by_group." + fmt for fmt in _formats],
        sample_summary = outdir + "/{genome}/TE_chimeric/TE_chimeric_sample_summary.tsv",
        group_summary = outdir + "/{genome}/TE_chimeric/TE_chimeric_group_summary.tsv",
        te_type_counts = outdir + "/{genome}/TE_chimeric/TE_chimeric_te_type_counts.tsv",
        canonical_metrics = outdir + "/{genome}/TE_chimeric/TE_chimeric_canonical_metrics.tsv",
        family_metrics = outdir + "/{genome}/TE_chimeric/TE_chimeric_family_metrics.tsv",
        structure = [outdir + "/{genome}/TE_chimeric/TE_chimeric_structure." + fmt for fmt in _formats]
    log:
        logdir_combine + "/stringtie/{genome}/TEChimericPlot.log"
    params:
        TEChimericPlot = ROOT_DIR + "/modules/StringTie/bin/TEChimericPlot.py",
        formats = _formats,
        dpi = _dpi_stringtie,
    threads: rule_res("TEChimericPlot").get("threads", 1)
    benchmark: logdir_combine + "/stringtie/{genome}/TEChimericPlot.benchmark.tsv",
    resources:
        mem_mb=rule_res("TEChimericPlot").get("mem_mb", 8000),
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "TEChimericPlot")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="TEChimericPlot_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            sample_outdir = os.path.dirname(str(output.group_stack[0]))
            script = receipt_script(f"TEChimericPlot_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/TEChimericPlot.sh"
            rule_logger.info(f"Start TEChimericPlot run at {current_time}")
            group_tsv = outdir + f"/{wildcards.genome}/TE_chimeric/sample_groups.tsv"
            if genome_samples.get(wildcards.genome) is None or len(genome_samples[wildcards.genome]) == 0:
                raise ValueError(f"No samples found for genome {wildcards.genome} in genome_samples configuration.")
            genome_sample_set = set(genome_samples.get(wildcards.genome, []))
            with open(group_tsv, 'w') as f:
                f.write("sample\tgroup\n")
                for group, sample_list in sample_groups.items():
                    for sample_id in sample_list:
                        if sample_id in genome_sample_set:
                            f.write(f"{sample_id}\t{group}\n")
            
            cmd = [
                "python", params.TEChimericPlot,
                "-i", os.path.join(outdir, wildcards.genome, "raw"),
                "-g", group_tsv,
                "-o", f"{outdir}/{wildcards.genome}/TE_chimeric/TE_chimeric"
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during TEChimericPlot: {e}")
            raise RuntimeError(f"Error occurred during TEChimericPlot for genome {wildcards.genome}: {e}, you can check the log file for more details: {log_path}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TEChimericPlot run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_stringTieMerge(wildcards):
    logger.debug(f"[get_input_for_stringTieMerge] called with wildcards: {wildcards}")
    gtfs = []
    for sample_id in genome_samples.get(wildcards.genome, []):
        gtfs.append(outdir + f"/{wildcards.genome}/raw/{sample_id}/{sample_id}.gtf")
    if len(gtfs) == 0:
        raise ValueError(f"No GTF files found for genome {wildcards.genome}.")
    gtf = config.get('genome', {}).get('references', {}).get(wildcards.genome, {}).get('gtf')
    if not gtf or not os.path.exists(gtf):
        raise ValueError(f"GTF file for genome {wildcards.genome} is not specified or does not exist in the configuration.")
    in_dict = {
        "gtfs": gtfs,
        "gtf": gtf
    }
    return in_dict

rule stringTieMerge:
    input:
        unpack(get_input_for_stringTieMerge)
    output:
        gtf = outdir + "/{genome}/stringtie_merged.gtf"
    threads: rule_res("stringTieMerge").get("threads", 1)
    benchmark: logdir_combine + "/stringtie/{genome}/stringTieMerge.benchmark.tsv",
    resources:
        mem_mb=rule_res("stringTieMerge").get("mem_mb", 32000),
    log:
        logdir_combine + "/stringtie/{genome}/stringTieMerge.log"
    params:
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "stringTieMerge")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="stringTieMerge_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start stringTieMerge run at {current_time}")
            sample_outdir = os.path.dirname(output.gtf)
            script = receipt_script(f"stringTieMerge_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"stringTieMerge.sh")
            cmd = [params.stringtie, "--merge"] + list(input.gtfs) + ["-o", output.gtf, "-G", input.gtf]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during stringTieMerge: {e}")
            raise RuntimeError(f"Error occurred during stringTieMerge for genome {wildcards.genome}: {e}, you can check the log file for more details: {log_path}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"stringTieMerge run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
