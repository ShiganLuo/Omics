include: "../common/common.smk"

MODULE_DIR = os.path.join(ROOT_DIR, "modules", "annovar")
logger.info(f"Annovar module directory: {MODULE_DIR}")

include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

rule TEcoutCPM:
    input:
       infile = outdir + "/counts/humanTEcount.cntTable"
    output:
        outfile = outdir + "/counts/humanTEcountCPM.cntTable"
    log:
        log = outdir + "/log/human/TEcoutCPM.log"
    benchmark: outdir + "/log/human/TEcoutCPM.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "TEcoutCPM", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = ROOT_DIR + "/src/SNP/Rscript/run-NormCountMat.R",
        Rscript = config["Procedure"]["Rscript"]
    conda:
        "annovar.yaml"
    container:
        sif("annovar.yaml", "TEcoutCPM")
    run:
        log_path = str(log.log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="TEcoutCPM_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start TEcoutCPM run at {current_time}")
            script = receipt_script(f"TEcoutCPM_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"TEcoutCPM.sh")
            cmd = [params.Rscript, params.script, "-i", input.infile, "-o", output.outfile]
            with open(script, 'w') as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            with open(log_path, 'a') as f:
                f.write(f"Error: {e}\n")
            raise RuntimeError(f"Error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TEcoutCPM finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule commonExpression:
    input:
        infile = outdir + "/counts/humanTEcountCPM.cntTable"
    output:
        outfile = outdir + "/counts/humanTEcountCommon.cntTable"
    log:
        log = outdir + "/log/human/commonExpression.log"
    benchmark: outdir + "/log/human/commonExpression.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "commonExpression", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        config.get('conda', {}).get('RNA-SNP') or 'annovar.yaml'
    params:
        script = ROOT_DIR + "/src/SNP/python/commonExpression.py"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="commonExpression", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start commonExpression at {current_time}")
            script = receipt_script(f"commonExpression_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"commonExpression.sh")
            cmd = [
                "python", params.script,
                "--input", input.infile,
                "--output", output.outfile,
                "--threshold", "5"
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise RuntimeError(f"commonExpression failed with error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"commonExpression finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule getBed:
    input:
        infile = outdir + "/counts/humanTEcountCommon.cntTable"
    output:
        outfile = outdir + "/counts/humanTEcountCommon.bed"
    log:
        log = outdir + "/log/human/getBed.log"
    benchmark: outdir + "/log/human/getBed.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "getBed", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        config.get('conda', {}).get('RNA-SNP') or 'annovar.yaml'
    params:
        script = ROOT_DIR + "/src/SNP/python/getBed.py",
        gtf = config.get('bed', {}).get('human', {}).get('gtf'),
        TE_gtf = config.get('bed', {}).get('human', {}).get('TE_gtf')
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="getBed", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start getBed at {current_time}")
            script = receipt_script(f"getBed_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"getBed.sh")
            cmd = [
                "python", params.script,
                "--input", input.infile,
                "--output", output.outfile,
                "--Gtf", params.gtf,
                "--TEGtf", params.TE_gtf
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise RuntimeError(f"getBed failed with error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"getBed finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule vcfIntersectBed:
    input:
        vcf = outdir + "/filter/vcf/human/{sample_id}.vcf.gz",
        bed = outdir + "/counts/humanTEcountCommon.bed"
    output:
        outfile = outdir + "/filter/vcf/human/{sample_id}Common.vcf"
    log:
        log = outdir + "/log/human/{sample_id}/vcfIntersectBed.log"
    conda:
        config.get('conda', {}).get('RNA-SNP') or 'annovar.yaml'
    threads: rule_res("vcfIntersectBed").get("threads", 4)
    benchmark: outdir + "/log/human/{sample_id}/vcfIntersectBed.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "vcfIntersectBed", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="vcfIntersectBed", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start vcfIntersectBed for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"vcfIntersectBed_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/vcfIntersectBed.sh")
            cmd = [
                "bedtools", "intersect",
                "-a", input.vcf,
                "-b", input.bed,
                "-wa", "-wb"
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise RuntimeError(f"vcfIntersectBed failed for sample {wildcards.sample_id} with error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"vcfIntersectBed finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule annovar_convert:
    input:
        vcf = outdir + "/filter/vcf/human/{sample_id}Common.vcf"
    output:
        avinput = outdir + "/annovar/human/{sample_id}/{sample_id}.avinput"
    log:
        log = outdir + "/log/human/{sample_id}/annovar_convert.log"
    params:
        convert = "/opt/annovar/convert2annovar.pl",
        perl = config["Procedure"]["perl"]
    threads: rule_res("annovar_convert").get("threads", 4)
    benchmark: outdir + "/log/human/{sample_id}/annovar_convert.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "annovar_convert", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "annovar.yaml"
    container:
        sif("annovar.yaml", "annovar_convert")
    run:
        log_path = str(log.log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="annovar_convert_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start annovar_convert run for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"annovar_convert_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/annovar_convert.sh")
            cmd = [params.perl, params.convert, "-format", "vcf4", "-withfreq", input.vcf, ">", output.avinput, "2>", log_path]
            with open(script, 'w') as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            with open(log_path, 'a') as f:
                f.write(f"Error: {e}\n")
            raise RuntimeError(f"Error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"annovar_convert finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule annovar_table:
    input:
        avinput = outdir + "/annovar/human/{sample_id}/{sample_id}.avinput"
    output:
        outfile = outdir + "/annovar/human/{sample_id}/{sample_id}.GRCh38_multianno.csv"
    log:
        log = outdir + "/log/human/{sample_id}/annovar_table.log"
    params:
        db = config.get('annovar', {}).get('human', {}).get('db'),
        buildver = config.get('annovar', {}).get('human', {}).get('buildver'),
        table = config.get("Procedure", {}).get("table_annovar") or "table_annovar.pl",
        out = outdir + "/annovar/human/{sample_id}/{sample_id}",
        perl = config.get("Procedure", {}).get("perl") or "perl"
    threads: rule_res("annovar_table").get("threads", 4)
    benchmark: outdir + "/log/human/{sample_id}/annovar_table.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "annovar_table", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "annovar.yaml"
    container:
        sif("annovar.yaml", "annovar_table")
    run:
        log_path = str(log.log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="annovar_table_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start annovar_table run for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"annovar_table_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/annovar_table.sh")
            cmd = [params.perl, params.table, input.avinput, params.db, "-buildver", params.buildver, "-out", params.out, "-remove", "-protocol", "refGene", "-operation", "g", "-nastring", ".", "-csvout"]
            with open(script, 'w') as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            with open(log_path, 'a') as f:
                f.write(f"Error: {e}\n")
            raise RuntimeError(f"Error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"annovar_table finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
