include: "../common/common.smk"


outdir = config.get("outdir") or "results/censatbuild"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
genome_cfg = config.get("genome", {})
genome_name = config.get("genome_name") or "genome"

ARRAYS_OUT = outdir + f"/{genome_name}.sat_arrays.bed"
CENSAT_OUT = outdir + f"/{genome_name}.censat.bed"
RM_OUT = outdir + f"/{genome_name}/RepeatMasker/asm.bp.p_ctg.fa.out"

rule censatbuild_run:
    """Aggregate target: censat region-class BED + stats."""
    input:
        bed = CENSAT_OUT,
        stats = outdir + f"/{genome_name}.censat.stats.tsv",

centromere_config = {
    "ROOT_DIR": ROOT_DIR,
    "env": env,
    "indir": outdir,
    "outdir": outdir,
    "logdir": logdir,
    "samples": [genome_name],
    "Procedure": {},
    "Params": {"RepeatMasker": {
        "species": config.get("Params", {}).get("censatbuild", {}).get("censatbuild_repeatmasker_run", {}).get("species", "Mus musculus")}},
}

module centromere:
    snakefile: "../centromere/centromere.smk"
    config: centromere_config

use rule repeatmasker_run from centromere as censatbuild_repeatmasker_run

    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "censatbuild_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),

rule censatbuild_link_genome:
    """Place the target genome at the layout expected by repeatmasker_run."""
    input:
        fasta = lambda wildcards: _require(genome_cfg.get("fasta"), "genome.fasta", "censatbuild"),
    output:
        link = outdir + f"/{genome_name}/assembly/asm.bp.p_ctg.fa",
    log:
        logdir + "/censatbuild_link_genome.log"
    threads: rule_res("censatbuild_link_genome").get("threads", 1)
    benchmark: logdir + "/censatbuild_link_genome.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "censatbuild_link_genome", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("censatbuild_link_genome", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start censatbuild_link_genome at {current_time}")
            open(log_path, "a").close()
            rule_logger = setup_logger("censatbuild_link_genome", log_file=log_path)
            link_path = str(output.link)
            os.makedirs(os.path.dirname(link_path), exist_ok=True)
            target = os.path.abspath(str(input.fasta))
            if os.path.islink(link_path) or os.path.exists(link_path):
                os.remove(link_path)
            os.symlink(target, link_path)
            rule_logger.info(f"Linked genome {target} -> {link_path}")

        except Exception as e:
            rule_logger.error(f"Error occurred during censatbuild_link_genome: {e}\n")
            raise RuntimeError(f"Error occurred during censatbuild_link_genome: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"censatbuild_link_genome finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule censatbuild_arrays:
    """Cluster monomer hits into satellite arrays and classify them."""
    input:
        rm_out = RM_OUT,
    output:
        arrays = ARRAYS_OUT,
        hits = outdir + f"/{genome_name}.sat_hits.bed",
    log:
        logdir + "/censatbuild_arrays.log"
    threads: rule_res("censatbuild_arrays").get("threads", 1)
    benchmark: logdir + "/censatbuild_arrays.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "censatbuild_arrays", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "censatbuild.yaml"
    container:
        sif("censatbuild.yaml", "censatbuild_arrays")
    params:
        script = ROOT_DIR + "/modules/censatbuild/bin/censatbuild_rm2bed.py",
        gap = config.get("Params", {}).get("censatbuild", {}).get("censatbuild_arrays", {}).get("gap", 10000),
        major_pattern = config.get("Params", {}).get("censatbuild", {}).get("censatbuild_arrays", {}).get("major_pattern", "major"),
        minor_pattern = config.get("Params", {}).get("censatbuild", {}).get("censatbuild_arrays", {}).get("minor_pattern", "minor"),
        class_pattern = config.get("Params", {}).get("censatbuild", {}).get("censatbuild_arrays", {}).get("class_pattern", "Satellite"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("censatbuild_arrays", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start satellite clustering for {genome_name} at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"censatbuild_arrays_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"censatbuild_arrays_{genome_name}.sh")
            cmd = [
                "python", params.script,
                "--rm-out", str(input.rm_out),
                "--arrays-out", str(output.arrays),
                "--hits-out", str(output.hits),
                "--gap", str(params.gap),
                "--major-pattern", str(params.major_pattern),
                "--minor-pattern", str(params.minor_pattern),
                "--class-pattern", str(params.class_pattern),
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
            rule_logger.error(f"Error occurred during censatbuild_arrays for {genome_name}: {e}\n")
            raise RuntimeError(f"Error occurred during censatbuild_arrays for {genome_name}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"satellite clustering for {genome_name} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule censatbuild_flank:
    """Add flanking regions and write the final censat region-class BED."""
    input:
        arrays = ARRAYS_OUT,
        fai = lambda wildcards: _require(genome_cfg.get("fai"), "genome.fai", "censatbuild"),
    output:
        bed = CENSAT_OUT,
        stats = outdir + f"/{genome_name}.censat.stats.tsv",
    log:
        logdir + "/censatbuild_flank.log"
    threads: rule_res("censatbuild_flank").get("threads", 1)
    benchmark: logdir + "/censatbuild_flank.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "censatbuild_flank", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "censatbuild.yaml"
    container:
        sif("censatbuild.yaml", "censatbuild_flank")
    params:
        flank = config.get("Params", {}).get("censatbuild", {}).get("censatbuild_flank", {}).get("flank", 10000),
        flank_name = f"flank_{config.get('Params', {}).get('censatbuild', {}).get('censatbuild_flank', {}).get('flank', 10000) // 1000}kb",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("censatbuild_flank", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start flank/merge for {genome_name} at {current_time}")
            script = receipt_script(f"censatbuild_flank_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"censatbuild_flank_{genome_name}.sh")
            flank_bed = outdir + f"/{genome_name}.sat_flank.bed"
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"bedtools flank -i {input.arrays} -g {input.fai} -b {params.flank} | "
                        f"awk 'BEGIN{{OFS=\"\\t\"}}{{$4=\"{params.flank_name}\"; print}}' > {flank_bed}\n")
                f.write(f"cat {input.arrays} {flank_bed} | sort -k1,1 -k2,2n > {output.bed}\n")
                f.write(f"awk 'BEGIN{{OFS=\"\\t\"}} !/^#/ {{n[$4]++; s[$4]+=$3-$2}} "
                        f"END{{print \"class\",\"count\",\"total_bp\"; for (c in n) print c, n[c], s[c]}}' "
                        f"{output.bed} > {output.stats}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during censatbuild_flank for {genome_name}: {e}\n")
            raise RuntimeError(f"Error occurred during censatbuild_flank for {genome_name}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"flank/merge for {genome_name} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule censatbuild_mcg_pileup:
    """Optional: CpG methylation pileup (bedGraph) from an aligned BAM.

    Consumed by modules/fiberseq/censat as genome.mcpg_pileup. Needs
    Params.censatbuild.censatbuild_mcg_pileup.bam (e.g. a fiberseq aligned BAM).
    """
    input:
        bam = lambda wildcards: _require(
            config.get("Params", {}).get("censatbuild", {}).get("censatbuild_mcg_pileup", {}).get("bam"),
            "Params.censatbuild.censatbuild_mcg_pileup.bam", "censatbuild"),
    output:
        bedgraph = outdir + f"/{genome_name}.mcpg_pileup.bedGraph",
    log:
        logdir + "/censatbuild_mcg_pileup.log"
    threads: rule_res("censatbuild_mcg_pileup").get("threads", 32)
    benchmark: logdir + "/censatbuild_mcg_pileup.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "censatbuild_mcg_pileup", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "censatbuild.yaml"
    container:
        sif("censatbuild.yaml", "censatbuild_mcg_pileup")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("censatbuild_mcg_pileup", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start modkit CpG pileup at {current_time}")
            script = receipt_script(f"censatbuild_mcg_pileup_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"censatbuild_mcg_pileup_{genome_name}.sh")
            tmp_bed = outdir + f"/{genome_name}.mcpg_pileup.bedMethyl"
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"modkit pileup --cpg --combine-strands {input.bam} -o {tmp_bed}\n")
                f.write(f"awk 'BEGIN{{OFS=\"\\t\"}} !/^#/ {{print $1,$2,$3,$11/100}}' "
                        f"{tmp_bed} > {output.bedgraph}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during censatbuild_mcg_pileup: {e}\n")
            raise RuntimeError(f"Error occurred during censatbuild_mcg_pileup: {e}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"modkit CpG pileup finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
