include: "../common/common.smk"


outdir = config.get("outdir") or "results/fiberseq_ref"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
genome_cfg = config.get("genome", {}) or {}
genome_name = config.get("genome_name") or "genome"
fr = config.get("Params", {}).get("fiberseq_ref", {}) or {}
rm_cfg = fr.get("repeatmasker", {}) or {}
sat_cfg = fr.get("sat_arrays", {}) or {}
tel_cfg = fr.get("telocen", {}) or {}
ru_cfg = fr.get("repeat_universe", {}) or {}
pan_cfg = fr.get("sat_panel", {}) or {}

RM_OUT = f"{outdir}/{genome_name}.rm.out"
SAT_ARRAYS = f"{outdir}/{genome_name}.sat_arrays.bed"
TEL_LEN_DIR = f"{outdir}/telomere/length"
TEL_REG_DIR = f"{outdir}/telomere/regions"
SCAN_TSV = f"{TEL_LEN_DIR}/assembly_scan/{genome_name}/{genome_name}_assembly_telomere.tsv"
TELOMERE_BED = f"{TEL_REG_DIR}/{genome_name}/{genome_name}.telomere.bed"
CEN_BED = f"{outdir}/{genome_name}.cen_regions.bed"
TELOCEN_BED = f"{outdir}/{genome_name}.telocen_regions.bed"
REPEAT_UNIVERSE = f"{outdir}/{genome_name}.repeat_universe.bed"
PANEL_NAME = pan_cfg.get("panel_name") or "sat_panel"
PANEL_K = int(pan_cfg.get("k") or 17)
PANEL_NPZ = f"{outdir}/{PANEL_NAME}_k{PANEL_K}.npz"
PANEL_VALID = f"{outdir}/{PANEL_NAME}_validation.json"

rule fiberseq_ref_result:
    """Aggregate target: the four genome-level Fiberseq reference files."""
    input:
        rm_out = RM_OUT,
        sat_arrays = SAT_ARRAYS,
        telocen = TELOCEN_BED,
        repeat_universe = REPEAT_UNIVERSE,
        panel = PANEL_NPZ,
        panel_validation = PANEL_VALID,

rule fiberseq_ref_repeatmasker:
    """Genome-level RepeatMasker annotation (per-contig, merged .out)."""
    input:
        fasta = lambda wildcards: _require(genome_cfg.get("fasta"),
                                          "genome.fasta", "fiberseq_ref"),
        fai = lambda wildcards: _require(genome_cfg.get("fai"),
                                        "genome.fai", "fiberseq_ref"),
    output:
        rm_out = RM_OUT,
    log:
        logdir + "/fiberseq_ref_repeatmasker.log"
    params:
        script = ROOT_DIR + "/modules/fiberseq_ref/bin/repeatmasker_genome.py",
        workdir = outdir + "/RepeatMasker",
        species = _require(rm_cfg.get("species"),
                           "Params.fiberseq_ref.repeatmasker.species",
                           "fiberseq_ref"),
        famdb_dir = rm_cfg.get("famdb_dir") or "",
        repeatmasker = rm_cfg.get("repeatmasker") or "RepeatMasker",
    threads: rule_res("fiberseq_ref_repeatmasker").get("threads", 64)
    benchmark: logdir + "/fiberseq_ref_repeatmasker.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_ref_repeatmasker", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "fiberseq_ref.yaml"
    container:
        sif("fiberseq_ref.yaml", "fiberseq_ref_repeatmasker")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_ref_repeatmasker", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start RepeatMasker annotation at {current_time}")
            os.makedirs(os.path.dirname(str(output.rm_out)), exist_ok=True)
            script = receipt_script(
                f"fiberseq_ref_repeatmasker_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir,
                                        f"fiberseq_ref_repeatmasker_{genome_name}.sh")
            cmd = ["python", params.script,
                   "--fasta", str(input.fasta),
                   "--fai", str(input.fai),
                   "--outdir", params.workdir,
                   "--out", str(output.rm_out),
                   "--species", str(params.species),
                   "--repeatmasker", str(params.repeatmasker),
                   "--threads", str(threads),
                   "-l", log_path]
            if params.famdb_dir:
                cmd += ["--famdb-dir", str(params.famdb_dir)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during fiberseq_ref_repeatmasker: {e}\n")
            raise RuntimeError(
                f"Error occurred during fiberseq_ref_repeatmasker: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"fiberseq_ref_repeatmasker finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")

rule fiberseq_ref_sat_arrays:
    """Cluster RepeatMasker satellite hits into classed satellite arrays."""
    input:
        rm_out = RM_OUT,
        class_map = lambda wildcards: _require(
            genome_cfg.get("class_map"), "genome.class_map", "fiberseq_ref"),
    output:
        bed = SAT_ARRAYS,
    log:
        logdir + "/fiberseq_ref_sat_arrays.log"
    params:
        script = ROOT_DIR + "/modules/fiberseq_ref/bin/region_build.py",
        rm_class = sat_cfg.get("rm_class") or "Satellite",
        gap = int(sat_cfg.get("gap") or 10000),
        other_class = sat_cfg.get("other_class") or "otherSat",
    threads: rule_res("fiberseq_ref_sat_arrays").get("threads", 1)
    benchmark: logdir + "/fiberseq_ref_sat_arrays.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_ref_sat_arrays", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "fiberseq_ref.yaml"
    container:
        sif("fiberseq_ref.yaml", "fiberseq_ref_sat_arrays")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_ref_sat_arrays", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start satellite array clustering at {current_time}")
            os.makedirs(os.path.dirname(str(output.bed)), exist_ok=True)
            script = receipt_script(
                f"fiberseq_ref_sat_arrays_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir,
                                        f"fiberseq_ref_sat_arrays_{genome_name}.sh")
            cmd = ["python", params.script, "sat",
                   "--rm-out", str(input.rm_out),
                   "--class-map", str(input.class_map),
                   "--rm-class", str(params.rm_class),
                   "--gap", str(params.gap),
                   "--other-class", str(params.other_class),
                   "-o", str(output.bed),
                   "-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during fiberseq_ref_sat_arrays: {e}\n")
            raise RuntimeError(
                f"Error occurred during fiberseq_ref_sat_arrays: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"fiberseq_ref_sat_arrays finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")

# Telomere reference arm scan: the reference genome is fed to the telomere
# module as its single "sample" (assembly_scan method) and the regions
# sub-module converts the scan TSV into telomere_core/subtelomere BED.
telomere_ref_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": "",
    "outdir": TEL_LEN_DIR,
    "logdir": f"{logdir}/telomere",
    "logdir_combine": f"{logdir}/telomere",
    "samples": [genome_name],
    "comparisons": {},
    "assembly_dir": "",
    "genome": {"fasta": genome_cfg.get("fasta"), "subtel_ref": None},
    "inputs": {
        "assembly_scan": {
            "fasta": {genome_name: genome_cfg.get("fasta")},
        },
    },
    "Procedure": {},
    "Params": {
        "telomere": {
            "method": ["assembly_scan"],
            "formats": ["png"],
            "dpi": 150,
            "assembly_scan": {
                "assembly_scan_length": int(
                    tel_cfg.get("assembly_scan_length") or 50000),
            },
        },
    },
}
module telomere_ref:
    snakefile: "../telomere/length/length.smk"
    config: telomere_ref_config
use rule telomere_ref_annot from telomere_ref as fiberseq_ref_telomere_ref_annot
use rule assembly_telomere_scan from telomere_ref as fiberseq_ref_assembly_telomere_scan

telomere_regions_ref_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": TEL_REG_DIR,
    "logdir": f"{logdir}/telomere",
    "samples": [genome_name],
    "inputs": {
        "regions": {
            "scan_tsv": {genome_name: SCAN_TSV},
        },
    },
    "Procedure": {},
    "Params": {"telomere": {
        "regions": {
            "subtelomere": int(tel_cfg.get("subtelomere") or 100000),
            "min_len": int(tel_cfg.get("telomere_min_len") or 1000),
        },
    }},
}
module telomere_regions_ref:
    snakefile: "../telomere/regions/regions.smk"
    config: telomere_regions_ref_config
use rule regions_telomere from telomere_regions_ref as fiberseq_ref_telomere_regions

rule fiberseq_ref_cen_regions:
    """Dominant centromeric satellite array + flanks per chromosome."""
    input:
        arrays = SAT_ARRAYS,
    output:
        bed = CEN_BED,
    log:
        logdir + "/fiberseq_ref_cen_regions.log"
    params:
        script = ROOT_DIR + "/modules/fiberseq_ref/bin/region_build.py",
        array_class = tel_cfg.get("cen_array_class") or "majorSat",
        flank = int(tel_cfg.get("cen_flank") or 100000),
        min_len = int(tel_cfg.get("cen_min_len") or 100000),
    threads: rule_res("fiberseq_ref_cen_regions").get("threads", 1)
    benchmark: logdir + "/fiberseq_ref_cen_regions.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_ref_cen_regions", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "fiberseq_ref.yaml"
    container:
        sif("fiberseq_ref.yaml", "fiberseq_ref_cen_regions")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_ref_cen_regions", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cen region build at {current_time}")
            os.makedirs(os.path.dirname(str(output.bed)), exist_ok=True)
            script = receipt_script(
                f"fiberseq_ref_cen_regions_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir,
                                        f"fiberseq_ref_cen_regions_{genome_name}.sh")
            cmd = ["python", params.script, "cen",
                   "--arrays", str(input.arrays),
                   "--array-class", str(params.array_class),
                   "--flank", str(params.flank),
                   "--min-len", str(params.min_len),
                   "-o", str(output.bed),
                   "-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during fiberseq_ref_cen_regions: {e}\n")
            raise RuntimeError(
                f"Error occurred during fiberseq_ref_cen_regions: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"fiberseq_ref_cen_regions finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")

rule fiberseq_ref_telocen_regions:
    """Merge telomere and centromere class BEDs into telocen_regions.bed."""
    input:
        telomere = TELOMERE_BED,
        cen = CEN_BED,
        fai = lambda wildcards: _require(genome_cfg.get("fai"),
                                         "genome.fai", "fiberseq_ref"),
    output:
        bed = TELOCEN_BED,
    log:
        logdir + "/fiberseq_ref_telocen_regions.log"
    params:
        script = ROOT_DIR + "/modules/fiberseq_ref/bin/merge_telocen_bed.py",
    threads: rule_res("fiberseq_ref_telocen_regions").get("threads", 1)
    benchmark: logdir + "/fiberseq_ref_telocen_regions.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_ref_telocen_regions", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "fiberseq_ref.yaml"
    container:
        sif("fiberseq_ref.yaml", "fiberseq_ref_telocen_regions")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_ref_telocen_regions", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start telocen merge at {current_time}")
            os.makedirs(os.path.dirname(str(output.bed)), exist_ok=True)
            script = receipt_script(
                f"fiberseq_ref_telocen_regions_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir,
                                        f"fiberseq_ref_telocen_regions_{genome_name}.sh")
            cmd = ["python", params.script,
                   "--telomere-bed", str(input.telomere),
                   "--cen-bed", str(input.cen),
                   "--fai", str(input.fai),
                   "-o", str(output.bed)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during fiberseq_ref_telocen_regions: {e}\n")
            raise RuntimeError(
                f"Error occurred during fiberseq_ref_telocen_regions: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"fiberseq_ref_telocen_regions finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")

rule fiberseq_ref_repeat_universe:
    """Mutually exclusive repeat universe (TE bed + satellite arrays)."""
    input:
        te_bed = lambda wildcards: _require(genome_cfg.get("te_bed"),
                                            "genome.te_bed", "fiberseq_ref"),
        sat_bed = SAT_ARRAYS,
        fai = lambda wildcards: _require(genome_cfg.get("fai"),
                                         "genome.fai", "fiberseq_ref"),
    output:
        bed = REPEAT_UNIVERSE,
    log:
        logdir + "/fiberseq_ref_repeat_universe.log"
    params:
        script = ROOT_DIR + "/modules/fiberseq_ref/bin/build_repeat_universe.py",
    threads: rule_res("fiberseq_ref_repeat_universe").get("threads", 1)
    benchmark: logdir + "/fiberseq_ref_repeat_universe.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_ref_repeat_universe", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "fiberseq_ref.yaml"
    container:
        sif("fiberseq_ref.yaml", "fiberseq_ref_repeat_universe")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_ref_repeat_universe", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start repeat universe build at {current_time}")
            os.makedirs(os.path.dirname(str(output.bed)), exist_ok=True)
            script = receipt_script(
                f"fiberseq_ref_repeat_universe_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir,
                                        f"fiberseq_ref_repeat_universe_{genome_name}.sh")
            cmd = ["python", params.script,
                   "--te-bed", str(input.te_bed),
                   "--sat-bed", str(input.sat_bed),
                   "--fai", str(input.fai),
                   "-o", str(output.bed),
                   "-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during fiberseq_ref_repeat_universe: {e}\n")
            raise RuntimeError(
                f"Error occurred during fiberseq_ref_repeat_universe: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"fiberseq_ref_repeat_universe finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")

rule fiberseq_ref_sat_panel:
    """Centromeric satellite k-mer panel (+ held-out validation)."""
    input:
        rm_out = RM_OUT,
        fasta = lambda wildcards: _require(genome_cfg.get("fasta"),
                                           "genome.fasta", "fiberseq_ref"),
    output:
        panel = PANEL_NPZ,
        validation = PANEL_VALID,
    log:
        logdir + "/fiberseq_ref_sat_panel.log"
    params:
        script = ROOT_DIR + "/modules/fiberseq_ref/bin/build_alphasat_panel.py",
        family_pattern = pan_cfg.get("family_pattern") or [],
        val_locs = pan_cfg.get("val_locs") or "",
        min_heldout = pan_cfg.get("min_heldout_median", 0.10),
        max_unique = pan_cfg.get("max_unique", 0.005),
        max_random = pan_cfg.get("max_random", 0.005),
    threads: rule_res("fiberseq_ref_sat_panel").get("threads", 1)
    benchmark: logdir + "/fiberseq_ref_sat_panel.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_ref_sat_panel", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 64000),
    conda:
        "fiberseq_ref.yaml"
    container:
        sif("fiberseq_ref.yaml", "fiberseq_ref_sat_panel")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_ref_sat_panel", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start satellite panel build at {current_time}")
            os.makedirs(os.path.dirname(str(output.panel)), exist_ok=True)
            script = receipt_script(
                f"fiberseq_ref_sat_panel_{genome_name}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir,
                                        f"fiberseq_ref_sat_panel_{genome_name}.sh")
            if isinstance(params.family_pattern, str):
                fam_pats = [params.family_pattern]
            else:
                fam_pats = list(params.family_pattern)
            cmd = ["python", params.script,
                   "--rm-out", str(input.rm_out),
                   "--ref-fa", str(input.fasta),
                   "--outdir", os.path.dirname(str(output.panel)),
                   "--k", str(PANEL_K),
                   "--panel-name", str(PANEL_NAME),
                   "--min-heldout-median", str(params.min_heldout),
                   "--max-unique", str(params.max_unique),
                   "--max-random", str(params.max_random)]
            for fp in fam_pats:
                cmd += ["--family-pattern", str(fp)]
            if params.val_locs:
                cmd += ["--val-locs", str(params.val_locs)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during fiberseq_ref_sat_panel: {e}\n")
            raise RuntimeError(
                f"Error occurred during fiberseq_ref_sat_panel: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"fiberseq_ref_sat_panel finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")
