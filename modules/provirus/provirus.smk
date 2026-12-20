include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
sample_bams = config.get("sample_bams", {}) or {}

rmsk_gtf = config.get("rmsk_gtf")
mm10_fasta = config.get("mm10_fasta")
t2t_fasta = config.get("t2t_fasta")
lifted_bed = config.get("lifted_bed")
te_lib = config.get("te_lib")

# 指令派生名(读点写全嵌套路径, 变量名 = config 原名)
_formats = (config.get("Params", {}).get("provirus", {}).get("formats")
            or ["png", "svg"])
per_copy_tsv = config.get("Params", {}).get("provirus", {}).get("per_copy_tsv")
_loci_tsv = config.get("Params", {}).get("provirus", {}).get("loci_tsv")
_int_family = config.get("Params", {}).get("provirus", {}).get("int_family")
gene_map = config.get("Params", {}).get("provirus", {}).get("gene_map")
# 指令派生名(读点写全嵌套路径, 变量名 = config 原名)
_CONSENSUS_ASSETS = os.path.join(ROOT_DIR, "modules", "provirus",
                                 "assests")
_CONSENSUS_MAP = {}
with open(os.path.join(_CONSENSUS_ASSETS, "consensus_map.tsv")) as _fh:
    for _ln in _fh:
        if _ln.startswith("#") or not _ln.strip():
            continue
        _f, _l, _c = _ln.rstrip("\n").split("\t")
        _CONSENSUS_MAP[_f] = (_l, _c)
_MAP_ENTRY = _CONSENSUS_MAP.get(_int_family)
_gene_map_resolved = gene_map or (
    os.path.join(_CONSENSUS_ASSETS, "gene_maps", f"{_int_family}.tsv")
    if os.path.exists(os.path.join(_CONSENSUS_ASSETS, "gene_maps",
                                   f"{_int_family}.tsv")) else None)
_has_gene_map = bool(_gene_map_resolved)
te_lib_resolved = config.get("te_lib") or (
    _MAP_ENTRY[0] if _MAP_ENTRY else None)
consensus_id_resolved = (
    config.get("Params", {}).get("provirus", {}).get("consensus_id")
    or (_MAP_ENTRY[1] if _MAP_ENTRY else None))


rule provirus_loci:
    """Two entries: load loci from the configured loci list TSV
    (Params.provirus.loci_tsv), or — when no loci list is given — derive
    family-wide near-complete provirus loci from the rmsk GTF using the
    ltr_family/int_family pair (family-pair entry)."""
    input:
        loci_tsv = ([_loci_tsv] if _loci_tsv else []),
        rmsk = lambda wildcards: _require(rmsk_gtf, "rmsk_gtf", tool="provirus"),
        per_copy = ([per_copy_tsv] if per_copy_tsv else []),
    output:
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
        flanks = outdir + "/provirus_flanks.bed",
    log:
        logdir + "/provirus/provirus_loci.log"
    threads: rule_res("provirus_loci").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_loci.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_loci", attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_loci")
    params:
        script_load = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                                   "load_loci.py"),
        script_derive = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                                     "derive_loci.py"),
        int_family = config.get("Params", {}).get("provirus", {}).get("int_family"),
        ltr_family = config.get("Params", {}).get("provirus", {}).get("ltr_family"),
        min_int_bp = config.get("Params", {}).get("provirus", {}).get("min_int_bp", 5000),
        cluster_gap = config.get("Params", {}).get("provirus", {}).get("cluster_gap", 1000),
        solo_copies = config.get("Params", {}).get("provirus", {}).get("solo_copies") or [],
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_loci", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_loci at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_loci_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_loci.sh")
            if _loci_tsv:
                cmd = [
                    "python", params.script_load,
                    "--loci-tsv", str(input.loci_tsv[0]),
                    "--rmsk-gtf", str(input.rmsk),
                    "--int-family", str(params.int_family),
                    "--out-loci", str(output.loci),
                    "--out-names", str(output.names),
                    "--out-flanks", str(output.flanks),
                ]
                if input.per_copy:
                    cmd += ["--per-copy-tsv", str(input.per_copy[0])]
            else:
                if not params.ltr_family:
                    raise RuntimeError(
                        "provirus needs either Params.provirus.loci_tsv "
                        "(candidate entry) or Params.provirus.ltr_family "
                        "+ int_family (family-pair entry)")
                cmd = [
                    "python", params.script_derive,
                    "--rmsk-gtf", str(input.rmsk),
                    "--ltr-family", str(params.ltr_family),
                    "--int-family", str(params.int_family),
                    "--min-int-bp", str(params.min_int_bp),
                    "--cluster-gap", str(params.cluster_gap),
                    "--out-loci", str(output.loci),
                    "--out-names", str(output.names),
                    "--out-flanks", str(output.flanks),
                ]
                if input.per_copy:
                    cmd += ["--per-copy-tsv", str(input.per_copy[0])]
                if params.solo_copies:
                    cmd += ["--solo-copies",
                            ",".join(str(c) for c in params.solo_copies)]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_loci: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_loci: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_loci finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_bridge:
    """Bridge locus coordinates to the fiber-alignment assembly via flank
    megablast (makeblastdb + blastn inside the blast SIF)."""
    input:
        flanks = outdir + "/provirus_flanks.bed",
        loci = outdir + "/provirus_loci.tsv",
        mm10_fasta = lambda wildcards: _require(mm10_fasta, "mm10_fasta", tool="provirus"),
        t2t_fasta = lambda wildcards: _require(t2t_fasta, "t2t_fasta", tool="provirus"),
        lifted = ([lifted_bed] if lifted_bed else []),
    output:
        t2t = outdir + "/provirus_loci_t2t.tsv",
    log:
        logdir + "/provirus/provirus_bridge.log"
    threads: rule_res("provirus_bridge").get("threads", 8)
    benchmark: logdir + "/provirus/provirus_bridge.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_bridge", input_size=input_size_named(input, "loci"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_blast")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "resolve_t2t.py"),
        tmpdir = outdir + "/tmp/bridge",
        int_family = config.get("Params", {}).get("provirus", {}).get("int_family"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_bridge", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_bridge at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_bridge_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_bridge.sh")
            cmd = [
                "python", params.script,
                "--flanks-bed", str(input.flanks),
                "--mm10-fasta", str(input.mm10_fasta),
                "--t2t-fasta", str(input.t2t_fasta),
                "--loci-tsv", str(input.loci),
                "--out-tsv", str(output.t2t),
                "--tmpdir", params.tmpdir,
                "--blast-threads", str(threads),
                "--int-family", str(params.int_family),
            ]
            if input.lifted:
                cmd += ["--lifted-bed", str(input.lifted[0])]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_bridge: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_bridge: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_bridge finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_reads:
    """Assess per-locus fiber coverage per sample (spanning/complete)."""
    input:
        t2t = outdir + "/provirus_loci_t2t.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        reads = outdir + "/provirus_fiber_reads.tsv",
        molecules = outdir + "/provirus_spanning_molecules.tsv",
    log:
        logdir + "/provirus/provirus_reads.log"
    threads: rule_res("provirus_reads").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_reads.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_reads", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_reads")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "assess_fiber_reads.py"),
        sample_bams = sample_bams,
        flank_pad = config.get("Params", {}).get("provirus", {}).get("flank_pad", 500),
        fetch_pad = config.get("Params", {}).get("provirus", {}).get("fetch_pad", 2000),
        sample_notes = config.get("Params", {}).get("provirus", {}).get("sample_notes"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_reads", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_reads at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_reads_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_reads.sh")
            cmd = [
                "python", params.script,
                "--loci-tsv", str(input.t2t),
                "--sample-bams", json.dumps(params.sample_bams),
                "--out-tsv", str(output.reads),
                "--out-molecules", str(output.molecules),
            ]
            if params.flank_pad:
                cmd += ["--flank-pad", str(params.flank_pad)]
            if params.fetch_pad:
                cmd += ["--fetch-pad", str(params.fetch_pad)]
            if params.sample_notes:
                cmd += ["--sample-notes", json.dumps(params.sample_notes)]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_reads: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_reads: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_reads finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_fiber:
    """Figure 1: per-locus fiber validation (coverage matrix + per-molecule
    coverage)."""
    input:
        reads = outdir + "/provirus_fiber_reads.tsv",
        molecules = outdir + "/provirus_spanning_molecules.tsv",
        names = outdir + "/provirus_locus_names.tsv",
    output:
        figures = [outdir + "/provirus_fiber_validation." + fmt
                   for fmt in _formats],
    log:
        logdir + "/provirus/provirus_fiber.log"
    threads: rule_res("provirus_fiber").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_fiber.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_fiber", attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_fiber")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "plot_fiber_validation.py"),
        dpi = config.get("Params", {}).get("provirus", {}).get("dpi", 300),
        sample_order = config.get("Params", {}).get("provirus", {}).get("sample_order"),
        sample_label = config.get("Params", {}).get("provirus", {}).get("sample_label"),
        figure_annotations = config.get("Params", {}).get("provirus", {}).get("figure_annotations"),
        formats = _formats,
        int_family = config.get("Params", {}).get("provirus", {}).get("int_family"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_fiber", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_fiber at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_fiber_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_fiber.sh")
            cmd = [
                "python", params.script,
                "--reads-tsv", str(input.reads),
                "--molecules-tsv", str(input.molecules),
                "--out-prefix", script_dir + "/provirus_fiber_validation",
                "--names-tsv", str(input.names),
                "--int-family", str(params.int_family),
                "--dpi", str(params.dpi),
            ]
            if params.sample_order:
                cmd += ["--sample-order",
                        ",".join(str(s) for s in params.sample_order)]
            if params.sample_label:
                cmd += ["--sample-label", json.dumps(params.sample_label)]
            if params.figure_annotations:
                cmd += ["--annotate", json.dumps(params.figure_annotations)]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_fiber: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_fiber: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_fiber finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_orf:
    """Grade consensus ORF blocks per locus (int concat vs famdb consensus,
    blastn inside the blast SIF)."""
    input:
        loci = outdir + "/provirus_loci.tsv",
        rmsk = lambda wildcards: _require(rmsk_gtf, "rmsk_gtf", tool="provirus"),
        te_lib = lambda wildcards: _require(
            te_lib_resolved, "te_lib (or assests/consensus_map.tsv for "
            + str(_int_family) + ")", tool="provirus"),
        gene_map = ([_gene_map_resolved] if _gene_map_resolved else []),
        mm10_fasta = lambda wildcards: _require(mm10_fasta, "mm10_fasta", tool="provirus"),
    output:
        orf = outdir + "/provirus_orf_completeness.tsv",
    log:
        logdir + "/provirus/provirus_orf.log"
    threads: rule_res("provirus_orf").get("threads", 8)
    benchmark: logdir + "/provirus/provirus_orf.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_orf", input_size=input_size_named(input, "loci"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_blast")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "assess_orf.py"),
        tmpdir = outdir + "/tmp/orf",
        consensus_id = consensus_id_resolved,
        int_family = config.get("Params", {}).get("provirus", {}).get("int_family"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_orf", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_orf at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_orf_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_orf.sh")
            cmd = [
                "python", params.script,
                "--loci-tsv", str(input.loci),
                "--rmsk-gtf", str(input.rmsk),
                "--te-lib", str(input.te_lib),
                "--consensus-id", str(params.consensus_id),
                *(["--gene-map", str(input.gene_map[0])]
                  if input.gene_map else []),
                "--int-family", str(params.int_family),
                "--mm10-fasta", str(input.mm10_fasta),
                "--out-tsv", str(output.orf),
                "--tmpdir", params.tmpdir,
            ]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_orf: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_orf: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_orf finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_damage:
    """Figure 2: gene-level damage table + consensus anatomy figure."""
    input:
        orf = outdir + "/provirus_orf_completeness.tsv",
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
        gene_map = ([_gene_map_resolved] if _gene_map_resolved else []),
    output:
        table = (outdir + "/provirus_gene_damage.tsv"
                 if _has_gene_map else []),
        figures = ([outdir + "/provirus_gene_damage." + fmt
                    for fmt in _formats] if _has_gene_map else []),
    log:
        logdir + "/provirus/provirus_damage.log"
    threads: rule_res("provirus_damage").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_damage.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_damage", attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_damage")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "map_gene_damage.py"),
        dpi = config.get("Params", {}).get("provirus", {}).get("dpi", 300),
        formats = _formats,
        int_family = _int_family,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_damage", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_damage at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_damage_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_damage.sh")
            cmd = [
                "python", params.script,
                "--orf-tsv", str(input.orf),
                "--loci-tsv", str(input.loci),
                "--names-tsv", str(input.names),
                "--out-tsv", str(output.table),
                "--out-prefix", script_dir + "/provirus_gene_damage",
                "--int-family", str(params.int_family),
                "--dpi", str(params.dpi),
            ]
            if input.gene_map:
                cmd += ["--gene-map", str(input.gene_map[0])]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_damage: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_damage: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_damage finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_elements:
    """Figure 3: real rmsk element structure of every locus (per-locus
    offsets, family-colored boxes)."""
    input:
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
        rmsk = lambda wildcards: _require(rmsk_gtf, "rmsk_gtf", tool="provirus"),
    output:
        table = outdir + "/provirus_element_structure.tsv",
        figures = [outdir + "/provirus_element_structure." + fmt
                   for fmt in _formats],
    log:
        logdir + "/provirus/provirus_elements.log"
    threads: rule_res("provirus_elements").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_elements.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_elements", attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_elements")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "plot_element_structure.py"),
        dpi = config.get("Params", {}).get("provirus", {}).get("dpi", 300),
        int_family = config.get("Params", {}).get("provirus", {}).get("int_family"),
        formats = _formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_elements", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_elements at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"provirus_elements_{current_time}.sh")
            plain_script = os.path.join(script_dir, "provirus_elements.sh")
            cmd = [
                "python", params.script,
                "--loci-tsv", str(input.loci),
                "--names-tsv", str(input.names),
                "--rmsk-gtf", str(input.rmsk),
                "--out-tsv", str(output.table),
                "--out-prefix", script_dir + "/provirus_element_structure",
                "--int-family", str(params.int_family),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_elements: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_elements: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_elements finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_result:
    """Panel rule: aggregate this module's deliverables as the node.py
    registration point (modules.md 收尾规则)."""

    input:
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
        flanks = outdir + "/provirus_flanks.bed",
        t2t = outdir + "/provirus_loci_t2t.tsv",
        reads = outdir + "/provirus_fiber_reads.tsv",
        molecules = outdir + "/provirus_spanning_molecules.tsv",
        fiber_figures = [outdir + "/provirus_fiber_validation." + fmt
                         for fmt in _formats],
        orf = outdir + "/provirus_orf_completeness.tsv",
        damage_table = (outdir + "/provirus_gene_damage.tsv"
                        if _has_gene_map else []),
        damage_figures = ([outdir + "/provirus_gene_damage." + fmt
                           for fmt in _formats] if _has_gene_map else []),
        elements_table = outdir + "/provirus_element_structure.tsv",
        elements_figures = [outdir + "/provirus_element_structure." + fmt
                            for fmt in _formats],
