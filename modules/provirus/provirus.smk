include: "../common/common.smk"

import re  # noqa: E402  (common.smk 未导入而本模块需要的包)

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
te_lib_resolved = config.get("te_lib") or (
    _MAP_ENTRY[0] if _MAP_ENTRY else None)
consensus_id_resolved = (
    config.get("Params", {}).get("provirus", {}).get("consensus_id")
    or (_MAP_ENTRY[1] if _MAP_ENTRY else None))


# 指令派生名(读点写全嵌套路径, 变量名 = config 原名)
allele_structure_loci = [str(x) for x in (
    ((config.get("Params", {}).get("provirus", {}).get("allele_structure") or {}))
    .get("loci") or [])]
allele_structure_full_provirus_fasta = (
    ((config.get("Params", {}).get("provirus", {}).get("allele_structure") or {}))
    .get("full_provirus_fasta"))
allele_structure_full_provirus_gene_map = (
    ((config.get("Params", {}).get("provirus", {}).get("allele_structure") or {}))
    .get("full_provirus_gene_map"))
allele_ref_fasta = allele_structure_full_provirus_fasta or (
    outdir + f"/alleles/reference/{_int_family}_full_provirus.fa")
allele_ref_gene_map = allele_structure_full_provirus_gene_map or (
    outdir + f"/alleles/reference/{_int_family}_full_provirus.gene_map.tsv")
allele_locus_constraint = ("|".join(re.escape(x)
                                    for x in allele_structure_loci) or "(?!)")
allele_sample_constraint = ("|".join(re.escape(str(x)) for x in sample_bams)
                            or "(?!)")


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


def allele_score_inputs(wildcards):
    """Declare every input of the allele structure scoring of one locus."""
    return {
        "windows": [outdir + f"/alleles/{wildcards.locus}/{s}.windows.fa"
                    for s in sample_bams],
        "alleles": [outdir + f"/alleles/{wildcards.locus}/{s}.windows.tsv"
                    for s in sample_bams],
        "ref": allele_ref_fasta,
        "gene_map": allele_ref_gene_map,
    }


def allele_plot_inputs(wildcards):
    """Declare every input of the allele structure figure of one locus."""
    return {
        "structure": outdir + f"/alleles/{wildcards.locus}/"
                              f"provirus_allele_structure.tsv",
        "blocks": outdir + f"/alleles/{wildcards.locus}/"
                           f"provirus_allele_blocks.tsv",
        "gene_map": allele_ref_gene_map,
    }


rule provirus_allele_reference:
    """Build the default full-provirus reference of the int family."""
    input:
        te_lib = lambda wildcards: _require(
            te_lib_resolved,
            "te_lib (or assests/consensus_map.tsv for the int family)",
            tool="provirus"),
        gene_map = lambda wildcards: _require(
            _gene_map_resolved,
            "Params.provirus.gene_map (or assests/gene_maps/<int_family>.tsv)",
            tool="provirus"),
    output:
        fasta = outdir + f"/alleles/reference/{_int_family}"
                         f"_full_provirus.fa",
        gene_map = outdir + f"/alleles/reference/{_int_family}"
                            f"_full_provirus.gene_map.tsv",
    log:
        logdir + "/provirus/provirus_allele_reference.log"
    threads: rule_res("provirus_allele_reference").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_allele_reference.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_reference",
            input_size=input_size_named(input, "te_lib"),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_allele_reference")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "build_family_reference.py"),
        int_consensus_id = consensus_id_resolved,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_reference",
                                   log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info("Start provirus_allele_reference at "
                             f"{current_time}")
            ref_dir = os.path.dirname(str(output.fasta))
            os.makedirs(ref_dir, exist_ok=True)
            script_path = receipt_script(
                f"provirus_allele_reference_{current_time}.sh")
            plain_script = os.path.join(ref_dir,
                                        "provirus_allele_reference.sh")
            cmd = [
                "python", params.script,
                "--te-lib", str(input.te_lib),
                "--int-consensus-id", str(params.int_consensus_id),
                "--gene-map", str(input.gene_map),
                "--out-fasta", str(output.fasta),
                "--out-gene-map", str(output.gene_map),
            ]
            with open(script_path, "w") as fh:
                fh.write("#!/bin/bash\nset -euo pipefail\n")
                fh.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error("Error occurred during "
                              f"provirus_allele_reference: {e}\n")
            raise RuntimeError("Error occurred during "
                               f"provirus_allele_reference: {e}, you can "
                               f"check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_reference finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_allele_reads:
    """Extract the primary reads of one locus from one sample's BAM."""
    input:
        loci = outdir + "/provirus_loci_t2t.tsv",
        bam = lambda wildcards: _require(
            sample_bams.get(wildcards.sample),
            f"sample_bams[{wildcards.sample}]", tool="provirus"),
    output:
        reads = outdir + "/alleles/{locus}/{sample}.reads.fa",
        tsv = outdir + "/alleles/{locus}/{sample}.reads.tsv",
    wildcard_constraints:
        locus = allele_locus_constraint,
        sample = allele_sample_constraint,
    log:
        logdir + "/provirus/provirus_allele_reads.{locus}.{sample}.log"
    threads: rule_res("provirus_allele_reads").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_allele_reads.{locus}.{sample}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_reads", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_allele_reads")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "extract_allele_reads.py"),
        fetch_pad = (((config.get("Params", {}).get("provirus", {})
                     .get("allele_structure") or {})).get("fetch_pad", 5000)),
        flank = (((config.get("Params", {}).get("provirus", {})
                 .get("allele_structure") or {})).get("flank", 500)),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_reads", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_allele_reads for "
                             f"{wildcards.locus} / {wildcards.sample} at "
                             f"{current_time}")
            sample_outdir = os.path.dirname(str(output.reads))
            os.makedirs(sample_outdir, exist_ok=True)
            script_path = receipt_script(
                f"provirus_allele_reads_{wildcards.locus}_"
                f"{wildcards.sample}_{current_time}.sh")
            plain_script = os.path.join(
                sample_outdir, f"provirus_allele_reads_{wildcards.sample}.sh")
            cmd = [
                "python", params.script,
                "--loci-tsv", str(input.loci),
                "--locus-id", wildcards.locus,
                "--bam", str(input.bam),
                "--sample", wildcards.sample,
                "--fetch-pad", str(params.fetch_pad),
                "--flank", str(params.flank),
                "--out-fasta", str(output.reads),
                "--out-tsv", str(output.tsv),
            ]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_allele_reads: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_allele_reads: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_reads finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_allele_assembly:
    """Assemble the reads of one locus in one sample with hifiasm."""
    input:
        reads = outdir + "/alleles/{locus}/{sample}.reads.fa",
    output:
        contigs = outdir + "/alleles/{locus}/{sample}.p_ctg.fa",
    wildcard_constraints:
        locus = allele_locus_constraint,
        sample = allele_sample_constraint,
    log:
        logdir + "/provirus/provirus_allele_assembly.{locus}.{sample}.log"
    threads: rule_res("provirus_allele_assembly").get("threads", 16)
    benchmark: logdir + "/provirus/provirus_allele_assembly.{locus}.{sample}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_assembly",
            input_size=input_size_named(input, "reads"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_blast")
    params:
        prefix = lambda wildcards: outdir + "/tmp/allele_assembly/" + wildcards.locus + "/" + wildcards.sample,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_assembly", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_allele_assembly for "
                             f"{wildcards.locus} / {wildcards.sample} at "
                             f"{current_time}")
            sample_outdir = os.path.dirname(str(output.contigs))
            os.makedirs(sample_outdir, exist_ok=True)
            os.makedirs(os.path.dirname(params.prefix), exist_ok=True)
            script_path = receipt_script(
                f"provirus_allele_assembly_{wildcards.locus}_"
                f"{wildcards.sample}_{current_time}.sh")
            plain_script = os.path.join(
                sample_outdir,
                f"provirus_allele_assembly_{wildcards.sample}.sh")
            cmd = [
                "hifiasm", "-o", params.prefix, "-t", str(threads), "-l0",
                str(input.reads),
            ]
            gfa = params.prefix + ".bp.p_ctg.gfa"
            to_fasta = (f"awk '/^S/{{print \">\"$2\"\\n\"$3}}' "
                        f"{shlex.quote(gfa)} > {shlex.quote(str(output.contigs))}")
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
                f.write(to_fasta + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd)
                             + " && " + to_fasta)
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_allele_assembly: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_allele_assembly: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_assembly finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_allele_windows:
    """Call the assembled allele windows of one locus in one sample."""
    input:
        loci = outdir + "/provirus_loci_t2t.tsv",
        contigs = outdir + "/alleles/{locus}/{sample}.p_ctg.fa",
        t2t_fasta = lambda wildcards: _require(t2t_fasta, "t2t_fasta",
                                               tool="provirus"),
    output:
        query = outdir + "/alleles/{locus}/{sample}.locus_query.fa",
        windows = outdir + "/alleles/{locus}/{sample}.windows.fa",
        tsv = outdir + "/alleles/{locus}/{sample}.windows.tsv",
    wildcard_constraints:
        locus = allele_locus_constraint,
        sample = allele_sample_constraint,
    log:
        logdir + "/provirus/provirus_allele_windows.{locus}.{sample}.log"
    threads: rule_res("provirus_allele_windows").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_allele_windows.{locus}.{sample}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_windows",
            input_size=input_size_named(input, "contigs"),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_blast")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "call_allele_windows.py"),
        query_pad = (((config.get("Params", {}).get("provirus", {})
                     .get("allele_structure") or {})).get("query_pad", 1000)),
        min_len = (((config.get("Params", {}).get("provirus", {})
                   .get("allele_structure") or {})).get("min_len")),
        min_len_frac = (((config.get("Params", {}).get("provirus", {})
                         .get("allele_structure") or {}))
                        .get("min_len_frac", 0.8)),
        min_pident = (((config.get("Params", {}).get("provirus", {})
                      .get("allele_structure") or {})).get("min_pident", 99.0)),
        pad = (((config.get("Params", {}).get("provirus", {})
               .get("allele_structure") or {})).get("pad", 1500)),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_windows", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_allele_windows for "
                             f"{wildcards.locus} / {wildcards.sample} at "
                             f"{current_time}")
            sample_outdir = os.path.dirname(str(output.windows))
            os.makedirs(sample_outdir, exist_ok=True)
            script_path = receipt_script(
                f"provirus_allele_windows_{wildcards.locus}_"
                f"{wildcards.sample}_{current_time}.sh")
            plain_script = os.path.join(
                sample_outdir,
                f"provirus_allele_windows_{wildcards.sample}.sh")
            cmd = [
                "python", params.script,
                "--loci-tsv", str(input.loci),
                "--locus-id", wildcards.locus,
                "--t2t-fasta", str(input.t2t_fasta),
                "--contigs", str(input.contigs),
                "--sample", wildcards.sample,
                "--query-pad", str(params.query_pad),
                *(["--min-len", str(params.min_len)]
                  if params.min_len is not None else []),
                "--min-len-frac", str(params.min_len_frac),
                "--min-pident", str(params.min_pident),
                "--pad", str(params.pad),
                "--out-query", str(output.query),
                "--out-fasta", str(output.windows),
                "--out-tsv", str(output.tsv),
            ]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_allele_windows: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_allele_windows: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_windows finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_allele_score:
    """Score the assembled alleles of one locus against the full provirus."""
    input:
        unpack(allele_score_inputs),
    output:
        query = outdir + "/alleles/{locus}/allele_windows.fa",
        blast = outdir + "/alleles/{locus}/allele_windows_vs_provirus.blast.tsv",
        structure = outdir + "/alleles/{locus}/provirus_allele_structure.tsv",
        blocks = outdir + "/alleles/{locus}/provirus_allele_blocks.tsv",
    wildcard_constraints:
        locus = allele_locus_constraint,
    log:
        logdir + "/provirus/provirus_allele_score.{locus}.log"
    threads: rule_res("provirus_allele_score").get("threads", 4)
    benchmark: logdir + "/provirus/provirus_allele_score.{locus}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_score",
            input_size=input_size_named(input, "ref"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_blast")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "score_allele_structure.py"),
        blast_extra = (((config.get("Params", {}).get("provirus", {})
                       .get("allele_structure") or {})).get("blast_extra", "")),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_score", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_allele_score for "
                             f"{wildcards.locus} at {current_time}")
            sample_outdir = os.path.dirname(str(output.structure))
            os.makedirs(sample_outdir, exist_ok=True)
            script_path = receipt_script(
                f"provirus_allele_score_{wildcards.locus}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir,
                                        "provirus_allele_score.sh")
            cmd = ["python", params.script]
            for path in input.windows:
                cmd += ["--query-fasta", str(path)]
            for path in input.alleles:
                cmd += ["--alleles-tsv", str(path)]
            cmd += [
                "--ref-fasta", str(input.ref),
                "--gene-map", str(input.gene_map),
                "--out-query", str(output.query),
                "--out-blast", str(output.blast),
                "--out-tsv", str(output.structure),
                "--out-blocks", str(output.blocks),
            ]
            if params.blast_extra:
                cmd += ["--blast-extra", str(params.blast_extra)]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_allele_score: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_allele_score: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_score finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_allele_plot:
    """Draw the read-assembled allele structure figure of one locus."""
    input:
        unpack(allele_plot_inputs),
    output:
        figures = [outdir + "/alleles/{locus}/provirus_allele_structure." + fmt
                   for fmt in _formats],
    wildcard_constraints:
        locus = allele_locus_constraint,
    log:
        logdir + "/provirus/provirus_allele_plot.{locus}.log"
    threads: rule_res("provirus_allele_plot").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_allele_plot.{locus}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_plot",
            input_size=input_size_named(input, "structure"),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_allele_plot")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "plot_allele_structure.py"),
        dpi = config.get("Params", {}).get("provirus", {}).get("dpi", 300),
        title = (((config.get("Params", {}).get("provirus", {})
                 .get("allele_structure") or {})).get("title", "")),
        subtitle = (((config.get("Params", {}).get("provirus", {})
                    .get("allele_structure") or {})).get("subtitle", "")),
        note = (((config.get("Params", {}).get("provirus", {})
                .get("allele_structure") or {})).get("note", "")),
        block_label = (((config.get("Params", {}).get("provirus", {})
                       .get("allele_structure") or {})).get("block_label")
                       or "aligned block (blastn)"),
        formats = _formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_plot", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_allele_plot for "
                             f"{wildcards.locus} at {current_time}")
            sample_outdir = os.path.dirname(str(output.figures[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script_path = receipt_script(
                f"provirus_allele_plot_{wildcards.locus}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir,
                                        "provirus_allele_plot.sh")
            out_prefix = os.path.splitext(str(output.figures[0]))[0]
            cmd = [
                "python", params.script,
                "--structure-tsv", str(input.structure),
                "--blocks-tsv", str(input.blocks),
                "--gene-map", str(input.gene_map),
                "--out-prefix", out_prefix,
                "--locus-id", wildcards.locus,
                "--block-label", str(params.block_label),
                "--dpi", str(params.dpi),
            ]
            for flag, value in (("--title", params.title),
                                ("--subtitle", params.subtitle),
                                ("--note", params.note)):
                if value:
                    cmd += [flag, str(value)]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during provirus_allele_plot: {e}\n")
            raise RuntimeError(f"Error occurred during provirus_allele_plot: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_plot finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule provirus_allele_result:
    """Merge the per-locus allele tables into the task-level deliverables."""
    input:
        structure = [outdir + f"/alleles/{locus}/provirus_allele_structure.tsv"
                     for locus in allele_structure_loci],
        blocks = [outdir + f"/alleles/{locus}/provirus_allele_blocks.tsv"
                  for locus in allele_structure_loci],
        figures = [outdir + f"/alleles/{locus}/provirus_allele_structure.{fmt}"
                   for locus in allele_structure_loci for fmt in _formats],
    output:
        structure = outdir + "/provirus_allele_structure.tsv",
        blocks = outdir + "/provirus_allele_blocks.tsv",
    log:
        logdir + "/provirus/provirus_allele_result.log"
    threads: rule_res("provirus_allele_result").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_allele_result.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_allele_result", attempt=attempt).get("mem_mb", 2000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_allele_result")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "merge_allele_structure.py"),
        loci = list(allele_structure_loci),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("provirus_allele_result", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start provirus_allele_result at {current_time}")
            script_path = receipt_script(
                f"provirus_allele_result_{current_time}.sh")
            plain_script = os.path.join(outdir, "provirus_allele_result.sh")
            cmd = ["python", params.script]
            for locus, path in zip(params.loci, input.structure):
                cmd += ["--structure", str(locus), str(path)]
            for locus, path in zip(params.loci, input.blocks):
                cmd += ["--blocks", str(locus), str(path)]
            cmd += ["--out-structure", str(output.structure),
                    "--out-blocks", str(output.blocks)]
            with open(script_path, "w") as fh:
                fh.write("#!/bin/bash\nset -euo pipefail\n")
                fh.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error("Error occurred during provirus_allele_result: "
                              f"{e}\n")
            raise RuntimeError("Error occurred during provirus_allele_result: "
                               f"{e}, you can check the log file {log_path} "
                               f"for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"provirus_allele_result finished at "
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
        allele_structure = (expand(
            outdir + "/alleles/{locus}/provirus_allele_structure.tsv",
            locus=allele_structure_loci)
            + expand(outdir + "/alleles/{locus}/provirus_allele_blocks.tsv",
                     locus=allele_structure_loci)
            if allele_structure_loci else []),
        allele_figures = (expand(
            outdir + "/alleles/{locus}/provirus_allele_structure.{fmt}",
            locus=allele_structure_loci, fmt=_formats)
            if allele_structure_loci else []),
        allele_merged = [outdir + "/provirus_allele_structure.tsv",
                         outdir + "/provirus_allele_blocks.tsv"],
        elements_table = outdir + "/provirus_element_structure.tsv",
        elements_figures = [outdir + "/provirus_element_structure." + fmt
                            for fmt in _formats],