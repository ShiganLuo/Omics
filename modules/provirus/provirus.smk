include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
samples = config.get("samples", [])
sample_bams = config.get("sample_bams", {}) or {}

p = config.get("Params", {}).get("provirus", {})
rmsk_gtf = config.get("rmsk_gtf")
mm10_fasta = config.get("mm10_fasta")
t2t_fasta = config.get("t2t_fasta")
lifted_bed = config.get("lifted_bed")
te_lib = config.get("te_lib")

_formats = p.get("formats") or ["png", "svg"]
if isinstance(_formats, str):
    _formats = [_formats]
_solo_copies = p.get("solo_copies") or []
if isinstance(_solo_copies, str):
    _solo_copies = [_solo_copies]


def _optional(path):
    """Optional-file pattern #1: join only when configured."""
    return [path] if path else []



def _exec_provirus(rule, script, sif, log_path, outdir, outputs, cmd,
                    threads):
    """Standard run-block body: dual-write receipt, execute inside the
    module SIF, SCRIPT_ONLY placeholder handling, structured logging."""
    open(log_path, "a").close()
    rule_logger = setup_logger(rule, log_file=log_path)
    start_ts = time.time()
    try:
        current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
        rule_logger.info(f"Start {rule} at {current_time}")
        os.makedirs(outdir, exist_ok=True)
        script_path = receipt_script(f"{rule}_{current_time}.sh")
        plain_script = os.path.join(outdir, f"{rule}.sh")
        full_cmd = ["apptainer", "exec", "--bind", "/data/16T", sif,
                    "python", script] + [str(c) for c in cmd]
        with open(script_path, "w") as f:
            f.write("#!/bin/bash\nset -euo pipefail\n")
            f.write(f"export OMP_NUM_THREADS={threads}\n")
            f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
            f.write(f"export MKL_NUM_THREADS={threads}\n")
            f.write(f"export NUMBA_NUM_THREADS={threads}\n")
            f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
            f.write(" ".join(shlex.quote(str(x)) for x in full_cmd) + "\n")
        rule_logger.info("Executing: " + " ".join(str(x) for x in full_cmd))
        shutil.copyfile(script_path, plain_script)
        if SCRIPT_ONLY:
            script_only_touch(outputs)
        else:
            import subprocess as _sp
            rc = _sp.call(f"bash {shlex.quote(plain_script)} >> "
                          f"{shlex.quote(log_path)} 2>&1", shell=True)
            if rc != 0:
                raise RuntimeError(f"{rule} failed with rc={rc}, "
                                   f"see {log_path}")
    except Exception as e:
        rule_logger.error(f"Error occurred during {rule}: {e}\n")
        raise RuntimeError(f"Error occurred during {rule}: {e}, you can "
                           f"check the log file {log_path} for more "
                           f"details.\n")
    finally:
        elapsed = time.time() - start_ts
        rule_logger.info(f"{rule} finished at "
                         f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())}"
                         f" (elapsed {elapsed:.1f}s)")


rule provirus_loci:
    """Derive near-complete provirus loci from the annotation-side rmsk GTF."""
    input:
        rmsk = _require(rmsk_gtf, "rmsk_gtf", tool="provirus"),
        per_copy = _optional(p.get("per_copy_tsv")),
    output:
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
        flanks = outdir + "/provirus_flanks.bed",
    log:
        logdir + "/provirus/provirus_loci.log"
    threads: rule_res("provirus_loci").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_loci.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_loci", attempt=attempt).get("mem_mb", 4000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_loci")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "derive_loci.py"),
        sif_path = sif("provirus.yaml", "provirus_loci"),
    run:
        _exec_provirus(
            rule="provirus_loci", script=params.script, sif=params.sif_path,
            log_path=str(log), outdir=outdir, outputs=[output.loci,
                                                       output.names,
                                                       output.flanks],
            cmd=[
                "--rmsk-gtf", str(input.rmsk),
                "--ltr-family", str(p.get("ltr_family")),
                "--int-family", str(p.get("int_family")),
                "--min-int-bp", str(p.get("min_int_bp", 5000)),
                "--cluster-gap", str(p.get("cluster_gap", 1000)),
                "--out-loci", str(output.loci),
                "--out-names", str(output.names),
                "--out-flanks", str(output.flanks),
            ] + (["--per-copy-tsv", str(input.per_copy[0])]
                 if input.per_copy else [])
            + (["--solo-copies", ",".join(_solo_copies)] if _solo_copies
               else []), threads=threads)


rule provirus_bridge:
    """Bridge locus coordinates to the fiber-alignment assembly via flank
    megablast (makeblastdb + blastn inside the blast SIF)."""
    input:
        flanks = outdir + "/provirus_flanks.bed",
        loci = outdir + "/provirus_loci.tsv",
        mm10_fasta = _require(mm10_fasta, "mm10_fasta", tool="provirus"),
        t2t_fasta = _require(t2t_fasta, "t2t_fasta", tool="provirus"),
        lifted = _optional(lifted_bed),
    output:
        t2t = outdir + "/provirus_loci_t2t.tsv",
    log:
        logdir + "/provirus/provirus_bridge.log"
    threads: rule_res("provirus_bridge").get("threads", 8)
    benchmark: logdir + "/provirus/provirus_bridge.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_bridge", input_size=input_size_named(input, "loci"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_bridge")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "resolve_t2t.py"),
        sif_path = sif("provirus.yaml", "provirus_blast"),
        tmpdir = outdir + "/tmp/bridge",
    run:
        _exec_provirus(
            rule="provirus_bridge", script=params.script, sif=params.sif_path,
            log_path=str(log), outdir=outdir, outputs=[output.t2t],
            cmd=[
                "--flanks-bed", str(input.flanks),
                "--mm10-fasta", str(input.mm10_fasta),
                "--t2t-fasta", str(input.t2t_fasta),
                "--loci-tsv", str(input.loci),
                "--out-tsv", str(output.t2t),
                "--tmpdir", params.tmpdir,
                "--blast-threads", str(threads),
                "--ltr-family", str(p.get("ltr_family")),
                "--int-family", str(p.get("int_family")),
            ] + (["--lifted-bed", str(input.lifted[0])] if input.lifted
                 else []), threads=threads)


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
    benchmark: logdir + "/provirus/provirus_reads.benchmark.tsv",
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
        sif_path = sif("provirus.yaml", "provirus_reads"),
    run:
        _exec_provirus(
            rule="provirus_reads", script=params.script, sif=params.sif_path,
            log_path=str(log), outdir=outdir,
            outputs=[output.reads, output.molecules],
            cmd=[
                "--loci-tsv", str(input.t2t),
                "--sample-bams", json.dumps(sample_bams),
                "--out-tsv", str(output.reads),
                "--out-molecules", str(output.molecules),
            ] + (["--flank-pad", str(p.get("flank_pad", 500))]
                 if p.get("flank_pad") else [])
            + (["--fetch-pad", str(p.get("fetch_pad", 2000))]
               if p.get("fetch_pad") else [])
            + (["--sample-notes", json.dumps(p.get("sample_notes"))]
               if p.get("sample_notes") else []), threads=threads)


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
    benchmark: logdir + "/provirus/provirus_fiber.benchmark.tsv",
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
        sif_path = sif("provirus.yaml", "provirus_fiber"),
    run:
        cmd = [
            "--reads-tsv", str(input.reads),
            "--molecules-tsv", str(input.molecules),
            "--out-prefix", outdir + "/provirus_fiber_validation",
            "--names-tsv", str(input.names),
            "--dpi", str(p.get("dpi", 300)),
        ]
        if p.get("sample_order"):
            cmd += ["--sample-order", ",".join(p.get("sample_order"))]
        if p.get("sample_label"):
            cmd += ["--sample-label", json.dumps(p.get("sample_label"))]
        if p.get("figure_annotations"):
            cmd += ["--annotate", json.dumps(p.get("figure_annotations"))]
        for fmt in _formats:
            cmd += ["--format", fmt]
        _exec_provirus(rule="provirus_fiber", script=params.script,
                       sif=params.sif_path, log_path=str(log),
                       outdir=outdir, outputs=list(output.figures), cmd=cmd, threads=threads)


rule provirus_orf:
    """Grade consensus ORF blocks per locus (int concat vs famdb consensus,
    blastn inside the blast SIF)."""
    input:
        loci = outdir + "/provirus_loci.tsv",
        rmsk = _require(rmsk_gtf, "rmsk_gtf", tool="provirus"),
        te_lib = _require(te_lib, "te_lib", tool="provirus"),
        mm10_fasta = _require(mm10_fasta, "mm10_fasta", tool="provirus"),
    output:
        orf = outdir + "/provirus_orf_completeness.tsv",
    log:
        logdir + "/provirus/provirus_orf.log"
    threads: rule_res("provirus_orf").get("threads", 8)
    benchmark: logdir + "/provirus/provirus_orf.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "provirus_orf", input_size=input_size_named(input, "loci"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "provirus.yaml"
    container:
        sif("provirus.yaml", "provirus_orf")
    params:
        script = os.path.join(ROOT_DIR, "modules", "provirus", "bin",
                              "assess_orf.py"),
        sif_path = sif("provirus.yaml", "provirus_blast"),
        tmpdir = outdir + "/tmp/orf",
    run:
        _exec_provirus(
            rule="provirus_orf", script=params.script, sif=params.sif_path,
            log_path=str(log), outdir=outdir, outputs=[output.orf],
            cmd=[
                "--loci-tsv", str(input.loci),
                "--rmsk-gtf", str(input.rmsk),
                "--te-lib", str(input.te_lib),
                "--consensus-id", str(p.get("consensus_id")),
                "--int-family", str(p.get("int_family")),
                "--mm10-fasta", str(input.mm10_fasta),
                "--out-tsv", str(output.orf),
                "--tmpdir", params.tmpdir,
            ], threads=threads)


rule provirus_damage:
    """Figure 2: gene-level damage table + consensus anatomy figure."""
    input:
        orf = outdir + "/provirus_orf_completeness.tsv",
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
    output:
        table = outdir + "/provirus_gene_damage.tsv",
        figures = [outdir + "/provirus_gene_damage." + fmt
                   for fmt in _formats],
    log:
        logdir + "/provirus/provirus_damage.log"
    threads: rule_res("provirus_damage").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_damage.benchmark.tsv",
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
        sif_path = sif("provirus.yaml", "provirus_damage"),
    run:
        cmd = [
            "--orf-tsv", str(input.orf),
            "--loci-tsv", str(input.loci),
            "--names-tsv", str(input.names),
            "--out-tsv", str(output.table),
            "--out-prefix", outdir + "/provirus_gene_damage",
            "--dpi", str(p.get("dpi", 300)),
        ]
        for fmt in _formats:
            cmd += ["--format", fmt]
        _exec_provirus(rule="provirus_damage", script=params.script,
                       sif=params.sif_path, log_path=str(log),
                       outdir=outdir,
                       outputs=[output.table] + list(output.figures),
                       cmd=cmd, threads=threads)


rule provirus_elements:
    """Figure 3: real rmsk element structure of every locus (per-locus
    offsets, family-colored boxes)."""
    input:
        loci = outdir + "/provirus_loci.tsv",
        names = outdir + "/provirus_locus_names.tsv",
        rmsk = _require(rmsk_gtf, "rmsk_gtf", tool="provirus"),
    output:
        table = outdir + "/provirus_element_structure.tsv",
        figures = [outdir + "/provirus_element_structure." + fmt
                   for fmt in _formats],
    log:
        logdir + "/provirus/provirus_elements.log"
    threads: rule_res("provirus_elements").get("threads", 1)
    benchmark: logdir + "/provirus/provirus_elements.benchmark.tsv",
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
        sif_path = sif("provirus.yaml", "provirus_elements"),
    run:
        cmd = [
            "--loci-tsv", str(input.loci),
            "--names-tsv", str(input.names),
            "--rmsk-gtf", str(input.rmsk),
            "--out-tsv", str(output.table),
            "--out-prefix", outdir + "/provirus_element_structure",
            "--ltr-family", str(p.get("ltr_family")),
            "--int-family", str(p.get("int_family")),
            "--dpi", str(p.get("dpi", 300)),
        ]
        for fmt in _formats:
            cmd += ["--format", fmt]
        _exec_provirus(rule="provirus_elements", script=params.script,
                       sif=params.sif_path, log_path=str(log),
                       outdir=outdir,
                       outputs=[output.table] + list(output.figures),
                       cmd=cmd, threads=threads)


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
        damage_table = outdir + "/provirus_gene_damage.tsv",
        damage_figures = [outdir + "/provirus_gene_damage." + fmt
                          for fmt in _formats],
        elements_table = outdir + "/provirus_element_structure.tsv",
        elements_figures = [outdir + "/provirus_element_structure." + fmt
                            for fmt in _formats],

