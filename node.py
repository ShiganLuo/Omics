import copy
import glob
import gzip
import hashlib
from itertools import combinations
import os
import re
import time
from typing import Any, Dict, List, Optional, Sequence
import logging
import json
from src.common.util.type import DesignPair, CompareGroupPair, SampleInfo, CellrangerInput
from src.download.LogUtil import setup_logger
from src.common.util.SmkUtil import resolve_genome
from src.common.util.EnvUtil import is_path_like
logger = setup_logger(__name__, level=logging.DEBUG)
SERVER_DATABASE_DIR = {
    "zhang_c2": "/home/luosg/Database",
    "math_zhou": "/data/pub/zhousha/Database",
    "lv": "/disk5/luosg/Database",
    "lv_zheda": "/data/16T/Database"
}

GENOME_TE_SPECIES = {
    "GRCh38": "human",
    "CHM13": "human",
    "GRCm39": "mouse",
    "T2T_mhaESC_v1.5": "mouse",
    "Mmul_10": "rhesus",
    "Mmul_T2T": "rhesus",
}

GENOME_VEP_SPECIES = {
    "GRCh38": ("homo_sapiens", "GRCh38"),
    "GRCm39": ("mus_musculus", "GRCm39"),
    "Mmul_10": ("macaca_mulatta", "Mmul_10"),
}

GENOME_HRD_REFERENCE = {
    "GRCh38": "grch38",
    "GRCh37": "grch37",
    "GRCm39": "mouse",
}

GENOME_RM_SPECIES = {
    "GRCh38": "Homo sapiens",
    "CHM13": "Homo sapiens",
    "GRCm39": "Mus musculus",
    "T2T_mhaESC_v1.5": "Mus musculus",
    "Mmul_10": "Macaca mulatta",
    "Mmul_T2T": "Macaca mulatta",
}

GENOME_TELOGATOR2_SPECIES = {
    "GRCh38": "human",
    "CHM13": "human",
    "GRCm39": "mouse",
    "T2T_mhaESC_v1.5": "mouse",
    "Mmul_10": "macaca_mulatta",
    "Mmul_T2T": "macaca_mulatta",
}



GENOME_TE_BUCKET_PRESET = {
    "GRCh38": "primate",
    "CHM13": "primate",
    "GRCm39": "mouse",
    "T2T_mhaESC_v1.5": "mouse",
    "Mmul_10": "primate",
    "Mmul_T2T": "primate",
}

TE_LIB_SENTINELS = {
    "mouse": (["l1m", "l1mus"], ["b1"], ["b2"], ["iap"], ["etn", "mervl"]),
    "primate": (["l1p", "l1hs", "l1_"], ["alu"], ["sva"], ["erv", "ltr"]),
}

def _fill_vep_params(datajson: Dict[str, Any], workflow: str, genome_name: str,
                     custom_gtf: Optional[str] = None,
                     custom_fasta: Optional[str] = None) -> bool:
    """Fill Params.vep (cache/species/assembly/custom GTF) for the vep module.

    Explicit config wins. Otherwise the active genome's GENOME_VEP_SPECIES
    mapping supplies the Ensembl VEP species/assembly names (e.g.
    GRCm39 -> mus_musculus/GRCm39); genomes without a mapping annotate via
    genome.references.<genome>.custom_gtf/custom_fasta (VEP --gtf/--fasta
    mode, cache bypassed) or must set Params.vep.species/assembly explicitly
    — never guess a species.

    Returns True when VEP resources are available, False (with a warning)
    when they are not; callers then skip VEP annotation and its dependent
    outputs instead of aborting the run.
    """
    vp = datajson.setdefault("Params", {}).setdefault("vep", {})
    vp.setdefault("vep_cache", "/data/16T/Database/.vep")
    if custom_gtf:
        vp.setdefault("custom_gtf", custom_gtf)
        if custom_fasta:
            vp.setdefault("custom_fasta", custom_fasta)
    if vp.get("species") and vp.get("assembly"):
        return True
    mapped = GENOME_VEP_SPECIES.get(genome_name)
    if mapped:
        vp.setdefault("species", mapped[0])
        vp.setdefault("assembly", mapped[1])
        logger.info(
            f"{workflow}: vep params auto-filled for genome '{genome_name}': "
            f"species={mapped[0]} assembly={mapped[1]}")
        return True
    if vp.get("custom_gtf"):
        logger.info(
            f"{workflow}: vep uses custom GTF/FASTA mode for genome "
            f"'{genome_name}' (Ensembl cache bypassed)")
        return True
    logger.warning(
        f"{workflow}: genome '{genome_name}' has no VEP resources (no "
        f"GENOME_VEP_SPECIES entry, no Params.vep.species/assembly, no "
        f"genome.references.{genome_name}.custom_gtf/custom_fasta); skipping "
        f"VEP annotation and VEP-dependent outputs")
    return False


def _validate_te_lib(datajson: Dict[str, Any], workflow: str) -> None:
    """Warn when the genome's TE library lacks species sentinel families.

    Deterministic for the wrong-branch failure mode (a library with only
    ancestor-level families); cannot detect sequence-level corruption.
    """
    genome_key = str(datajson.get("genome", {}).get("default"))
    preset = GENOME_TE_BUCKET_PRESET.get(genome_key, "primate")
    te_lib = ((datajson.get("genome", {}).get("references", {})
               .get(genome_key) or {}).get("te_lib"))
    groups = TE_LIB_SENTINELS.get(preset)
    if not groups or not te_lib or not os.path.exists(te_lib):
        return
    names = set()
    with open(te_lib) as fh:
        for line in fh:
            if line.startswith(">"):
                names.add(line[1:].split()[0].lower())
                if len(names) > 5000:
                    break
    missing = ["/".join(g) for g in groups
               if not any(any(m in n for n in names) for m in g)]
    if missing:
        logger.warning(f"{workflow}: TE library {te_lib} lacks sentinel "
            f"families for preset '{preset}': {', '.join(missing)}. It was "
            f"likely curated on the wrong lineage branch — every insertion "
            f"may classify as noise. Rebuild with: python "
            f"modules/sv/bin/utils/famdb.py -i <dfam.h5> -s "
            f"{'mouse' if preset == 'mouse' else 'human'} -o {te_lib}")


def _fill_mei_rm_species(datajson: Dict[str, Any], workflow: str) -> None:
    """Auto-fill Params.sv.mei.rm_species from genome.default.

    The sv.mei Dfam path (Params.sv.mei.dfam_h5) classifies insertions
    with RepeatMasker against a Dfam FamDB database and needs the
    species term for the curated famdb export ('Mus musculus' ...).
    An explicit config value always wins; for genomes without a
    GENOME_RM_SPECIES entry the value must be set explicitly — never
    guess a species (same policy as the burden VEP settings).
    """
    mei = (datajson.get("Params", {}).get("sv", {}).get("mei") or {})
    if mei.get("rm_species") or not mei.get("dfam_h5"):
        return
    genome_key = str(datajson.get("genome", {}).get("default"))
    species = GENOME_RM_SPECIES.get(genome_key)
    if not species:
        raise ValueError(
            f"{workflow}: genome '{genome_key}' has no known RepeatMasker "
            f"species for the sv.mei Dfam classification; set "
            f"'Params.sv.mei.rm_species' in the config JSON, or drop "
            f"Params.sv.mei.dfam_h5 to keep the te_lib path."
        )
    datajson.setdefault("Params", {}).setdefault("sv", {}).setdefault(
        "mei", {})["rm_species"] = species
    logger.info(
        f"{workflow}: Params.sv.mei.rm_species := '{species}' "
        f"(genome '{genome_key}')")


def _fill_telomere_species(datajson: Dict[str, Any], workflow: str) -> None:
    """Auto-fill Params.telomere.telogator2.species from genome.default.

    telogator2 picks its subtelomere reference by species
    (`telogator-ref-<alias>.fa.gz`). Explicit config wins; genomes without a
    GENOME_TELOGATOR2_SPECIES entry must set it explicitly — never guess.
    """
    tel = (datajson.get("Params", {}).get("telomere", {}) or {})
    if (tel.get("telogator2", {}) or {}).get("species"):
        return
    genome_key = str(datajson.get("genome", {}).get("default"))
    species = GENOME_TELOGATOR2_SPECIES.get(genome_key)
    if not species:
        raise ValueError(
            f"{workflow}: genome '{genome_key}' has no known telogator2 species "
            f"alias; set 'Params.telomere.telogator2.species' in the config JSON "
            f"(must match telogator2's telogator-ref-<alias>.fa.gz).")
    datajson.setdefault("Params", {}).setdefault("telomere", {}).setdefault(
        "telogator2", {})["species"] = species
    logger.info(
        f"{workflow}: Params.telomere.telogator2.species := '{species}' "
        f"(genome '{genome_key}')")


GENOME_N_CHROM_ARMS = {
    "GRCh38": 46,
    "CHM13": 46,
    "GRCm39": 40,
    "T2T_mhaESC_v1.5": 40,
    "Mmul_10": 42,
    "Mmul_T2T": 42,
}


def _fill_telomere_n_chrom_arms(datajson: Dict[str, Any], workflow: str) -> None:
    """Auto-fill Params.telomere.{read_density,telseq}.n_chrom_arms from genome.default.

    read_density: only the coverage-dependent "Avg telomere per arm" metric
    divides by it (module README §3.3; the robust Telomeric fraction is
    unaffected). telseq: the conversion to kb per chromosome end divides by
    it (genome_length_at_tel_gc / 1000 / n_chrom_arms).
    Explicit config wins; genomes without a GENOME_N_CHROM_ARMS entry must set
    it explicitly — never guess a chromosome count.
    """
    tel = (datajson.get("Params", {}).get("telomere", {}) or {})
    genome_key = str(datajson.get("genome", {}).get("default"))
    n_arms = GENOME_N_CHROM_ARMS.get(genome_key)
    for _key in ("read_density", "telseq"):
        if (tel.get(_key, {}) or {}).get("n_chrom_arms") is not None:
            continue
        if not n_arms:
            raise ValueError(
                f"{workflow}: genome '{genome_key}' has no known "
                f"chromosome-arm count; set "
                f"'Params.telomere.{_key}.n_chrom_arms' in the config JSON "
                f"(diploid chromosome count, telomere length README §3.3).")
        datajson.setdefault("Params", {}).setdefault("telomere", {}).setdefault(
            _key, {})["n_chrom_arms"] = n_arms
        logger.info(
            f"{workflow}: Params.telomere.{_key}.n_chrom_arms := '{n_arms}' "
            f"(genome '{genome_key}')")


def _fill_expected_chrom_ends(datajson: Dict[str, Any], workflow: str) -> None:
    """Auto-fill Params.hifiasm.qc.expected_chrom_ends from genome.default.

    Expected chromosome ends = telomere count of a complete haploid primary
    assembly = 2 ends x haploid chromosomes = the diploid chromosome count
    (same values as GENOME_N_CHROM_ARMS). Explicit config wins; genomes
    without an entry must set it explicitly — never guess a chromosome count.
    """
    if not _enabled(datajson, "hifiasm"):
        return
    qc = (datajson.get("Params", {}).get("hifiasm", {}) or {}).get("qc", {}) or {}
    if not bool(qc.get("enabled", True)):
        return
    if qc.get("expected_chrom_ends"):
        return
    genome_key = str(datajson.get("genome", {}).get("default"))
    n_ends = GENOME_N_CHROM_ARMS.get(genome_key)
    if not n_ends:
        raise ValueError(
            f"{workflow}: genome '{genome_key}' has no known chromosome-end "
            f"count; set 'Params.hifiasm.qc.expected_chrom_ends' in the "
            f"config JSON (expected telomere ends of a complete haploid "
            f"assembly, modules/hifiasm/README.md §3).")
    datajson.setdefault("Params", {}).setdefault("hifiasm", {}).setdefault(
        "qc", {})["expected_chrom_ends"] = n_ends
    logger.info(
        f"{workflow}: Params.hifiasm.qc.expected_chrom_ends := '{n_ends}' "
        f"(genome '{genome_key}')")


def _fill_hifiasm_enabled(datajson: Dict[str, Any], workflow: str) -> None:
    """Auto-fill Params.hifiasm.enabled when unset — default OFF.

    hifiasm is a genome-wide HiFi assembly whose only consumer is the
    telomere/centromere module (assembly_scan/tidk/centromere read the
    assembly). Unset defaults to false: opt in with
    Params.hifiasm.enabled=true or point ``assembly_dir`` at an existing
    assembly. Explicit config wins (nullable = UNSET, same convention as the
    species auto-fills). Must run before _register_hifiasm_qc /
    _fill_expected_chrom_ends / _telomere_skip_unavailable_methods.
    """
    hi = datajson.setdefault("Params", {}).setdefault("hifiasm", {})
    if hi.get("enabled") is not None:
        return
    hi["enabled"] = False
    logger.info(
        f"{workflow}: Params.hifiasm.enabled := 'False' (unset; default off "
        f"— set true for in-pipeline HiFi assembly, or point assembly_dir "
        f"at an existing assembly)")


def _telomere_skip_unavailable_methods(datajson: Dict[str, Any], workflow: str,
                                       assembly_root: str,
                                       samples: List[str]) -> bool:
    """Drop telomere methods that have no input to run on (warn, don't fail).

    - telogator2 needs genome.references.<genome>.subtel_ref for non-human
      species (telogator2 only ships the human reference).
    - assembly_scan / tidk read {assembly_root}/{sample_id}/assembly/
      asm.bp.p_ctg.fa; available when Params.hifiasm.enabled is true (built
      in-pipeline) or the file already exists for every sample.

    The effective method list is written back to Params.telomere.method so
    outfile registration and the subworkflow config agree. Returns False when
    no runnable method is left (caller skips the telomere analysis).
    """
    tel = datajson.setdefault("Params", {}).setdefault("telomere", {})
    methods = tel.get("method") or ["telogator2", "assembly_scan",
                                    "read_density", "tidk", "telseq"]
    if isinstance(methods, str):
        methods = [methods]
    methods = list(methods)
    skip = []
    genome_key = str(datajson.get("genome", {}).get("default"))
    ref = (datajson.get("genome", {}).get("references", {}) or {}).get(
        genome_key, {}) or {}
    species = ((tel.get("telogator2", {}) or {}).get("species")
               or GENOME_TELOGATOR2_SPECIES.get(genome_key, "human"))
    if ("telogator2" in methods and not ref.get("subtel_ref")
            and species and species != "human"):
        skip.append((
            "telogator2",
            f"genome.references.{genome_key}.subtel_ref is not configured "
            f"for species '{species}' (telogator2 only ships the human "
            f"reference; mouse telomeres 30-150 kb exceed HiFi read length — "
            f"assembly_scan is the recommended method)"))
    if not _enabled(datajson, "hifiasm"):
        missing = [s for s in samples if not os.path.exists(
            f"{assembly_root}/{s}/assembly/asm.bp.p_ctg.fa")]
        if missing:
            for _m in ("assembly_scan", "tidk"):
                if _m in methods:
                    skip.append((
                        _m,
                        f"no hifiasm assembly under {assembly_root} for "
                        f"{missing} and Params.hifiasm.enabled is false (set "
                        f"it true, or point assembly_dir at an existing "
                        f"assembly)"))
    for _m, _why in skip:
        methods = [m for m in methods if m != _m]
        logger.warning(
            f"{workflow}: skipping Params.telomere.method '{_m}': {_why}. "
            f"Remaining telomere methods: {methods}.")
    if not methods:
        logger.warning(
            f"{workflow}: Params.telomere.method has no runnable method "
            f"left; skipping the telomere analysis.")
        return False
    if skip:
        tel["method"] = methods
    return True


def _register_hifiasm_qc(outfiles: List[str], datajson: Dict[str, Any],
                         assembly_root: str, sample_id: str) -> None:
    """Register rule hifiasm_qc outputs (modules/hifiasm/hifiasm.smk).

    ``assembly_root`` is the hifiasm module's outdir in the subworkflow
    (Fiberseq: {outdir}/assembly; PacVar: {outdir}/repeat/centromere);
    the rule writes ``{assembly_root}/{sample_id}/assembly/qc/``.
    Gated by Params.hifiasm.enabled (auto-filled from the telomere step when
    unset) AND Params.hifiasm.qc.enabled; either false skips registration
    entirely — and with nothing registered nothing demands the assembly,
    so the whole hifiasm module stays out of the DAG.
    """
    if not _enabled(datajson, "hifiasm"):
        return
    qc = (datajson.get("Params", {}).get("hifiasm", {}) or {}).get("qc", {}) or {}
    if not bool(qc.get("enabled", True)):
        return
    fmts = qc.get("formats") or ["png"]
    if isinstance(fmts, str):
        fmts = [fmts]
    base = f"{assembly_root}/{sample_id}/assembly/qc/{sample_id}"
    outfiles.append(f"{base}_assembly_stats.tsv")
    outfiles.append(f"{base}_assembly_stats.txt")
    outfiles.append(f"{base}_telomere_ends.tsv")
    outfiles.append(f"{base}_telomere_qc.txt")
    outfiles += _figs(f"{base}_assembly_overview", fmts)
    outfiles += _figs(f"{base}_telomere_qc", fmts)
    outfiles += _figs(f"{base}_telomere_map", fmts)


def _fill_repeatmasker_species(datajson: Dict[str, Any], workflow: str) -> None:
    """Auto-fill Params.RepeatMasker species (RepeatMasker -species) from genome.

    Reuses GENOME_RM_SPECIES (same term as the sv.mei Dfam path). Explicit
    config wins; genomes without an entry must set it explicitly — never guess.
    """
    rm = (datajson.get("Params", {}).get("RepeatMasker", {}) or {})
    if rm.get("species") or (rm.get("repeatmasker_init", {}) or {}).get("species"):
        return
    genome_key = str(datajson.get("genome", {}).get("default"))
    species = GENOME_RM_SPECIES.get(genome_key)
    if not species:
        raise ValueError(
            f"{workflow}: genome '{genome_key}' has no known RepeatMasker species; "
            f"set 'Params.RepeatMasker.species' in the config JSON.")
    datajson.setdefault("Params", {}).setdefault("RepeatMasker", {})["species"] = species
    logger.info(
        f"{workflow}: Params.RepeatMasker.species := '{species}' "
        f"(genome '{genome_key}')")



def _warn_gsets_species_mismatch(gsets: List[str], species: str, workflow: str) -> None:
    """Warn when a custom GMT's SYMBOL case convention mismatches the species.

    go-kegg.r matches custom GMT members verbatim (SYMBOL hard match, no
    species mapping), so an all-caps human GMT silently enriches nothing
    against Title-case mouse genes.  Heuristic only: all-caps symbols
    dominate human/macaque GMTs, mixed-case symbols dominate mouse GMTs.
    """
    for gmt in gsets:
        if not os.path.isfile(gmt):
            logger.warning(f"{workflow}: custom gene-set GMT not found, skip the "
                           f"species check: {gmt}")
            continue
        symbols = set()
        with open(gmt) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                symbols.update(p for p in parts[2:] if p)
        if not symbols:
            continue
        frac_all_caps = sum(1 for s in symbols if s.isupper()) / len(symbols)
        if species == "mouse" and frac_all_caps > 0.5:
            logger.warning(
                f"{workflow}: custom gene-set GMT {gmt} looks human/macaque "
                f"({frac_all_caps:.0%} all-caps SYMBOLs) but the enrichment "
                f"species is mouse; go-kegg.r hard-matches GMT members verbatim "
                f"so these sets will match almost nothing - convert the GMT "
                f"with modules/function/bin/map_gmt_orthologs.py first")
        elif species in ("human", "macaque") and frac_all_caps < 0.2:
            logger.warning(
                f"{workflow}: custom gene-set GMT {gmt} looks mouse-style "
                f"({frac_all_caps:.0%} all-caps SYMBOLs) but the enrichment "
                f"species is {species}; go-kegg.r hard-matches GMT members "
                f"verbatim so these sets will match almost nothing")


def _fill_pseudobulk_ora_gsea_species(datajson: Dict[str, Any], workflow: str) -> None:
    """Derive Params.function.pseudobulk_ora_gsea.go_kegg.species from genome.default.

    GO/KEGG annotation must match the DEG gene symbols, so the species is a
    genome property, not a per-run choice (same derivation as sv_go_kegg).
    An explicit config value is accepted only when it agrees with the genome
    derivation; a mismatch raises instead of being silently replaced, so a
    stale value surfaces at generation time.
    """
    go_kegg = (datajson.setdefault("Params", {}).setdefault("function", {})
               .setdefault("pseudobulk_ora_gsea", {}).setdefault("go_kegg", {}))
    genome_key = str(datajson.get("genome", {}).get("default"))
    species = resolve_genome(genome_key, "alias")
    if species not in ("human", "mouse", "macaque"):
        raise ValueError(
            f"{workflow}: genome '{genome_key}' resolves to {species!r}, not one "
            f"of human/mouse/macaque; set "
            f"'Params.function.pseudobulk_ora_gsea.go_kegg.species' in the config JSON.")
    cfg_species = go_kegg.get("species")
    if cfg_species and cfg_species != species:
        raise ValueError(
            f"{workflow}: Params.function.pseudobulk_ora_gsea.go_kegg.species="
            f"'{cfg_species}' contradicts genome '{genome_key}' (species "
            f"'{species}'); fix the config value or drop it to derive from "
            f"the genome")
    if not cfg_species:
        go_kegg["species"] = species
        logger.info(
            f"{workflow}: Params.function.pseudobulk_ora_gsea.go_kegg.species := "
            f"'{species}' (genome '{genome_key}')")
    _warn_gsets_species_mismatch(go_kegg.get("gsets") or [], species, workflow)


def _fill_rnaseq_ora_gsea_species(datajson: Dict[str, Any], organism: str,
                                  workflow: str) -> None:
    """Derive Params.function.<organism>.rnaseq_ora_gsea.go_kegg.species.

    Same policy as _fill_pseudobulk_ora_gsea_species: GO/KEGG annotation
    must match the DEG gene symbols, so the species is a genome property;
    an explicit config value is accepted only when it agrees with the
    genome derivation, a mismatch raises instead of being replaced.
    """
    go_kegg = (datajson.setdefault("Params", {}).setdefault("function", {})
               .setdefault(organism, {}).setdefault("rnaseq_ora_gsea", {})
               .setdefault("go_kegg", {}))
    species = resolve_genome(organism, "alias")
    if species not in ("human", "mouse", "macaque"):
        raise ValueError(
            f"{workflow}: genome '{organism}' resolves to {species!r}, not one "
            f"of human/mouse/macaque; set "
            f"'Params.function.{organism}.rnaseq_ora_gsea.go_kegg.species' "
            f"in the config JSON.")
    cfg_species = go_kegg.get("species")
    if cfg_species and cfg_species != species:
        raise ValueError(
            f"{workflow}: Params.function.{organism}.rnaseq_ora_gsea.go_kegg."
            f"species='{cfg_species}' contradicts genome '{organism}' (species "
            f"'{species}'); fix the config value or drop it to derive from "
            f"the genome")
    if not cfg_species:
        go_kegg["species"] = species
        logger.info(
            f"{workflow}: Params.function.{organism}.rnaseq_ora_gsea.go_kegg."
            f"species := '{species}' (genome '{organism}')")
    _warn_gsets_species_mismatch(go_kegg.get("gsets") or [], species, workflow)


def _detect_current_server_db() -> str | None:
    """Detect current server's database dir by checking which paths in SERVER_DATABASE_DIR exist."""
    for db_dir in SERVER_DATABASE_DIR.values():
        if os.path.isdir(db_dir):
            return db_dir
    return None

_REGION_RE = re.compile(r"([^:]+):([\d,]+)-([\d,]+)")


def _enabled(datajson: Dict[str, Any], step: str) -> bool:
    """Read Params.<step>.enabled (default True).

    Each downstream step has its own gate under `Params.<step>` so users
    can switch off individual analyses (e.g. eccDNA) without affecting
    the rest of the pipeline.
    """
    block = datajson.get("Params", {}).get(step)
    if isinstance(block, dict) and "enabled" in block:
        return bool(block["enabled"])
    return True



def _figs(base: str, fmts) -> List[str]:
    """Per-format figure files for one extension-less figure base."""
    return [f"{base}.{fmt}" for fmt in fmts]


def _nmf_sample_guard(
        sig_cfg: Dict[str, Any],
        n_spectrum_samples: int,
        mode: str,
) -> str:
    """Sample-count guard for de novo NMF output registration.

    With too few samples the NMF rank scan caps at the sample count, the
    rank diagnostics saturate (cophenetic/stability near 1 at every rank,
    KL divergence hitting ~0 at K = n_samples), and the extracted
    components degenerate into sample grouping instead of mutational
    processes. Below ``signature.nmf_min_samples`` (default 20; <= 0
    disables the guard) the NMF outputs are not registered: mode ``nmf``
    fails fast, mode ``both`` degrades to ``refit`` with a warning.

    Parameters
    ----------
    sig_cfg : dict
        ``Params.somatic_spectrum.signature`` configuration block.
    n_spectrum_samples : int
        Somatic samples entering the spectrum matrix (one column each).
    mode : str
        Requested signature mode (``refit`` / ``nmf`` / ``both``).

    Returns
    -------
    str
        The mode whose outputs should be registered.
    """
    if mode not in ("nmf", "both"):
        return mode
    nmf_min = sig_cfg.get("nmf_min_samples")
    nmf_min = 20 if nmf_min is None else int(nmf_min)
    if nmf_min <= 0 or n_spectrum_samples >= nmf_min:
        return mode
    if mode == "nmf":
        raise ValueError(
            "somatic_spectrum: signature.mode 'nmf' needs at least "
            f"signature.nmf_min_samples ({nmf_min}) somatic samples for de "
            f"novo extraction; got {n_spectrum_samples}. Below this floor the "
            "NMF rank is not resolvable and the components track sample "
            "grouping. Lower Params.somatic_spectrum.signature.nmf_min_samples "
            "(<= 0 disables the guard) or use mode 'refit'."
        )
    logger.warning(
        "somatic_spectrum: skipping de novo signature NMF - "
        f"{n_spectrum_samples} somatic samples < signature.nmf_min_samples "
        f"({nmf_min}); rank selection is not resolvable at this sample size. "
        "Refit outputs are unaffected; set "
        "Params.somatic_spectrum.signature.nmf_min_samples to override."
    )
    return "refit"


def _register_regionplot(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        samples: List[str],
        outdir: str,
        workflow: str,
    ) -> List[str]:
    """Register regionplot panel outputs under the Params.regionplot gate.

    Shared by the six bw-producing workflows (Fiberseq/PacVar/CLIP/MERIP/
    ncRNAseq/PeakCalling). Requires ``Params.regionplot.regions`` when
    enabled, auto-fills ``sample_group_dict`` from the meta group column
    (a hand-filled config value wins), and returns the outfile list to
    append (per panel: every requested format + tracks.ini +
    track_sources.tsv + regions.bed).

    Parameters
    ----------
    datajson : the workflow config being materialized (mutated: the
        ``Params.regionplot`` block gets ``sample_group_dict`` written back).
    samples_info_dict : meta sample info (source of the group column).
    samples : sample ids that own bigwigs in this workflow.
    outdir : workflow output root.
    workflow : workflow name (for error messages).

    Returns
    -------
    List[str]
        Outfile paths to register; empty when the gate is off.
    """
    if not _enabled(datajson, "regionplot"):
        return []
    regions_file = (datajson.get("Params", {}).get("regionplot", {})
                    .get("regionplot", {}).get("regions"))
    if not regions_file:
        raise ValueError(
            f"{workflow}: Params.regionplot.enabled=true requires "
            "Params.regionplot.regionplot.regions (a BED of chrom/start/end[/name] "
            "rows or a list of [NAME=]chrom:start-end lines); set it in "
            "the workflow config JSON, then rerun.")
    group_dict = dict(datajson.get("Params", {}).get("regionplot", {})
                      .get("regionplot", {}).get("sample_group_dict") or {})
    for sid in samples:
        if sid not in group_dict:
            group = getattr(samples_info_dict.get(sid), "group", None)
            if group:
                group_dict[sid] = group
    datajson.setdefault("Params", {}).setdefault("regionplot", {}).setdefault(
        "regionplot", {})["sample_group_dict"] = group_dict
    formats = (datajson.get("Params", {}).get("regionplot", {})
               .get("regionplot", {}).get("formats") or ["png", "svg"])
    if isinstance(formats, str):
        formats = [formats]
    if not isinstance(formats, list) or not all(isinstance(f, str) for f in formats):
        raise ValueError(f"{workflow}: Params.regionplot.regionplot.formats must be a list of strings")
    panels: List[str] = []
    seen: Dict[str, int] = {}
    with open(regions_file) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            line = line.rstrip("\n")
            if "\t" in line:
                f = line.split("\t")
                name = (f[3].strip() if len(f) >= 4 and f[3].strip()
                        else f"{f[0]}_{f[1]}_{f[2]}")
            else:
                s = line.strip()
                if "=" in s:
                    name = s.split("=", 1)[0]
                else:
                    m = _REGION_RE.fullmatch(s)
                    if m is None:
                        raise ValueError(
                            f"{workflow}: malformed region row {s!r} in "
                            f"{regions_file} (expected [NAME=]chrom:start-end)")
                    name = (f"{m.group(1)}_"
                            f"{int(m.group(2).replace(',', ''))}_"
                            f"{int(m.group(3).replace(',', ''))}")
            for ch in ("/", " ", ":", "="):
                name = name.replace(ch, "_")
            if name in seen:
                seen[name] += 1
                name = f"{name}.{seen[name]}"
            else:
                seen[name] = 0
            panels.append(name)
    if not panels:
        raise ValueError(
            f"{workflow}: Params.regionplot.regionplot.regions has no rows: {regions_file}")
    out = []
    for panel in panels:
        for fmt in formats:
            out.append(f"{outdir}/regionplot/{panel}/{panel}.{fmt}")
        out.append(f"{outdir}/regionplot/{panel}/tracks.ini")
        out.append(f"{outdir}/regionplot/{panel}/track_sources.tsv")
        out.append(f"{outdir}/regionplot/{panel}/regions.bed")
    return out


def _register_fiberbrowser(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        samples: List[str],
        outdir: str,
        workflow: str,
    ) -> List[str]:
    """Register fiberbrowser figure outputs under the Params.fiberbrowser gate.

    Figure delivery is opt-in (default OFF; unlike _enabled's default-on —
    a presentation deliverable that is not requested must not materialize).
    When enabled: requires ``Params.fiberbrowser.loci`` (BED rows or
    [NAME=]chrom:start-end lines); parses it into the shell-safe
    ``loci_map`` ({panel_name: "chrom:start-end"}) written back to the
    config — the module consumes it for output naming and per-locus engine
    calls; auto-fills ``sample_group_dict`` from the meta group column (a
    hand-filled config value wins).  Returns the figure outfiles to append
    (locus x variant x format).

    Parameters
    ----------
    datajson : the workflow config being materialized (mutated: the
        ``Params.fiberbrowser`` block gets ``loci_map`` and
        ``sample_group_dict`` written back).
    samples_info_dict : meta sample info (source of the group column).
    samples : sample ids whose alignments feed the figures.
    outdir : workflow output root.
    workflow : workflow name (for error messages).

    Returns
    -------
    List[str]
        Outfile paths to register; empty when the gate is off.
    """
    if not (datajson.get("Params", {}).get("fiberbrowser", {}) or {}).get("enabled"):
        return []
    loci_file = (datajson.get("Params", {}).get("fiberbrowser", {}) or {}).get("loci")
    if not loci_file:
        raise ValueError(
            f"{workflow}: Params.fiberbrowser.enabled=true requires "
            "Params.fiberbrowser.loci (a BED of chrom/start/end[/name] rows "
            "or a list of [NAME=]chrom:start-end lines); set it in the "
            "workflow config JSON, then rerun.")
    group_dict = dict(datajson.get("Params", {}).get("fiberbrowser", {})
                      .get("fiberbrowser", {}).get("sample_group_dict") or {})
    for sid in samples:
        if sid not in group_dict:
            group = getattr(samples_info_dict.get(sid), "group", None)
            if group:
                group_dict[sid] = group
    formats = (datajson.get("Params", {}).get("fiberbrowser", {})
               .get("fiberbrowser", {}).get("formats") or ["png"])
    if isinstance(formats, str):
        formats = [formats]
    if not isinstance(formats, list) or not all(isinstance(f, str) for f in formats):
        raise ValueError(f"{workflow}: Params.fiberbrowser.fiberbrowser.formats must be a list of strings")
    variants = (datajson.get("Params", {}).get("fiberbrowser", {})
                .get("fiberbrowser", {}).get("variants") or ["plain", "zoom"])
    if isinstance(variants, str):
        variants = [variants]
    variant_suffix = {"plain": "", "zoom": "_zoom"}
    bad = [v for v in variants if v not in variant_suffix]
    if bad:
        raise ValueError(
            f"{workflow}: Params.fiberbrowser.fiberbrowser.variants entries must be "
            f"'plain' or 'zoom', got {bad}")
    loci_map: Dict[str, str] = {}
    seen: Dict[str, int] = {}
    with open(loci_file) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            line = line.rstrip("\n")
            if "\t" in line:
                f = line.split("\t")
                name = (f[3].strip() if len(f) >= 4 and f[3].strip()
                        else f"{f[0]}_{f[1]}_{f[2]}")
                region = f"{f[0]}:{f[1]}-{f[2]}"
                if _REGION_RE.fullmatch(region) is None:
                    raise ValueError(
                        f"{workflow}: malformed BED row {line!r} in "
                        f"{loci_file} (expected chrom<TAB>start<TAB>end"
                        "[<TAB>name])")
            else:
                s = line.strip()
                if "=" in s:
                    name, region = s.split("=", 1)
                else:
                    region = s
                    m = _REGION_RE.fullmatch(s)
                    if m is None:
                        raise ValueError(
                            f"{workflow}: malformed locus row {s!r} in "
                            f"{loci_file} (expected [NAME=]chrom:start-end)")
                    name = (f"{m.group(1)}_"
                            f"{int(m.group(2).replace(',', ''))}_"
                            f"{int(m.group(3).replace(',', ''))}")
            name = re.sub(r"[^A-Za-z0-9._-]", "_", name)
            if name in seen:
                seen[name] += 1
                name = f"{name}.{seen[name]}"
            else:
                seen[name] = 0
            loci_map[name] = region.replace(",", "")
    if not loci_map:
        raise ValueError(
            f"{workflow}: Params.fiberbrowser.loci has no rows: {loci_file}")
    fiberbrowser = (datajson.setdefault("Params", {}).setdefault("fiberbrowser", {})
                    .setdefault("fiberbrowser", {}))
    fiberbrowser["loci_map"] = loci_map
    fiberbrowser["sample_group_dict"] = group_dict
    out = []
    for name in loci_map:
        for v in variants:
            for fmt in formats:
                out.append(
                    f"{outdir}/fiberbrowser/{name}/{name}{variant_suffix[v]}.{fmt}")
    return out


def _register_fibercluster(
        datajson: Dict[str, Any],
        outdir: str,
        workflow: str,
    ) -> List[str]:
    """Register fibercluster outputs under the Params.fibercluster gate.

    Analysis deliverable, opt-in like fiberbrowser (default OFF — an
    analysis that is not requested must not materialize). When enabled:
    requires ``Params.fibercluster.regions_bed`` (a BED of
    chrom/start/end/name rows; region names drive the per-region outputs),
    a non-empty ``settings`` label list, a
    ``channel_by_setting``/``k_by_setting`` entry for EVERY label (the
    per-run -C/-k; a missing entry fails HERE naming the key instead of
    mid-run), and ``fiber_report.canonical``. Returns the outfile paths:
    one done marker per setting (the module tracks per-region outputs by
    marker — region names live in the BED, not in wildcards) plus the
    report-package files.

    Parameters
    ----------
    datajson : the workflow config being materialized (read only).
    outdir : workflow output root.
    workflow : workflow name (for error messages).

    Returns
    -------
    List[str]
        Outfile paths to register; empty when the gate is off.
    """
    if not (datajson.get("Params", {}).get("fibercluster", {}) or {}).get("enabled"):
        return []
    p = datajson.get("Params", {}).get("fibercluster", {}) or {}
    regions_bed = p.get("regions_bed")
    if not regions_bed:
        raise ValueError(
            f"{workflow}: Params.fibercluster.enabled=true requires "
            "Params.fibercluster.regions_bed (a BED of chrom/start/end/name "
            "rows; region names drive the per-region outputs); set it in the "
            "workflow config JSON, then rerun.")
    settings = p.get("settings") or []
    if isinstance(settings, str):
        settings = [settings]
    if not settings:
        raise ValueError(
            f"{workflow}: Params.fibercluster.enabled=true requires a non-empty "
            "Params.fibercluster.settings label list (one engine run per label).")
    fc = p.get("fiber_cluster", {}) or {}
    for label in settings:
        for key in ("channel_by_setting", "k_by_setting"):
            if label not in (fc.get(key) or {}):
                raise ValueError(
                    f"{workflow}: Params.fibercluster.fiber_cluster.{key} has no "
                    f"entry for settings label '{label}' — add it "
                    + ("(msp|fire)." if key == "channel_by_setting" else "(int)."))
    canonical = (p.get("fiber_report", {}) or {}).get("canonical")
    if not canonical:
        raise ValueError(
            f"{workflow}: Params.fibercluster.enabled=true requires "
            "Params.fibercluster.fiber_report.canonical (the settings label "
            "whose figures/summary become the deliverable).")
    if canonical not in settings:
        raise ValueError(
            f"{workflow}: Params.fibercluster.fiber_report.canonical "
            f"'{canonical}' is not among the settings labels {settings}.")
    base = f"{outdir}/fibercluster"
    out = [f"{base}/{label}/fiber_cluster.done" for label in settings]
    out += [
        f"{base}/summary/loci_summary.tsv",
        f"{base}/summary/cluster_proportions.png",
        f"{base}/sensitivity/sensitivity_table.tsv",
        f"{base}/figures.done",
    ]
    return out


def _register_provirus(
        datajson: Dict[str, Any],
        outdir: str,
        workflow: str,
) -> List[str]:
    """Register provirus outputs under the Params.provirus gate.

    Analysis deliverable, opt-in (default OFF). When enabled, requires the
    family pair (ltr_family/int_family), the annotation-side rmsk_gtf, both
    assembly FASTAs, the famdb te_lib and a consensus_id; failures name the
    missing key HERE instead of mid-run. Returns the table/figure paths
    under {outdir}/provirus (figures expanded over the configured formats).
    """
    if not (datajson.get("Params", {}).get("provirus", {}) or {}).get("enabled"):
        return []
    p = datajson.get("Params", {}).get("provirus", {}) or {}
    p = dict(p)
    p.setdefault("rmsk_gtf", datajson.get("provirus_rmsk_gtf"))
    base = f"{outdir}/provirus"
    for key in ("ltr_family", "int_family", "consensus_id"):
        if not p.get(key):
            raise ValueError(
                f"{workflow}: Params.provirus.enabled=true requires "
                f"Params.provirus.{key}; set it in the workflow config JSON, "
                "then rerun.")
    refs = (datajson.get("genome", {}).get("references", {}) or {})
    ann = refs.get(p.get("annotation_genome") or "Mmul_10", {}) or {}
    aln = refs.get(p.get("alignment_genome") or "Mmul_T2T", {}) or {}
    for label, path in (
            ("rmsk_gtf", p.get("rmsk_gtf")),
            ("mm10_fasta", ann.get("fasta")),
            ("t2t_fasta", aln.get("fasta")),
            ("te_lib", ann.get("te_lib"))):
        if not path:
            raise ValueError(
                f"{workflow}: Params.provirus.enabled=true requires the "
                f"{label} input (genome reference or explicit config path); "
                "set it in the workflow config JSON, then rerun.")
    if not (datajson.get("sample_params", {}).get("samples") or []):
        raise ValueError(
            f"{workflow}: Params.provirus.enabled=true requires non-empty "
            "samples (the fiber BAMs are derived from the workflow's "
            "alignment outputs per sample).")
    formats = p.get("formats") or ["png", "svg"]
    if isinstance(formats, str):
        formats = [formats]
    out = [
        f"{base}/provirus_loci.tsv",
        f"{base}/provirus_locus_names.tsv",
        f"{base}/provirus_flanks.bed",
        f"{base}/provirus_loci_t2t.tsv",
        f"{base}/provirus_fiber_reads.tsv",
        f"{base}/provirus_spanning_molecules.tsv",
        f"{base}/provirus_orf_completeness.tsv",
        f"{base}/provirus_element_structure.tsv",
    ]
    for fmt in formats:
        out += [
            f"{base}/provirus_fiber_validation.{fmt}",
            f"{base}/provirus_element_structure.{fmt}",
        ]
    allele = p.get("allele_structure") or {}
    allele_loci = [str(x) for x in (allele.get("loci") or [])]
    if allele_loci:
        has_fasta = bool(allele.get("full_provirus_fasta"))
        has_gene_map = bool(allele.get("full_provirus_gene_map"))
        if has_fasta != has_gene_map:
            missing = ("full_provirus_gene_map" if has_fasta
                       else "full_provirus_fasta")
            raise ValueError(
                f"{workflow}: Params.provirus.allele_structure.{missing} is "
                "missing while the other reference path is set; set both or "
                "neither (neither = the module builds the family default "
                "reference), then rerun.")
        out += [
            f"{base}/provirus_allele_structure.tsv",
            f"{base}/provirus_allele_blocks.tsv",
        ]
        for locus in allele_loci:
            out += [
                f"{base}/alleles/{locus}/provirus_allele_structure.tsv",
                f"{base}/alleles/{locus}/provirus_allele_blocks.tsv",
            ]
            for fmt in formats:
                out.append(
                    f"{base}/alleles/{locus}/provirus_allele_structure.{fmt}")
    return out


def _register_teposition(
        datajson: Dict[str, Any],
        outdir: str,
        workflow: str,
) -> List[str]:
    """Register teposition outputs under the Params.teposition gate.

    Analysis deliverable, opt-in (default OFF). When enabled, requires the
    units list, count_unit, rmsk_gtf and gene GTF. The celltype group
    (te_reads_by_celltype*, te_reads_celltype figure) registers only when
    cell_map_tsv is set — outputs decide flow.
    """
    if not (datajson.get("Params", {}).get("teposition", {}) or {}).get("enabled"):
        return []
    p = datajson.get("Params", {}).get("teposition", {}) or {}
    for key in ("units", "count_unit"):
        if not p.get(key):
            raise ValueError(
                f"{workflow}: Params.teposition.enabled=true requires "
                f"Params.teposition.{key}; set it in the workflow config JSON, "
                "then rerun.")
    if not p.get("rmsk_gtf"):
        raise ValueError(
            f"{workflow}: Params.teposition.enabled=true requires "
            "Params.teposition.rmsk_gtf (the annotation-side RepeatMasker TE "
            "GTF); set it in the workflow config JSON, then rerun.")
    genome = datajson.get("genome", {}).get("default")
    gene_gtf = ((datajson.get("genome", {}).get("references", {}) or {})
                .get(genome, {}) or {}).get("gtf")
    if not gene_gtf:
        raise ValueError(
            f"{workflow}: Params.teposition.enabled=true requires a gene GTF "
            f"under genome.references.{genome}.gtf; set it in the workflow "
            "config JSON, then rerun.")
    formats = p.get("formats") or ["png", "svg"]
    if isinstance(formats, str):
        formats = [formats]
    base = f"{outdir}/te/auto_trans"
    out = [
        f"{base}/te_position_per_copy.tsv",
        f"{base}/te_position_summary.tsv",
        f"{base}/te_bam_read_support_per_copy.tsv",
        f"{base}/te_bam_read_support_summary.tsv",
        f"{base}/te_mapq_distribution.tsv",
        f"{base}/te_overlap_sensitivity.tsv",
        f"{base}/te_overlap_histogram.tsv",
    ]
    for fmt in formats:
        out += [
            f"{base}/te_gene_position.{fmt}",
            f"{base}/te_bam_read_support.{fmt}",
        ]
    if p.get("cell_map_tsv"):
        out += [
            f"{base}/te_reads_by_celltype.tsv",
            f"{base}/te_reads_top_loci_by_celltype.tsv",
            f"{base}/te_reads_by_celltype_checkpoint.tsv",
            f"{base}/te_reads_by_celltype_per100.tsv",
        ]
        for fmt in formats:
            out.append(f"{base}/te_reads_celltype.{fmt}")
    return out


def _resolve_genome_ref(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        workflow: str,
    ) -> Dict[str, Any]:
    """Resolve and normalize ``genome.default``, return its reference block.

    ``genome.default`` (which may be null) is user input and may be any
    species alias; it is normalized through ``resolve_genome()`` exactly like
    ``sample_info.organism`` is during meta parsing (e.g. ``"mm39"`` ->
    ``"GRCm39"``; species names resolve per workflow — ``"mouse"`` ->
    ``"T2T_mhaESC_v1.5"`` under PacVar/Fiberseq) so it matches the
    ``genome.references`` keys,
    and unrecognised names fall back to the raw string so custom reference
    keys (e.g. ``"T2T_mhaESC_v1.5"``) keep working. When ``genome.default``
    is null, the normalized sample organism recorded in the meta is used as
    the fallback. A mismatch between the two is reported but the config value
    is kept.

    The normalized key is written back to ``datajson["genome"]["default"]``
    so the subworkflow resolves the same reference entry.

    Raises
    ------
    ValueError
        When neither source resolves to a ``genome.references`` entry.
    """
    genome_cfg = datajson.get("genome") or {}
    references = genome_cfg.get("references") or {}
    raw_default = genome_cfg.get("default")
    sample_genomes = sorted({
        info.organism for info in samples_info_dict.values()
        if info.organism and info.organism != "UNKNOWN"
    })

    normalized: Optional[str] = None
    if raw_default:
        try:
            normalized = resolve_genome(str(raw_default), workflow=workflow)
        except ValueError:
            normalized = str(raw_default)
        if normalized != str(raw_default):
            logger.info(
                f"{workflow}: genome.default '{raw_default}' normalized to "
                f"'{normalized}' (sample_info.organism convention)"
            )
        if (sample_genomes and normalized != str(raw_default)
                and normalized not in sample_genomes):
            logger.warning(
                f"{workflow}: genome.default '{normalized}' does not match the "
                f"sample organism(s) recorded in the meta {sample_genomes}; "
                f"keeping the config value. Check the meta organism column or "
                f"genome.default before trusting variant calls."
            )
    elif sample_genomes:
        normalized = sample_genomes[0]
        if len(sample_genomes) > 1:
            logger.warning(
                f"{workflow}: samples carry several organisms {sample_genomes}; "
                f"using '{normalized}' for genome.default"
            )
        logger.info(
            f"{workflow}: genome.default is null; using the sample organism "
            f"'{normalized}' recorded in the meta"
        )
    else:
        raise ValueError(
            f"{workflow}: genome.default is null and the meta has no "
            f"'organism' column; set 'genome.default' in the config JSON or "
            f"record the organism in the meta, then rerun."
        )

    ref = references.get(normalized)
    if not ref:
        raise ValueError(
            f"{workflow}: 'genome.references' has no entry '{normalized}' "
            f"(from genome.default '{raw_default}'); "
            f"known entries: {sorted(references)}"
        )

    fasta_path = ref.get("fasta")
    if fasta_path and not ref.get("fai_index"):
        ref["fai_index"] = f"{fasta_path}.fai"
        logger.info(
            f"{workflow}: genome.fai_index not set; auto-filled '{ref['fai_index']}' "
            f"(genome_index rule builds it if missing)"
        )

    if not ref.get("sex_chroms"):
        logger.warning(
            f"{workflow}: genome.references.{normalized}.sex_chroms is not "
            f"defined; define it in the config genome field (field spec: "
            f"config/schema.json genome). No code fallback is applied."
        )

    genome_cfg["default"] = normalized
    datajson["genome"] = genome_cfg
    return ref

def _replace_server_paths(obj: Any, foreign_dirs: List[str], current_db: str) -> None:
    """Recursively replace foreign server database paths with current server's.

    For every string value that is path-like and starts with a foreign server's
    database directory, replace the prefix with the current server's database
    directory.  Operates in-place on dicts and lists.

    Args:
        obj: The dict/list/str to walk.
        foreign_dirs: Sorted (longest-first) foreign database directory prefixes.
        current_db: Current server's database directory.
    """
    if isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, str) and is_path_like(v):
                for foreign in foreign_dirs:
                    if v.startswith(foreign):
                        obj[k] = current_db + v[len(foreign):]
                        logger.info(f"[server_path] {v} -> {obj[k]}")
                        break
            else:
                _replace_server_paths(v, foreign_dirs, current_db)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            if isinstance(v, str) and is_path_like(v):
                for foreign in foreign_dirs:
                    if v.startswith(foreign):
                        obj[i] = current_db + v[len(foreign):]
                        logger.info(f"[server_path] {v} -> {obj[i]}")
                        break
            else:
                _replace_server_paths(v, foreign_dirs, current_db)

_GATK_TMP_RULES = (
    "gatk_index", "addReadsGroup", "MarkDuplicates",
    "collectHsMetrics", "BaseRecalibrator", "ApplyBQSR",
    "HaplotypeCaller", "filterHaplotypeCallerVcf",
    "SplitNCigarReads", "VarientCalling", "vcf_filter",
    "somaticMutect2", "filterMutectCalls",
    "gatk_population_haplotype_caller",
    "gatk_population_joint_genotyping",
)


def run_tmp_namespace(tmp_root: str, outdir: str) -> str:
    """Run-unique temp namespace directory under tmp_root.

    Deterministic per outdir ('run_' + sha1(abspath(outdir))[:8]): reruns of
    the same run dir share one namespace so a single cleanup collects all its
    residue, and distinct outdirs can never share a namespace. cleanup in
    run.py deletes exactly this directory and nothing else.
    """
    run_ns = "run_" + hashlib.sha1(
        os.path.abspath(outdir).encode("utf-8")).hexdigest()[:8]
    ns = os.path.join(tmp_root, run_ns)
    if os.path.normpath(ns) == os.path.join(os.path.sep, run_ns):
        raise ValueError(
            f"tmp_dir root {tmp_root!r} is the filesystem root; set 'tmp_dir' "
            "in the workflow config to a writable scratch dir (e.g. /tmp)")
    return ns


def _init_raw_json(
    datajson: Dict[str, Any],
    indir: str,
    outdir: str,
    raw_files: List[str],
    workflow: Optional[str] = None
) -> str:
    """Set common fields for raw.json: ROOT_DIR, indir, outdir, logdir, raw_files
    (under sample_params), tmp_dir (run 命名空间:tmp_root/run_<hash8>,
    temp-space-cleanup-hardening;tmp_root 保留原值作清理护栏与空间检查),
    Params.gatk.*.tmp-dir 统一派生 <tmp_dir>/gatk,显式 per-rule 值优先.

    Also detects the current server and rewrites any paths that reference a
    foreign server's database directory to use the current server's directory.
    """
    root_dir = os.path.dirname(__file__)
    logdir = os.path.join(outdir, "log")
    os.makedirs(logdir, exist_ok=True)
    tmp_root = datajson.get("tmp_dir") or "/tmp"
    tmp_dir = run_tmp_namespace(tmp_root, outdir)
    os.makedirs(tmp_dir, exist_ok=True)
    datajson["tmp_root"] = tmp_root
    datajson["tmp_dir"] = tmp_dir
    gatk_dir = os.path.join(tmp_dir, "gatk")
    os.makedirs(gatk_dir, exist_ok=True)
    gatk = datajson.setdefault("Params", {}).setdefault("gatk", {})
    for grule in _GATK_TMP_RULES:
        entry = gatk.setdefault(grule, {})
        if not entry.get("tmp-dir"):
            entry["tmp-dir"] = gatk_dir
    datajson["ROOT_DIR"] = root_dir
    wf = datajson.setdefault("Params", {}).setdefault("workflow", {})
    wf["indir"] = indir
    wf["outdir"] = outdir
    wf["logdir"] = logdir
    sp = datajson.setdefault("sample_params", {})
    sp["raw_files"] = raw_files

    current_db = _detect_current_server_db()
    if current_db is not None:
        foreign_dirs = sorted(
            (d for d in SERVER_DATABASE_DIR.values() if d != current_db),
            key=len, reverse=True,
        )
        if foreign_dirs:
            _replace_server_paths(datajson, foreign_dirs, current_db)

    return root_dir

def _classify_layouts(samples_info_dict: Dict[str, SampleInfo]) -> tuple[List[str], List[str]]:
    """Classify samples into paired/single by layout."""
    paired: List[str] = []
    single: List[str] = []
    for sid, info in samples_info_dict.items():
        if info.layout == "PE":
            paired.append(sid)
        elif info.layout == "SE":
            single.append(sid)
        else:
            logger.error(f"Unknown layout type for sample {sid}: {info.layout}")
    return paired, single

def _fill_organism_samples(datajson: Dict[str, Any],
                           samples_info_dict: Dict[str, SampleInfo]) -> None:
    org_map: Dict[str, List[str]] = {}
    for sid, info in samples_info_dict.items():
        org_map.setdefault(info.organism or "UNKNOWN", []).append(sid)
    datajson.setdefault("sample_params", {})["organism_samples"] = org_map


def _write_raw_json(datajson: Dict[str, Any], outdir: str) -> str:
    """Write raw.json and return its path."""
    path = os.path.join(outdir, "raw.json")
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(datajson, f, indent=2, ensure_ascii=False)
    return path

def runCoCulture(
        datajson: Dict[str,Any],
        samples_info_dict:Dict[str, SampleInfo],
        indir:str,
        outdir: str,
        raw_files: List[str],
    ):
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)
    outfiles = []
    paired_samples = []
    single_samples = []
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            outfiles.append(f"{outdir}/common/2_trimmed_fastq/{sample_id}/{sample_id}_1.fq.gz")
            outfiles.append(f"{outdir}/common/2_trimmed_fastq/{sample_id}/{sample_id}_2.fq.gz")
            outfiles.append(f"{outdir}/common/3_raw_bam/GRCh38/{sample_id}/{sample_id}.bam")
            outfiles.append(f"{outdir}/common/3_raw_bam/GRCm39/{sample_id}/{sample_id}.bam")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCm39/all_TEcount.tsv")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCh38/all_TEcount.tsv")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCm39/all_TEcount_name.tsv")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCh38/all_TEcount_name.tsv")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            outfiles.append(f"{outdir}/common/2_trimmed_fastq/{sample_id}/{sample_id}.single.fq.gz")
            outfiles.append(f"{outdir}/common/3_raw_bam/GRCm39/{sample_id}/{sample_id}.bam")
            outfiles.append(f"{outdir}/common/3_raw_bam/GRCh38/{sample_id}/{sample_id}.bam")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCm39/all_TEcount.tsv")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCh38/all_TEcount.tsv")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCm39/all_TEcount_name.tsv")
            outfiles.append(f"{outdir}/TEtranscripts/TEcount/GRCh38/all_TEcount_name.tsv")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")
    outfiles.append(f"{outdir}/disambiguate/disambiguate_qc.tsv")
    _co_genomes = ("GRCh38", "GRCm39")
    datajson.setdefault("sample_params", {})["genome_paired_samples"] = {g: list(paired_samples) for g in _co_genomes}
    datajson.setdefault("sample_params", {})["genome_single_samples"] = {g: list(single_samples) for g in _co_genomes}
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    return _write_raw_json(datajson, outdir)

def runMERIP(
        datajson: Dict[str, Any],
        samples_info_dict:Dict[str, SampleInfo],
        indir:str,
        outdir: str,
        raw_files: List[str],
    ):
    """
    Function: Prepare input JSON for MERIP workflow based on the provided model JSON template and sample information.
    Parameters:
    - input_json: Path to the model JSON template file.
    - samples_info_dict: A dictionary containing sample information, where keys are sample IDs and values are objects with attributes 'layout' and 'design'.
    - indir: Input directory containing raw data (e.g., FASTQ files).
    - outdir: Output directory where results will be stored.
    Returns:
    - instance_json: Path to the generated input JSON file that will be used for the MERIP workflow.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)

    paired_samples = []
    single_samples = []
    ip_samples = []
    input_samples = []
    treated_ip_samples = []
    treated_input_samples = []
    outfiles = []
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            outfiles.append(f"{outdir}/igv/{sample_id}/{sample_id}.dedup.bam")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            outfiles.append(f"{outdir}/igv/{sample_id}/{sample_id}.dedup.bam")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")

        if sample_info.design == "ip":
            ip_samples.append(sample_id)
        elif sample_info.design == "input":
            input_samples.append(sample_id)
        elif sample_info.design == "treated_ip":
            treated_ip_samples.append(sample_id)
        elif sample_info.design == "treated_input":
            treated_input_samples.append(sample_id)
        else:
            logger.error(f"Unknown design type for sample {sample_id}: {sample_info.design}")
    outfiles.append(f"{outdir}/exomePeak/sig_diff_peak_gene_names.xls")
    outfiles += _register_regionplot(datajson, samples_info_dict,
                                     ip_samples + input_samples + treated_ip_samples + treated_input_samples,
                                     outdir, "MERIP")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["ip_samples"] = ip_samples
    datajson["sample_params"]["input_samples"] = input_samples
    datajson["sample_params"]["treated_ip_samples"] = treated_ip_samples
    datajson["sample_params"]["treated_input_samples"] = treated_input_samples
    return _write_raw_json(datajson, outdir)


def runCLIP(
        datajson: Dict[str, Any],
        samples_info_dict:Dict[str, SampleInfo],
        indir:str,
        outdir: str,
        raw_files: List[str],
    ):
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)
    outfiles = []
    paired_samples = []
    single_samples = []
    wf = datajson.setdefault("Params", {}).setdefault("workflow", {})
    aligner = datajson.pop("aligner", None) or wf.get("aligner") or "star"
    wf["aligner"] = aligner
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            outfiles.append(f"{outdir}/cutadapt/{sample_id}/{sample_id}_1.fq.gz")
            outfiles.append(f"{outdir}/cutadapt/{sample_id}/{sample_id}_2.fq.gz")
            if aligner == "star":
                outfiles.append(f"{outdir}/star/{sample_id}/{sample_id}.bam")
            elif aligner == "hisat2":
                outfiles.append(f"{outdir}/hisat2/{sample_id}.bam")
            outfiles.append(f"{outdir}/fastqc/raw/{sample_id}/{sample_id}.fastqc.raw.txt")
            outfiles.append(f"{outdir}/fastqc/trimmed/{sample_id}/{sample_id}.fastqc.trimmed.txt")
            outfiles.append(f"{outdir}/PureCLIP/{sample_id}.pureclip.sites.bed")
            outfiles.append(f"{outdir}/bedtools/{sample_id}/{sample_id}.bed")
            outfiles.append(f"{outdir}/bedtools/{sample_id}/{sample_id}.plus.bw")
            outfiles.append(f"{outdir}/bedtools/{sample_id}/{sample_id}.minus.bw")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            outfiles.append(f"{outdir}/cutadapt/{sample_id}/{sample_id}.single.fq.gz")
            if aligner == "star":
                outfiles.append(f"{outdir}/star/{sample_id}/{sample_id}.bam")
            elif aligner == "hisat2":
                outfiles.append(f"{outdir}/hisat2/{sample_id}.bam")
            outfiles.append(f"{outdir}/fastqc/raw/{sample_id}/{sample_id}.fastqc.raw.txt")
            outfiles.append(f"{outdir}/fastqc/trimmed/{sample_id}/{sample_id}.fastqc.trimmed.txt")
            outfiles.append(f"{outdir}/PureCLIP/{sample_id}.pureclip.sites.bed")
            outfiles.append(f"{outdir}/bedtools/{sample_id}/{sample_id}.bed")
            outfiles.append(f"{outdir}/bedtools/{sample_id}/{sample_id}.plus.bw")
            outfiles.append(f"{outdir}/bedtools/{sample_id}/{sample_id}.minus.bw")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")
    outfiles.append(f"{outdir}/track/igv_track_iclip.html")
    outfiles.append(f"{outdir}/track/ucsc_track_iclip.txt")
    outfiles += _register_regionplot(datajson, samples_info_dict,
                                     paired_samples + single_samples,
                                     outdir, "CLIP")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["Params"]["bamCoverage"]["offset"] = "-1"
    datajson["Params"]["bamCoverage"]["binSize"] = 1
    _bc = datajson["Params"].setdefault("bamCoverage", {})
    _bc.setdefault("bamCoverage", {})["normalizeUsing"] = "CPM"
    _bc.setdefault("wig", {})["normalizeUsing"] = "CPM"
    datajson["Params"]["bamCoverage"]["extendReads"] = 1
    _star_align = datajson["Params"].setdefault("star", {}).setdefault("star_align", {})
    _star_align["alignEndsType"] = "Extend5pOfRead1"
    _star_align["outFilterMismatchNoverReadLmax"] = 0.04
    _star_align["outFilterMismatchNmax"] = 999
    _star_align["outFilterMultimapNmax"] = 999
    return _write_raw_json(datajson, outdir)

def runPacVar(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        group_pairs: List[CompareGroupPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for PacVar (PacBio variant calling) workflow.

    Step gating is driven entirely by `Params.<step>.enabled` flags
    (snv, sv, phase, repeat, telomere, eccdna) and `Params.snv_caller`.
    The subworkflow declares every module unconditionally; this function
    decides which outfiles (and therefore which DAG leaves) are requested.

    `Params.sv.enabled` additionally gates the SV comparison analysis
    (modules/sv). Comparisons follow the DESeq2 group_pairs design (name ->
    group names + sample name lists), derived from the design model group
    pairs.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, "PacVar")
    _fill_organism_samples(datajson, samples_info_dict)
    outfiles: List[str] = []
    samples: List[str] = []
    params = datajson.get("Params", {})

    snv_caller = params.get("snv_caller", "deepvariant")
    enable_snp = _enabled(datajson, "snv")
    enable_sv = _enabled(datajson, "sv")
    enable_phase = _enabled(datajson, "phase")
    enable_repeat = _enabled(datajson, "repeat")
    enable_telomere = _enabled(datajson, "telomere")
    _fill_hifiasm_enabled(datajson, "PacVar")
    if enable_telomere:
        enable_telomere = _telomere_skip_unavailable_methods(
            datajson, "PacVar", f"{outdir}/repeat/centromere",
            list(samples_info_dict))
    enable_eccdna = _enabled(datajson, "decoil")
    _sawfish_params = params.get("sawfish", {}) or {}
    enable_cnv = bool(_sawfish_params.get("enabled", False))
    cnv_call_sv = bool(_sawfish_params.get("call_sv", False))

    _genome_ref = _resolve_genome_ref(datajson, samples_info_dict, "PacVar")
    _genome_name = datajson["genome"]["default"]
    for sample_id, sample_info in samples_info_dict.items():
        samples.append(sample_id)
        if enable_snp:
            if snv_caller == "deepvariant":
                outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.vcf.gz")
                outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.vcf.gz.csi")
            elif snv_caller == "gatk4":
                outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.filtered.vcf.gz")
                outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.filtered.vcf.gz.csi")
        if enable_sv:
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.vcf.gz.csi")
        if enable_phase and enable_snp and enable_sv:
            outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.phased.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.phased.vcf.gz")
        if enable_repeat and _genome_ref.get("repeat_bed"):
            outfiles.append(f"{outdir}/repeat/trgt/genotype/{sample_id}/{sample_id}.trgt.vcf.gz")
            _trgt_fmts = (datajson.get("Params", {}).get("trgt", {})
                          .get("trgt_plot", {}).get("formats") or ["png"])
            if isinstance(_trgt_fmts, str):
                _trgt_fmts = [_trgt_fmts]
            outfiles += _figs(
                f"{outdir}/repeat/trgt/plot/{sample_id}/{sample_id}.trgt.repeat",
                _trgt_fmts)

    if enable_cnv:
        outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.cnv.vcf.gz")
        outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.cnv.vcf.gz.csi")
        outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish_cnv_summary.tsv")
        if cnv_call_sv:
            outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.sv.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.sv.vcf.gz.csi")

    genome_gtf = _genome_ref.get("gtf")
    if enable_eccdna and genome_gtf:
        for sample_id in samples:
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/reconstruct.bed")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/reconstruct.ecDNA.bed")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/reconstruct.ecDNA.filtered.bed")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/summary.txt")
            _decoil_plot_fmts = (datajson.get("Params", {}).get("decoil", {})
                                 .get("plot", {}).get("formats") or ["png"])
            if isinstance(_decoil_plot_fmts, str):
                _decoil_plot_fmts = [_decoil_plot_fmts]
            outfiles += _figs(
                f"{outdir}/eccdna/sample/{sample_id}/visualization/decoil_stats",
                _decoil_plot_fmts)
            _decoil_structure_fmts = (datajson.get("Params", {}).get("decoil", {})
                                      .get("structure", {}).get("formats") or ["png"])
            if isinstance(_decoil_structure_fmts, str):
                _decoil_structure_fmts = [_decoil_structure_fmts]
            outfiles += _figs(
                f"{outdir}/eccdna/sample/{sample_id}/visualization/decoil_structure",
                _decoil_structure_fmts)
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/decoil_structure_genes.tsv")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/igv_ecdna.html")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/ucsc_track.txt")
        _decoil_compare_fmts = (datajson.get("Params", {}).get("decoil", {})
                                .get("compare", {}).get("formats") or ["png"])
        if isinstance(_decoil_compare_fmts, str):
            _decoil_compare_fmts = [_decoil_compare_fmts]
        outfiles += _figs(f"{outdir}/eccdna/analysis/compare/decoil_compare",
                          _decoil_compare_fmts)
        outfiles.append(f"{outdir}/eccdna/analysis/compare/decoil_compare_shared_unique.tsv")

        # eccdna/family subtool: cohort-level breakpoint families + gene annotation + figure
        _ecc_family = (params.get("eccdna", {}).get("family", {}) or {})
        if _ecc_family.get("enabled", True):
            outfiles += [
                f"{outdir}/eccdna/analysis/family/breakpoint_families.tsv",
                f"{outdir}/eccdna/analysis/family/breakpoint_family_genes.tsv",
                f"{outdir}/eccdna/analysis/family/breakpoint_family_genes_structures.tsv",
            ]
            _ecc_family_fmts = _ecc_family.get("formats") or ["png"]
            if isinstance(_ecc_family_fmts, str):
                _ecc_family_fmts = [_ecc_family_fmts]
            outfiles += _figs(f"{outdir}/eccdna/analysis/family/breakpoint_families",
                              _ecc_family_fmts)

        # eccdna/repeat subtool: repeat content at breakpoints / bodies / junctions + figure
        _ecc_repeat = (params.get("eccdna", {}).get("repeat", {}) or {})
        if _ecc_repeat.get("enabled", True):
            if _genome_ref.get("rmsk_gtf"):
                outfiles += [
                    f"{outdir}/eccdna/analysis/repeat/breakpoint_loci.tsv",
                    f"{outdir}/eccdna/analysis/repeat/breakpoint_window_summary.tsv",
                    f"{outdir}/eccdna/analysis/repeat/breakpoint_family_composition.tsv",
                    f"{outdir}/eccdna/analysis/repeat/ecdna_regions.tsv",
                    f"{outdir}/eccdna/analysis/repeat/ecdna_repeat_enrichment_class.tsv",
                    f"{outdir}/eccdna/analysis/repeat/ecdna_repeat_enrichment_family.tsv",
                    f"{outdir}/eccdna/analysis/repeat/ecdna_repeat_per_sample.tsv",
                    f"{outdir}/eccdna/analysis/repeat/junction_microhomology.tsv",
                    f"{outdir}/eccdna/analysis/repeat/microhomology_summary.tsv",
                ]
                _ecc_repeat_fmts = _ecc_repeat.get("formats") or ["png"]
                if isinstance(_ecc_repeat_fmts, str):
                    _ecc_repeat_fmts = [_ecc_repeat_fmts]
                outfiles += _figs(
                    f"{outdir}/eccdna/analysis/repeat/eccdna_repeats_summary",
                    _ecc_repeat_fmts)
            else:
                logger.warning(
                    "PacVar: Params.eccdna.repeat.enabled=true but "
                    "genome.references.<g>.rmsk_gtf is missing; skipping "
                    "eccDNA repeat outfiles."
                )
    elif enable_eccdna:
        logger.warning(
            "PacVar: Params.decoil.enabled=true but genome.gtf is missing; "
            "Decoil requires a gene annotation GTF. Skipping eccDNA outfiles."
        )

    if enable_telomere:
        _TEL_METHODS = ("telogator2", "assembly_scan", "read_density", "tidk", "telseq")
        tel_methods = params.get("telomere", {}).get("method") or list(_TEL_METHODS)
        if isinstance(tel_methods, str):
            tel_methods = [tel_methods]
        _bad = [m for m in tel_methods if m not in _TEL_METHODS]
        if _bad:
            raise ValueError(
                f"PacVar: Params.telomere.method has unknown method(s) {_bad}; "
                f"valid methods: {list(_TEL_METHODS)}."
            )
        _tel_fmts = params.get("telomere", {}).get("formats") or ["png"]
        if isinstance(_tel_fmts, str):
            _tel_fmts = [_tel_fmts]
        for sample_id in samples:
            if "telogator2" in tel_methods:
                outfiles.append(f"{outdir}/telomere/length/telogator2/{sample_id}/tlens_by_allele.tsv")
                outfiles.append(f"{outdir}/telomere/length/telogator2/{sample_id}/all_final_alleles.png")
                outfiles.append(f"{outdir}/telomere/length/telogator2/{sample_id}/violin_atl.png")
            if "assembly_scan" in tel_methods:
                outfiles.append(f"{outdir}/telomere/length/assembly_scan/{sample_id}/{sample_id}_assembly_telomere_stats.txt")
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/assembly_scan/{sample_id}/{sample_id}_assembly_telomere_length.{_f}")
            if "read_density" in tel_methods:
                outfiles.append(f"{outdir}/telomere/length/read_density/{sample_id}/{sample_id}_read_telomere_stats.txt")
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/read_density/{sample_id}/{sample_id}_read_telomere_content.{_f}")
            if "tidk" in tel_methods:
                outfiles.append(f"{outdir}/telomere/length/tidk/{sample_id}/{sample_id}_tidk_telomeres.tsv")
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/tidk/{sample_id}/{sample_id}_tidk_telomeres.{_f}")
            if "telseq" in tel_methods:
                outfiles.append(f"{outdir}/telomere/length/telseq/{sample_id}/{sample_id}_telseq.tsv")
                outfiles.append(f"{outdir}/telomere/length/telseq/{sample_id}/{sample_id}_telseq_stats.txt")
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/telseq/{sample_id}/{sample_id}_telseq.{_f}")
            if ("assembly_scan" in tel_methods or "read_density" in tel_methods
                    or "telseq" in tel_methods):
                for _p in ("reference_telomere_tracts.bed", "reference_its_blacklist.bed",
                           "reference_ref_arm_telomeres.tsv", "reference_genome_size.txt",
                           "reference_genome_tel_gc_length.txt",
                           "reference_ref_telomere_stats.txt"):
                    outfiles.append(f"{outdir}/telomere/length/ref_annot/{_p}")
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/ref_annot/reference_ref_telomere_lengths.{_f}")
            if "read_density" in tel_methods:
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/read_density/combined.{_f}")
            if "telseq" in tel_methods:
                for _f in _tel_fmts:
                    outfiles.append(f"{outdir}/telomere/length/telseq/combined.{_f}")
            _dq_bed = ((params.get("telomere", {}).get("depth_qc", {})
                        or {}).get("telomere_bed"))
            if _dq_bed:
                outfiles.append(f"{outdir}/telomere/length/depth_qc/{sample_id}/{sample_id}_telomere_region_depth_stats.txt")
            outfiles.append(f"{outdir}/telomere/composition/telomere_summary.tsv")
            outfiles.append(f"{outdir}/telomere/composition/telomere_composition.tsv")
            for _f in _tel_fmts:
                outfiles.append(f"{outdir}/telomere/composition/telomere_length_violin.{_f}")
            if "assembly_scan" in tel_methods:
                outfiles.append(f"{outdir}/telomere/regions/{sample_id}/{sample_id}.telomere.bed")
            if (_enabled(datajson, "hifiasm") or all(
                    os.path.exists(f"{outdir}/repeat/centromere/{s}/assembly/"
                                   f"asm.bp.p_ctg.fa") for s in samples)):
                outfiles.append(f"{outdir}/repeat/centromere/{sample_id}/{sample_id}.centromere_stats.txt")

    for sample_id in samples:
        _register_hifiasm_qc(outfiles, datajson, f"{outdir}/repeat/centromere", sample_id)

    sv_params = datajson.get("Params", {}).get("sv", {})
    _validate_te_lib(datajson, "PacVar")
    _fill_mei_rm_species(datajson, "PacVar")
    _fill_telomere_species(datajson, "PacVar")
    _fill_telomere_n_chrom_arms(datajson, "PacVar")
    _fill_expected_chrom_ends(datajson, "PacVar")
    _fill_repeatmasker_species(datajson, "PacVar")
    comparisons = {f"{gp.ctr_group_name}_vs_{gp.exp_group_name}": {
        "control_group_name": gp.ctr_group_name,
        "experimental_group_name": gp.exp_group_name,
        "control_samples": gp.ctr_sample_ids,
        "experimental_samples": gp.exp_sample_ids,
    } for gp in group_pairs}
    if enable_sv and not comparisons:
        logger.warning(
            "PacVar: Params.sv.enabled=true but no SV comparisons are defined; "
            "declare comparisons in the design JSON (--design) or the meta design column. "
            "Skipping SV comparison outputs."
        )
    if enable_sv and comparisons:
        sv_outdir = f"{outdir}/variation/germline_sv_analysis"
        _vep_outdir_sv = f"{sv_outdir}/vep"
        _vep_ok = _fill_vep_params(datajson, "PacVar", _genome_name,
                                   _genome_ref.get("custom_gtf"),
                                   _genome_ref.get("custom_fasta"))
        if _vep_ok:
            _vep_params = datajson.setdefault("Params", {}).setdefault("vep", {})
            _vep_units = dict(_vep_params.get("unit_vcf_dict") or {})
            for name in comparisons:
                _vep_units[name] = f"{sv_outdir}/{name}/{name}_only.vcf"
            _vep_params["unit_vcf_dict"] = _vep_units
        else:
            logger.warning(
                f"PacVar: VEP resources unavailable for genome "
                f"'{_genome_name}'; skipping VEP annotation (vep.tab) and "
                f"VEP-dependent outputs (sv_go_kegg, sv_oncoprint)")
        sv_genes = (datajson.get("Params", {}).get("sv", {})
                    .get("sv_gene_model", {}).get("genes") or [])
        sv_oncoprint = sv_params.get("oncoprint") or {}
        known_samples = set(samples_info_dict)
        for name, c in comparisons.items():
            for key in ("control_samples", "experimental_samples"):
                unknown = [s for s in (c.get(key) or []) if s not in known_samples]
                if unknown:
                    logger.warning(
                        f"PacVar: design comparison '{name}'.{key} lists "
                        f"samples not in the meta: {unknown}"
                    )
            base = f"{sv_outdir}/{name}"
            outfiles.append(f"{base}/{name}_merged.vcf")
            outfiles.append(f"{base}/{name}_only.vcf")
            if _vep_ok:
                outfiles.append(f"{_vep_outdir_sv}/{name}/{name}.vep.tab")
            outfiles.append(f"{base}/repeatmasker/repeatmasker.done")
            outfiles.append(f"{base}/statistics/statistics.done")
            outfiles.append(f"{base}/circos/circos.done")
            if (datajson.get("Params", {}).get("sv", {}).get("mei", {}) or {}).get("enabled", True):
                outfiles.append(f"{base}/mei/mei.done")
            sv_tra_bp_motif = sv_params.get("tra_bp_motif", {}) or {}
            if sv_tra_bp_motif.get("enabled", True):
                outfiles.append(f"{base}/tra_te/tra_te.done")
                outfiles.append(f"{base}/tra_te/tra_event_checkpoint.tsv")
                outfiles.append(f"{base}/tra_te/bp_motif/bp_motif.done")
                outfiles.append(f"{base}/tra_te/bp_motif/verify_te_strata.tsv")
                if (sv_tra_bp_motif.get("homer", {}) or {}).get("enabled", True):
                    outfiles.append(f"{base}/tra_te/bp_motif/homer/homer.done")
            if sv_genes:
                outfiles.append(f"{base}/gene_model/gene_model.done")
        outfiles.append(f"{sv_outdir}/sv_diff_analysis/sv_diff_analysis.done")
        if sv_oncoprint.get("cosmic_file"):
            if _vep_ok:
                outfiles.append(f"{sv_outdir}/sv_oncoprint/oncoprint_matrix.csv")
            else:
                logger.warning(
                    "PacVar: Params.sv.oncoprint skipped - VEP resources "
                    "unavailable")
        svgokegg_params = datajson.get("Params", {}).get("function", {}).get("sv_go_kegg", {}) or {}
        if svgokegg_params.get("enabled"):
            if not _vep_ok:
                logger.warning(
                    "PacVar: Params.function.sv_go_kegg skipped - VEP "
                    "resources unavailable")
            else:
                svgokegg_species = resolve_genome(_genome_name,"alias")
                if svgokegg_species not in ("human", "mouse", "macaque"):
                    raise ValueError(
                        "PacVar: Params.function.sv_go_kegg.enabled=true requires "
                        "Params.function.sv_go_kegg.species to be one of "
                        f"human/mouse/macaque (got: {svgokegg_species!r})."
                    )
                datajson["Params"]["function"]["sv_go_kegg"]["species"] = svgokegg_species
                for name in comparisons:
                    outfiles.append(f"{sv_outdir}/{name}/sv_go_kegg/sv_go_kegg.done")

    datajson["sample_params"]["samples"] = samples
    outfiles += _register_regionplot(datajson, samples_info_dict, samples, outdir, "PacVar")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    return _write_raw_json(datajson, outdir)

def runMutation(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        designPairs: List[DesignPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
        group_pairs: Optional[List[CompareGroupPair]] = None,
    ):
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, workflow="Mutation")
    _genome_ref = _resolve_genome_ref(datajson, samples_info_dict, "Mutation")
    _ASSAY_TO_CNVKIT_METHOD = {
        "wgs": "wgs", "exome": "hybrid", "wes": "hybrid",
        "panel": "amplicon", "amplicon": "amplicon",
    }
    assays = sorted({(info.assay or "").strip().lower() for info in samples_info_dict.values()} - {""})
    if assays:
        if len(assays) > 1:
            raise ValueError(
                f"Mutation: meta assay column holds mixed assay types {assays}; "
                "CNVkit needs a single sequencing method per run."
            )
        method = _ASSAY_TO_CNVKIT_METHOD.get(assays[0])
        if method is None:
            raise ValueError(
                f"Mutation: unknown meta assay '{assays[0]}'; expected one of "
                f"{sorted(_ASSAY_TO_CNVKIT_METHOD)}"
            )
        configured = datajson["Params"].setdefault("cnvkit", {}).get("method")
        if configured != method:
            logger.info(
                f"Mutation: meta assay '{assays[0]}' -> Params.cnvkit.method "
                f"'{configured}' overridden to '{method}'"
            )
        datajson["Params"]["cnvkit"]["method"] = method
    outfiles = []
    paired_samples = []
    single_samples = []
    mutect2_samples = []
    sample_somatic_vcf_dict = {}
    sample_group_dict = {}
    paired_design = []
    _ref_entry = datajson["genome"]["references"][datajson["genome"]["default"]]
    if _ref_entry.get("targets"):
        _targets = _ref_entry["targets"]
    elif assays and datajson["Params"]["cnvkit"].get("method") == "hybrid":
        _targets = f"{outdir}/common/5_targets_bed/targets.bed"
        outfiles.append(_targets)
        _ref_entry["targets"] = _targets
    else:
        _targets = None
        _ref_entry["targets"] = None
    for designPair in designPairs:
        somatic_file = f"{outdir}/variation/somatic_snv_indel/{designPair.ctr_sample_id}_vs_{designPair.exp_sample_id}/{designPair.ctr_sample_id}_vs_{designPair.exp_sample_id}.filtered.vcf.gz"
        sample_somatic_vcf_dict[designPair.exp_sample_id] = somatic_file
        sample_group_dict[designPair.exp_sample_id] = designPair.exp_group
        outfiles.append(somatic_file)
        mutect2_samples.append(designPair.ctr_sample_id)
        mutect2_samples.append(designPair.exp_sample_id)
        paired_design.append({"control": designPair.ctr_sample_id, "experimental": designPair.exp_sample_id})

    datajson["sample_params"]["paired_design"] = paired_design
    pair_strains = {}
    for designPair in designPairs:
        strain = getattr(samples_info_dict.get(designPair.exp_sample_id), "strain", None)
        if strain:
            pair_strains[designPair.exp_sample_id] = strain
    datajson["sample_params"]["pair_strains"] = pair_strains
    if pair_strains:
        logger.info(f"Mutation: strain-aware germline filtering enabled for pairs: {pair_strains}")
    _cnv_cfg = datajson["Params"].setdefault("cnvkit", {})
    _paired_map = {
        rec["experimental"]: rec["control"]
        for rec in paired_design
        if rec.get("experimental") and rec.get("control")
    }
    _cnv_mode = _cnv_cfg.get("mode") or "auto"
    if _cnv_mode == "auto":
        _cnv_mode = "paired" if _paired_map else (
            "pooled" if (datajson["sample_params"].get("control_samples") or []) else "flat"
        )
        _cnv_cfg["mode"] = _cnv_mode
        logger.info(f"Mutation: cnvkit mode auto -> {_cnv_mode} "
                    f"(design pairs: {len(_paired_map)}, "
                    f"control_samples: {len(datajson['sample_params'].get('control_samples') or [])})")
    if _cnv_mode == "paired" and not _paired_map:
        raise ValueError(
            "Mutation: Params.cnvkit.mode 'paired' requires matched normal "
            "samples in the meta design; none found. Use mode 'pooled' (with "
            "control_samples) or 'flat'."
        )
    if _cnv_mode == "pooled" and not (datajson["sample_params"].get("control_samples") or []):
        raise ValueError(
            "Mutation: Params.cnvkit.mode 'pooled' requires "
            "sample_params.control_samples; none found. Use mode 'flat' "
            "or provide a normal panel."
        )
    if _cnv_mode == "paired":
        datajson["sample_params"]["control_samples"] = []
    for _cnv_rule in ("cnvkit_reference", "cnvkit_batch", "cnvkit_paired"):
        _cnv_sub = _cnv_cfg.setdefault(_cnv_rule, {})
        _cnv_sub["mode"] = _cnv_mode
        if _cnv_cfg.get("method"):
            _cnv_sub["method"] = _cnv_cfg["method"]
    for sample_id, sample_info in samples_info_dict.items():

        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            outfiles.append(f"{outdir}/common/3_sorted_bam/{sample_id}/{sample_id}_flagstat.txt")
            if sample_id in mutect2_samples:
                logger.info(f"Sample {sample_id} is involved in mutect2 analysis, skipping germline workflow for this sample.")
                continue
            outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.filtered.vcf.gz")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            outfiles.append(f"{outdir}/common/3_sorted_bam/{sample_id}/{sample_id}_flagstat.txt")
            if sample_id in mutect2_samples:
                logger.info(f"Sample {sample_id} is involved in mutect2 analysis, skipping germline workflow for this sample.")
                continue
            outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.filtered.vcf.gz")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")
    if designPairs:
        _spectrum_fmts = (datajson.get("Params", {}).get("somatic_spectrum", {})
                          .get("plot", {}).get("formats") or ["png"])
        if isinstance(_spectrum_fmts, str):
            _spectrum_fmts = [_spectrum_fmts]
        outfiles += _figs(f"{outdir}/stability/spectrum/somatic_spectrum_stacked_bar",
                          _spectrum_fmts)
        outfiles += _figs(f"{outdir}/stability/spectrum/somatic_spectrum_heatmap",
                          _spectrum_fmts)
        outfiles.append(f"{outdir}/stability/spectrum/somatic_spectrum.csv")
        outfiles.append(f"{outdir}/stability/spectrum/somatic_spectrum_per_sample.csv")
        outfiles.append(f"{outdir}/stability/spectrum/somatic_spectrum_sample_stats.csv")
        _sig_cfg = datajson["Params"].get("somatic_spectrum", {}).get("signature", {}) or {}
        if _sig_cfg.get("enabled"):
            _sig_mode = str(_sig_cfg.get("mode", "both")).lower()
            _sig_mode = _nmf_sample_guard(
                _sig_cfg, len(sample_somatic_vcf_dict), _sig_mode)
            if _sig_mode in ("refit", "both"):
                _sig_fmts = (datajson.get("Params", {}).get("somatic_spectrum", {})
                             .get("signature", {}).get("formats") or ["png"])
                if isinstance(_sig_fmts, str):
                    _sig_fmts = [_sig_fmts]
                for _f in ("signature_refit_exposures.csv",
                           "signature_refit_exposure_fractions.csv",
                           "signature_refit_family_exposures.csv",
                           "signature_refit_summary.csv"):
                    outfiles.append(f"{outdir}/stability/spectrum/{_f}")
                for _b in ("signature_refit_exposure_stacked_bar",
                           "signature_refit_exposure_heatmap",
                           "signature_refit_signature_cosine"):
                    outfiles += _figs(f"{outdir}/stability/spectrum/{_b}",
                                      _sig_fmts)
            if _sig_mode in ("nmf", "both"):
                _sig_fmts = (datajson.get("Params", {}).get("somatic_spectrum", {})
                             .get("signature", {}).get("formats") or ["png"])
                if isinstance(_sig_fmts, str):
                    _sig_fmts = [_sig_fmts]
                for _f in ("signature_nmf_signatures.csv",
                           "signature_nmf_exposures.csv",
                           "signature_nmf_rank_diagnostics.csv",
                           "signature_nmf_cosmic_similarity.csv",
                           "signature_nmf_cosmic_best_match.csv"):
                    outfiles.append(f"{outdir}/stability/spectrum/{_f}")
                for _b in ("signature_nmf_rank_diagnostics",
                           "signature_nmf_exposures_stacked_bar",
                           "signature_nmf_cosmic_match"):
                    outfiles += _figs(f"{outdir}/stability/spectrum/{_b}",
                                      _sig_fmts)

    all_samples = paired_samples + single_samples

    if _targets:
        for sample_id in all_samples:
            outfiles.append(f"{outdir}/common/4_markdup_bam/{sample_id}/{sample_id}.hs_metrics.txt")

    if _enabled(datajson, "fragment_size"):
        outfiles.append(f"{outdir}/results/fragment_size/fragment/FragmentSize.txt")
        _frag_fmts = (datajson.get("Params", {}).get("fragment_size", {})
                      .get("plotFragmentSize", {}).get("formats") or ["png"])
        if isinstance(_frag_fmts, str):
            _frag_fmts = [_frag_fmts]
        outfiles += _figs(f"{outdir}/results/fragment_size/fragment/FragmentSize",
                          _frag_fmts)

    if _enabled(datajson, "manta"):
        for designPair in designPairs:
            outfiles.append(f"{outdir}/variation/somatic_sv/{designPair.ctr_sample_id}_vs_{designPair.exp_sample_id}/results/variants/somaticSV.vcf.gz")
        for sample_id in all_samples:
            if sample_id in mutect2_samples:
                logger.info(f"Sample {sample_id} is involved in manta somatic analysis, skipping germline SV workflow for this sample.")
                continue
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/results/variants/candidateSV.vcf.gz")

    if _enabled(datajson, "msi") and designPairs:
        for designPair in designPairs:
            outfiles.append(
                f"{outdir}/stability/msi/{designPair.exp_sample_id}/"
                f"{designPair.exp_sample_id}_msi_pro.tsv")
        outfiles.append(f"{outdir}/stability/msi/msi_input.txt")
        _msi_fmts = (datajson.get("Params", {}).get("msi", {})
                     .get("msi_plot", {}).get("formats") or ["jpg"])
        if isinstance(_msi_fmts, str):
            _msi_fmts = [_msi_fmts]
        outfiles += _figs(f"{outdir}/stability/msi/msi_barplot", _msi_fmts)

    if _enabled(datajson, "hrd") and designPairs:
        _hrd_cfg = datajson.setdefault("Params", {}).setdefault("hrd", {})
        if not _hrd_cfg.get("reference"):
            _hrd_genome = str(datajson.get("genome", {}).get("default") or "")
            _hrd_reference = GENOME_HRD_REFERENCE.get(_hrd_genome)
            if not _hrd_reference:
                raise ValueError(
                    f"genome '{_hrd_genome}' has no GENOME_HRD_REFERENCE entry in "
                    "node.py; set Params.hrd.reference (grch38/grch37/mouse) "
                    "explicitly in the config JSON — never guess a reference build"
                )
            _hrd_cfg["reference"] = _hrd_reference
            logger.info(f"hrd reference: {_hrd_reference} (from genome.default={_hrd_genome})")
        for designPair in designPairs:
            outfiles.append(
                f"{outdir}/stability/hrd/{designPair.exp_sample_id}/"
                f"{designPair.exp_sample_id}.seqz.gz")
            outfiles.append(
                f"{outdir}/stability/hrd/{designPair.exp_sample_id}/"
                f"{designPair.exp_sample_id}_hrd.tsv")
        outfiles.append(f"{outdir}/stability/hrd/hrd_summary.tsv")

    if _enabled(datajson, "cnvkit"):
        if _cnv_mode == "paired":
            for sample_id in _paired_map:
                outfiles.append(f"{outdir}/variation/cnv/{sample_id}/{sample_id}.cnr")
                outfiles.append(f"{outdir}/variation/cnv/{sample_id}/{sample_id}.cns")
        else:
            for sample_id in all_samples:
                outfiles.append(f"{outdir}/variation/cnv/{sample_id}/{sample_id}.cnr")
                outfiles.append(f"{outdir}/variation/cnv/{sample_id}/{sample_id}.cns")
            if _cnv_mode == "pooled":
                outfiles.append(f"{outdir}/variation/cnv/reference/reference.cnn")

    if _enabled(datajson, "burden"):
        burden_cfg = datajson["Params"].setdefault("burden", {})
        snv_vcf_dict = dict(sample_somatic_vcf_dict)
        sv_vcf_dict = {
            designPair.exp_sample_id:
                f"{outdir}/variation/somatic_sv/{designPair.ctr_sample_id}_vs_{designPair.exp_sample_id}/results/variants/somaticSV.vcf.gz"
            for designPair in designPairs
        }
        if _cnv_mode == "paired":
            burden_cnv_samples = list(_paired_map)
        else:
            burden_cnv_samples = list(all_samples)
        cnv_dict = {
            sample_id: f"{outdir}/variation/cnv/{sample_id}/{sample_id}.cns"
            for sample_id in burden_cnv_samples
        }
        for key, derived in (("sample_snv_vcf_dict", snv_vcf_dict),
                             ("sample_sv_vcf_dict", sv_vcf_dict),
                             ("sample_cnv_dict", cnv_dict)):
            if not burden_cfg.get(key):
                burden_cfg[key] = derived
        _burden_snvi = burden_cfg.setdefault("burden_snv_indel", {})
        _vep_outdir = f"{outdir}/stability/vep"
        if _burden_snvi.get("annotate", True):
            _mutation_genome = str(datajson.get("genome", {}).get("default") or "")
            _vep_ok = _fill_vep_params(datajson, "Mutation",
                                       _mutation_genome,
                                       _genome_ref.get("custom_gtf"),
                                       _genome_ref.get("custom_fasta"))
            if _vep_ok:
                _raw_snv_vcfs = dict(burden_cfg["sample_snv_vcf_dict"])
                _vep_params = datajson.setdefault("Params", {}).setdefault("vep", {})
                _vep_units = dict(_vep_params.get("unit_vcf_dict") or {})
                _vep_units.update(_raw_snv_vcfs)
                _vep_params["unit_vcf_dict"] = _vep_units
                burden_cfg["sample_snv_vcf_dict"] = {
                    sample_id: f"{_vep_outdir}/{sample_id}/{sample_id}.vep.vcf"
                    for sample_id in _raw_snv_vcfs
                }
            else:
                _burden_snvi["annotate"] = False
                logger.warning(
                    f"Mutation: genome '{_mutation_genome}' has no VEP "
                    f"resources; skipping VEP annotation of sample SNV VCFs "
                    f"and running burden without consequence annotation")
        for sample_id in burden_cfg["sample_snv_vcf_dict"]:
            outfiles.append(f"{outdir}/stability/burden/{sample_id}/{sample_id}.snv_indel_burden.tsv")
        for sample_id in burden_cfg["sample_sv_vcf_dict"]:
            outfiles.append(f"{outdir}/stability/burden/{sample_id}/{sample_id}.sv_burden.tsv")
        for sample_id in burden_cfg["sample_cnv_dict"]:
            outfiles.append(f"{outdir}/stability/burden/{sample_id}/{sample_id}.cnv_burden.tsv")
        if (burden_cfg["sample_snv_vcf_dict"] or burden_cfg["sample_sv_vcf_dict"]
                or burden_cfg["sample_cnv_dict"]):
            outfiles.append(f"{outdir}/stability/burden/burden_summary.tsv")

    if _enabled(datajson, "variantmap"):
        _vm_burden = datajson["Params"].setdefault("burden", {})
        if _vm_burden.get("burden_snv_indel", {}).get("annotate", True):
            variantmap_cfg = datajson["Params"].setdefault("variantmap", {})
            if not variantmap_cfg.get("sample_vep_vcf_dict"):
                variantmap_cfg["sample_vep_vcf_dict"] = {
                    sample_id: f"{outdir}/stability/vep/{sample_id}/{sample_id}.vep.vcf"
                    for sample_id in (_vm_burden.get("sample_snv_vcf_dict") or {})
                }
            if not variantmap_cfg.get("sample_group_dict"):
                variantmap_cfg["sample_group_dict"] = sample_group_dict
            _vm_fmts = (variantmap_cfg.get("plot", {}).get("formats") or ["png"])
            if isinstance(_vm_fmts, str):
                _vm_fmts = [_vm_fmts]
            outfiles.append(f"{outdir}/stability/variantmap/variantmap_te_sample_stats.tsv")
            outfiles.append(f"{outdir}/stability/variantmap/variantmap_te_family_counts.tsv")
            outfiles.append(f"{outdir}/stability/variantmap/variantmap_te_distance_bins.tsv")
            outfiles += _figs(f"{outdir}/stability/variantmap/variantmap_te_distance_hist",
                              _vm_fmts)
            outfiles += _figs(f"{outdir}/stability/variantmap/variantmap_te_family_heatmap",
                              _vm_fmts)
            outfiles += _figs(f"{outdir}/stability/variantmap/variantmap_te_family_bar",
                              _vm_fmts)
            outfiles.append(f"{outdir}/stability/variantmap/variantmap_program_variant.tsv")
            outfiles.append(f"{outdir}/stability/variantmap/variantmap_program_summary.tsv")
            outfiles += _figs(f"{outdir}/stability/variantmap/variantmap_program_type_heatmap",
                              _vm_fmts)
        else:
            logger.warning(
                "Mutation: variantmap skipped - burden VEP annotation is disabled "
                "(Params.burden.burden_snv_indel.annotate=false), so the "
                "<sample>.vep.vcf inputs do not exist")

    if _enabled(datajson, "ProteinConsequence"):
        _pc_cfg = datajson["Params"].setdefault("ProteinConsequence", {})
        _pc_burden = datajson["Params"].setdefault("burden", {})
        if (not _enabled(datajson, "variantmap")
                or not _pc_burden.get("burden_snv_indel", {}).get("annotate", True)):
            logger.warning(
                "Mutation: ProteinConsequence skipped - requires Params.variantmap "
                "and burden VEP annotation (Params.burden.burden_snv_indel.annotate)")
        else:
            if not _pc_cfg.get("sample_vep_vcf_dict"):
                _pc_cfg["sample_vep_vcf_dict"] = {
                    sample_id: f"{outdir}/stability/vep/{sample_id}/{sample_id}.vep.vcf"
                    for sample_id in (_pc_burden.get("sample_snv_vcf_dict") or {})
                }
            outfiles.append(f"{outdir}/stability/ProteinConsequence/variant_consequence_detail.tsv")
            outfiles.append(f"{outdir}/stability/ProteinConsequence/protein_sequences_wildtype.fasta")
            outfiles.append(f"{outdir}/stability/ProteinConsequence/protein_sequences_mutant.fasta")
            outfiles.append(f"{outdir}/stability/ProteinConsequence/readingframe_figures.tsv")
            if _pc_cfg.get("structures_dir"):
                outfiles.append(f"{outdir}/stability/ProteinConsequence/structure_figures.tsv")

    datajson["Params"]["somatic_spectrum"]["sample_somatic_vcf_dict"] = sample_somatic_vcf_dict
    datajson["Params"]["somatic_spectrum"]["sample_group_dict"] = sample_group_dict

    sv_params = datajson.get("Params", {}).get("sv", {})
    enable_sv = _enabled(datajson, "sv")
    comparisons = {f"{gp.ctr_group_name}_vs_{gp.exp_group_name}": {
        "control_group_name": gp.ctr_group_name,
        "experimental_group_name": gp.exp_group_name,
        "control_samples": gp.ctr_sample_ids,
        "experimental_samples": gp.exp_sample_ids,
    } for gp in (group_pairs or [])}
    if enable_sv and not comparisons:
        logger.warning(
            "Mutation: Params.sv.enabled=true but no SV comparisons are defined; "
            "declare comparisons in the design JSON (--design) or the meta design column. "
            "Skipping SV comparison outputs."
        )
    if enable_sv and comparisons:
        sv_outdir = f"{outdir}/variation/germline_sv_analysis"
        _vep_outdir_sv = f"{outdir}/stability/vep"
        _vep_ok = _fill_vep_params(datajson, "Mutation",
                                   str(datajson.get("genome", {}).get("default") or ""),
                                   _genome_ref.get("custom_gtf"),
                                   _genome_ref.get("custom_fasta"))
        if _vep_ok:
            _vep_params = datajson.setdefault("Params", {}).setdefault("vep", {})
            _vep_units = dict(_vep_params.get("unit_vcf_dict") or {})
            for name in comparisons:
                _vep_units[name] = f"{sv_outdir}/{name}/{name}_only.vcf"
            _vep_params["unit_vcf_dict"] = _vep_units
        else:
            logger.warning(
                "Mutation: VEP resources unavailable; skipping VEP "
                "annotation (vep.tab)")
        known_samples = set(samples_info_dict)
        tra_bp_motif = (sv_params.get("tra_bp_motif", {}) or {})
        for name, c in comparisons.items():
            for key in ("control_samples", "experimental_samples"):
                unknown = [s for s in (c.get(key) or []) if s not in known_samples]
                if unknown:
                    logger.warning(
                        f"Mutation: design comparison '{name}'.{key} lists "
                        f"samples not in the meta: {unknown}"
                    )
            base = f"{sv_outdir}/{name}"
            outfiles.append(f"{base}/{name}_merged.vcf")
            outfiles.append(f"{base}/{name}_only.vcf")
            if _vep_ok:
                outfiles.append(f"{_vep_outdir_sv}/{name}/{name}.vep.tab")
            outfiles.append(f"{base}/repeatmasker/repeatmasker.done")
            outfiles.append(f"{base}/statistics/statistics.done")
            if tra_bp_motif.get("enabled", True):
                outfiles.append(f"{base}/tra_te/tra_te.done")
                outfiles.append(f"{base}/tra_te/tra_event_checkpoint.tsv")
                outfiles.append(f"{base}/tra_te/bp_motif/bp_motif.done")
                outfiles.append(f"{base}/tra_te/bp_motif/verify_te_strata.tsv")
                if (tra_bp_motif.get("homer", {}) or {}).get("enabled", True):
                    outfiles.append(f"{base}/tra_te/bp_motif/homer/homer.done")

    if _enabled(datajson, "telomere"):
        _tel = datajson.setdefault("Params", {}).setdefault("telomere", {})
        _tel_methods = _tel.get("method") or ["telseq"]
        if isinstance(_tel_methods, str):
            _tel_methods = [_tel_methods]
        _unsupported = [m for m in _tel_methods if m != "telseq"]
        if _unsupported:
            logger.warning(
                f"Mutation: Params.telomere.method {_unsupported} is not wired "
                f"in the Mutation workflow (only 'telseq' runs); dropped.")
        _tel_methods = [m for m in _tel_methods if m == "telseq"]
        if not _tel_methods:
            logger.warning(
                "Mutation: Params.telomere.method has no runnable method left; "
                "skipping the telomere analysis.")
        else:
            _tel["method"] = _tel_methods
            _fill_telomere_n_chrom_arms(datajson, "Mutation")
            _tel_fmts = _tel.get("formats") or ["png"]
            if isinstance(_tel_fmts, str):
                _tel_fmts = [_tel_fmts]
            _tb = f"{outdir}/telomere/length"
            for _s in paired_samples + single_samples:
                outfiles.append(f"{_tb}/telseq/{_s}/{_s}_telseq.tsv")
                outfiles.append(f"{_tb}/telseq/{_s}/{_s}_telseq_stats.txt")
                outfiles += _figs(f"{_tb}/telseq/{_s}/{_s}_telseq", _tel_fmts)
            for _p in ("reference_telomere_tracts.bed", "reference_its_blacklist.bed",
                       "reference_ref_arm_telomeres.tsv", "reference_genome_size.txt",
                       "reference_genome_tel_gc_length.txt",
                       "reference_ref_telomere_stats.txt"):
                outfiles.append(f"{_tb}/ref_annot/{_p}")
            outfiles += _figs(f"{_tb}/ref_annot/reference_ref_telomere_lengths", _tel_fmts)
            for _f in _tel_fmts:
                outfiles.append(f"{_tb}/telseq/combined.{_f}")

    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")

    if _enabled(datajson, "report"):
        datajson["Params"].setdefault("report", {}).setdefault(
            "generate_report", {}).setdefault(
            "date", time.strftime("%Y-%m-%d", time.localtime()))
        outfiles.append(f"{outdir}/Mutation_report.pptx")
        outfiles.append(f"{outdir}/Mutation_report.xlsx")
        outfiles.append(f"{outdir}/figures/manifest.tsv")

    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    datajson["outfiles"] = outfiles
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["control_samples"] = datajson["sample_params"].get("control_samples", []) or []
    return _write_raw_json(datajson, outdir)

def runKARRseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for KARRseq (Kethoxal-Assisted RNA-RNA interaction sequencing) workflow."""
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)

    paired_samples = []
    single_samples = []
    outfiles = []

    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            outfiles.append(f"{outdir}/chimeric/{sample_id}/{sample_id}.dedup.ligation.pairs.gz")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            outfiles.append(f"{outdir}/chimeric/{sample_id}/{sample_id}.dedup.ligation.pairs.gz")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")

    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)

def runPeakCalling(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        design_pairs:List[DesignPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for PeakCalling (ChIP-seq/DIP-seq peak calling) workflow.

    Workflow steps:
    1. FastQC (raw)
    2. Trimming (trim_galore)
    3. FastQC (trimmed)
    4. Bowtie2 alignment
    5. AddReadsGroup + MarkDuplicates (GATK4)
    6. BigWig tracks (bamCoverage)
    7. MACS3 peak calling
    8. FRiP score
    9. deeptools enrichment heatmap
    10. HOMER peak annotation

    Supports both ChIP-seq and DIP-seq experiments.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)

    ip_samples = []
    input_samples = []
    sample_ip_input_map = {}
    outfiles = []
    for design_pair in design_pairs:
        sample_ip_input_map[design_pair.exp_sample_id] = design_pair.ctr_sample_id
        ip_samples.append(design_pair.exp_sample_id)
        input_samples.append(design_pair.ctr_sample_id)

    paired_samples, single_samples = _classify_layouts(samples_info_dict)

    organisms = set()
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.organism:
            organisms.add(sample_info.organism)
    if len(organisms) == 1:
        try:
            organism = resolve_genome(next(iter(organisms)))
        except Exception as e:
            logger.error(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
            raise ValueError(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
        datajson["genome"]["default"] = organism
        datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["genome"] = organism
    elif len(organisms) > 1:
        logger.warning(f"Multiple organisms detected: {organisms}, using config default genome")
    datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["date"] = time.strftime("%Y-%m-%d", time.localtime())

    cm_params = datajson.get("Params", {}).get("computeMatrix", {})
    cm_heatmap_samples = cm_params.get("samples", None) or ip_samples
    cm_regions = cm_params.get("regions", "tss")
    if cm_regions == "tss":
        hm_suffix = "tss"
    elif cm_regions == "peaks":
        hm_suffix = "peaks"
    elif isinstance(cm_regions, dict) and "genes" in cm_regions:
        hm_suffix = "per_gene" if cm_regions.get("per_gene") else "genes"
    else:
        hm_suffix = "heatmap"
    cm_gene_names = cm_regions.get("genes", []) if isinstance(cm_regions, dict) else []

    if input_samples:
        for ip_sample in ip_samples:
            outfiles.append(f"{outdir}/QC/1_raw_fastqc/{ip_sample}/{ip_sample}.fastqc.raw.txt")
            outfiles.append(f"{outdir}/QC/2_trimmed_fastqc/{ip_sample}/{ip_sample}.fastqc.trimmed.txt")
            outfiles.append(f"{outdir}/common/4_markdup_bam/{ip_sample}/{ip_sample}.sorted_markdup.bam")
            outfiles.append(f"{outdir}/results/tracks/{ip_sample}/{ip_sample}.bigwig")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_peaks.narrowPeak")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_broad_peaks.broadPeak")
            outfiles.append(f"{outdir}/QC/3_frip_score/{ip_sample}/{ip_sample}.FRiP.txt")
            if ip_sample in cm_heatmap_samples:
                if hm_suffix == "per_gene" and cm_gene_names:
                    for gene_name in cm_gene_names:
                        _hm_gene_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                         .get("heatmap_gene", {}).get("formats") or ["png"])
                        if isinstance(_hm_gene_fmts, str):
                            _hm_gene_fmts = [_hm_gene_fmts]
                        outfiles += _figs(
                            f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{gene_name}_heatmap",
                            _hm_gene_fmts)
                else:
                    _hm_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                .get("heatmap", {}).get("formats") or ["png"])
                    if isinstance(_hm_fmts, str):
                        _hm_fmts = [_hm_fmts]
                    outfiles += _figs(
                        f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{hm_suffix}_heatmap",
                        _hm_fmts)
            outfiles.append(f"{outdir}/results/annotation/{ip_sample}/{ip_sample}_peaks.annotatePeaks.txt")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_te_subfamily_overlap.tsv")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_peak_centric_te.tsv")
        _macs3_cutoff_fmts = (datajson.get("Params", {}).get("macs3", {})
                              .get("macs3_cutoff_plot", {}).get("formats") or ["png"])
        if isinstance(_macs3_cutoff_fmts, str):
            _macs3_cutoff_fmts = [_macs3_cutoff_fmts]
        outfiles += _figs(f"{outdir}/results/peaks/cutoff_analysis",
                          _macs3_cutoff_fmts)
        _pte_fmts = (datajson.get("Params", {}).get("peak_te_overlap", {})
                     .get("peak_te_overlap_fig", {}).get("formats") or ["png"])
        if isinstance(_pte_fmts, str):
            _pte_fmts = [_pte_fmts]
        outfiles += _figs(f"{outdir}/results/te_overlap/te_subfamily_overlap_combined",
                          _pte_fmts)
        for input_sample in input_samples:
            outfiles.append(f"{outdir}/common/4_markdup_bam/{input_sample}/{input_sample}.sorted_markdup.bam")
            outfiles.append(f"{outdir}/results/tracks/{input_sample}/{input_sample}.bigwig")
    else:
        logger.warning("No Input samples found. MACS3 will run without control.")
        for ip_sample in ip_samples:
            sample_ip_input_map[ip_sample] = None
            outfiles.append(f"{outdir}/common/4_markdup_bam/{ip_sample}/{ip_sample}.sorted_markdup.bam")
            outfiles.append(f"{outdir}/results/tracks/{ip_sample}/{ip_sample}.bigwig")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_peaks.narrowPeak")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_broad_peaks.broadPeak")
            outfiles.append(f"{outdir}/QC/3_frip_score/{ip_sample}/{ip_sample}.FRiP.txt")
            if ip_sample in cm_heatmap_samples:
                if hm_suffix == "per_gene" and cm_gene_names:
                    for gene_name in cm_gene_names:
                        _hm_gene_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                         .get("heatmap_gene", {}).get("formats") or ["png"])
                        if isinstance(_hm_gene_fmts, str):
                            _hm_gene_fmts = [_hm_gene_fmts]
                        outfiles += _figs(
                            f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{gene_name}_heatmap",
                            _hm_gene_fmts)
                else:
                    _hm_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                .get("heatmap", {}).get("formats") or ["png"])
                    if isinstance(_hm_fmts, str):
                        _hm_fmts = [_hm_fmts]
                    outfiles += _figs(
                        f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{hm_suffix}_heatmap",
                        _hm_fmts)
            outfiles.append(f"{outdir}/results/annotation/{ip_sample}/{ip_sample}_peaks.annotatePeaks.txt")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_te_subfamily_overlap.tsv")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_peak_centric_te.tsv")
    _pte_fmts = (datajson.get("Params", {}).get("peak_te_overlap", {})
                 .get("peak_te_overlap_fig", {}).get("formats") or ["png"])
    if isinstance(_pte_fmts, str):
        _pte_fmts = [_pte_fmts]
    outfiles += _figs(f"{outdir}/results/te_overlap/te_subfamily_overlap_combined",
                      _pte_fmts)
    outfiles.append(f"{outdir}/results/tracks/ucsc_track.txt")
    outfiles.append(f"{outdir}/results/tracks/igv_track.html")
    outfiles.append(f"{outdir}/PeakCalling_report.pptx")
    outfiles.append(f"{outdir}/PeakCalling_report.xlsx")
    outfiles.append(f"{outdir}/figures/manifest.tsv")
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["samples"] = paired_samples + single_samples
    datajson["sample_params"]["ip_samples"] = ip_samples
    datajson["sample_params"]["input_samples"] = input_samples
    datajson["sample_params"]["sample_ip_input_map"] = sample_ip_input_map
    outfiles += _register_regionplot(datajson, samples_info_dict,
                                     ip_samples + input_samples,
                                     outdir, "PeakCalling")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)


def runATACseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        design_pairs: List[DesignPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for the ATACseq (bulk ATAC-seq) workflow.

    Workflow steps:
    1. FastQC (raw)
    2. Trimming (trim_galore, auto Nextera adapter detection)
    3. FastQC (trimmed)
    4. Bowtie2 alignment (ENCODE: -X2000 --mm)
    5. AddReadsGroup + MarkDuplicates (GATK4)
    6. BAM filtering (samtools: MAPQ/flags, drop chrM)
    7. BigWig tracks (bamCoverage) + browser tracks
    8. MACS3 peak calling (ATAC shape: --nomodel --shift -75 --extsize 150)
    9. FRiP score (no control)
    10. Insert-size distribution (fragment_size)
    11. TSS enrichment (tssenrich)
    12. deeptools TSS heatmap
    13. HOMER peak annotation
    14. sexcheck + qc_summary + ATACseq_report

    ATAC has no IP/Input design: all samples run through the same chain.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)

    paired_samples, single_samples = _classify_layouts(samples_info_dict)
    samples = paired_samples + single_samples

    organisms = set()
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.organism:
            organisms.add(sample_info.organism)
    if len(organisms) == 1:
        try:
            organism = resolve_genome(next(iter(organisms)))
        except Exception as e:
            logger.error(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
            raise ValueError(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
        datajson["genome"]["default"] = organism
        datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["genome"] = organism
    elif len(organisms) > 1:
        logger.warning(f"Multiple organisms detected: {organisms}, using config default genome")
    datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["date"] = time.strftime("%Y-%m-%d", time.localtime())

    outfiles = []
    for sample_id in samples:
        outfiles.append(f"{outdir}/QC/1_raw_fastqc/{sample_id}/{sample_id}.fastqc.raw.txt")
        outfiles.append(f"{outdir}/QC/2_trimmed_fastqc/{sample_id}/{sample_id}.fastqc.trimmed.txt")
        outfiles.append(f"{outdir}/common/4_markdup_bam/{sample_id}/{sample_id}.sorted_markdup.bam")
        outfiles.append(f"{outdir}/common/5_filtered_bam/{sample_id}/{sample_id}.filtered.bam")
        outfiles.append(f"{outdir}/common/5_filtered_bam/filter_stats.tsv")
        outfiles.append(f"{outdir}/results/tracks/{sample_id}/{sample_id}.bigwig")
        outfiles.append(f"{outdir}/results/peaks/{sample_id}/{sample_id}_peaks.narrowPeak")
        outfiles.append(f"{outdir}/QC/3_frip_score/{sample_id}/{sample_id}.FRiP.txt")

    _fs_fmts = (datajson.get("Params", {}).get("fragment_size", {})
                .get("plotFragmentSize", {}).get("formats") or ["png"])
    if isinstance(_fs_fmts, str):
        _fs_fmts = [_fs_fmts]
    outfiles += _figs(f"{outdir}/QC/fragment_size/fragment/FragmentSize", _fs_fmts)
    outfiles.append(f"{outdir}/QC/fragment_size/fragment/FragmentSize.txt")

    _tss_fmts = (datajson.get("Params", {}).get("tssenrich", {}).get("formats") or ["png", "svg"])
    if isinstance(_tss_fmts, str):
        _tss_fmts = [_tss_fmts]
    outfiles.append(f"{outdir}/QC/tssenrich/TSSenrichment.tsv")
    outfiles.append(f"{outdir}/QC/tssenrich/TSSenrichment_profile.tsv")
    outfiles += _figs(f"{outdir}/QC/tssenrich/TSSenrichment", _tss_fmts)

    _hm_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                .get("heatmap", {}).get("formats") or ["png"])
    if isinstance(_hm_fmts, str):
        _hm_fmts = [_hm_fmts]
    for sample_id in samples:
        outfiles += _figs(f"{outdir}/results/heatmap/{sample_id}/{sample_id}_tss_heatmap", _hm_fmts)
    _macs3_cutoff_fmts = (datajson.get("Params", {}).get("macs3", {})
                          .get("macs3_cutoff_plot", {}).get("formats") or ["png"])
    if isinstance(_macs3_cutoff_fmts, str):
        _macs3_cutoff_fmts = [_macs3_cutoff_fmts]
    outfiles += _figs(f"{outdir}/results/peaks/cutoff_analysis", _macs3_cutoff_fmts)
    for sample_id in samples:
        outfiles.append(f"{outdir}/results/annotation/{sample_id}/{sample_id}_peaks.annotatePeaks.txt")

    outfiles.append(f"{outdir}/results/tracks/ucsc_track.txt")
    outfiles.append(f"{outdir}/results/tracks/igv_track.html")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    if _enabled(datajson, "report"):
        outfiles.append(f"{outdir}/ATACseq_report.pptx")
        outfiles.append(f"{outdir}/ATACseq_report.xlsx")

    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["samples"] = samples
    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)


_BISULFITE_ASSAYS = ("WGBS", "RRBS")
_BISULFITE_MSPI_MOTIF = "CGG"
_BISULFITE_MSPI_SAMPLE_READS = 4000
_BISULFITE_MSPI_RRBS_MIN = 0.10
_BISULFITE_MSPI_WGBS_MAX = 0.04


def _mspi_start_fraction(fastq_path: str, n_reads: int = _BISULFITE_MSPI_SAMPLE_READS) -> Optional[float]:
    """Fraction of reads whose 5' start is the MspI fill-in motif CGG.

    RRBS reads derive from MspI digestion (C^CGG); after end repair Read 1
    starts with CGG (typical enrichment tens of percent), whereas WGBS read
    starts are random (~1.6%). Returns None when the file cannot be read.
    """
    opener = gzip.open if str(fastq_path).endswith(".gz") else open
    total = hits = 0
    try:
        with opener(fastq_path, "rt", errors="ignore") as fh:
            while total < n_reads:
                hdr = fh.readline()
                if not hdr:
                    break
                seq = fh.readline()
                fh.readline()  # plus line
                fh.readline()  # quality
                if not seq:
                    break
                total += 1
                if seq[:3].upper() == _BISULFITE_MSPI_MOTIF:
                    hits += 1
    except (OSError, EOFError):
        return None
    return hits / total if total else None


def _resolve_bisulfite_assay(datajson: Dict[str, Any], samples_info_dict: Dict[str, SampleInfo],
                             samples: List[str]) -> str:
    """Resolve the Bisulfite assay branch (WGBS/RRBS).

    Priority: per-sample meta ``assay`` column > raw-read MspI (CGG) 5'
    enrichment > configured ``Params.workflow.assay`` (fallback only when no
    raw Read 1 can be sampled). Grey-zone enrichment raises so the caller has
    to state the assay explicitly via the meta ``assay`` column.
    """
    cfg_assay = ((datajson.get("Params", {}).get("workflow", {}) or {}).get("assay") or "WGBS")

    meta_vals = {}
    for s in samples:
        info = samples_info_dict.get(s)
        raw = (getattr(info, "assay", None) or "").strip() if info else ""
        if raw:
            meta_vals[s] = raw.upper()
    if meta_vals:
        if len(meta_vals) != len(samples):
            missing = [s for s in samples if s not in meta_vals]
            raise ValueError(
                f"Bisulfite: meta assay column only set for {sorted(meta_vals)}; missing for {missing} "
                f"— set it for every sample (WGBS/RRBS) or leave the column empty to auto-detect."
            )
        vals = sorted(set(meta_vals.values()))
        if len(vals) > 1:
            raise ValueError(
                f"Bisulfite: meta assay column mixes {vals}; expected a single assay (WGBS or RRBS) per run."
            )
        if vals[0] not in _BISULFITE_ASSAYS:
            raise ValueError(
                f"Bisulfite: unknown meta assay '{vals[0]}'; expected one of {list(_BISULFITE_ASSAYS)}."
            )
        logger.info(f"Bisulfite: assay from meta assay column: {vals[0]}")
        return vals[0]

    for s in samples:
        info = samples_info_dict.get(s)
        fq = (getattr(info, "fastq_1", None) or "") if info else ""
        if not fq:
            continue
        frac = _mspi_start_fraction(fq)
        if frac is None:
            continue
        if frac >= _BISULFITE_MSPI_RRBS_MIN:
            logger.info(f"Bisulfite: detected RRBS from raw reads (MspI CGG start fraction {frac:.3f}, sample {s})")
            return "RRBS"
        if frac <= _BISULFITE_MSPI_WGBS_MAX:
            logger.info(f"Bisulfite: detected WGBS from raw reads (MspI CGG start fraction {frac:.3f}, sample {s})")
            return "WGBS"
        raise ValueError(
            f"Bisulfite: cannot tell WGBS from RRBS (MspI CGG start fraction {frac:.3f} in sample {s}, "
            f"grey zone {_BISULFITE_MSPI_WGBS_MAX:.2f}-{_BISULFITE_MSPI_RRBS_MIN:.2f}); "
            f"set the meta 'assay' column to WGBS/RRBS explicitly."
        )

    cfg_up = (cfg_assay or "").strip().upper()
    if cfg_up not in _BISULFITE_ASSAYS:
        raise ValueError(f"Unsupported Bisulfite assay: {cfg_assay} (expected WGBS or RRBS)")
    logger.warning(
        "Bisulfite: no meta assay column and no readable raw Read 1 for MspI signature check; "
        f"falling back to configured Params.workflow.assay={cfg_up}"
    )
    return cfg_up


def runBisulfite(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        design_pairs: List[DesignPair],
        group_pairs: List[CompareGroupPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for the Bisulfite (WGBS/RRBS) methylation workflow.

    Workflow steps:
    1. FastQC (raw)
    2. Trimming (trim_galore; RRBS adds --rrbs)
    3. FastQC (trimmed)
    4. bwameth alignment (bwa mem on the C-to-T converted reference)
    5. Duplicate marking (samtools markdup; WGBS only; RRBS skips — output registration drives the DAG)
    6. Methylation extraction (MethylDackel; RRBS ignores 2 bp read ends)
    7. methyl_qc (coverage/methylation QC summary)
    8. DMC/DMR calling (DSS default, methylKit alternative)
    9. sexcheck + qc_summary + Bisulfite_report

    ``Params.workflow.assay`` (WGBS default / RRBS) selects the assay branch:
    trim --rrbs, dedup on/off, extractor ignore/contexts, coverage suffix.
    The resolved assay follows meta ``assay`` column > raw-read MspI (CGG 5')
    auto-detection > configured value; the resolved result is written back to
    ``Params.workflow.assay`` in raw.json.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)

    paired_samples, single_samples = _classify_layouts(samples_info_dict)
    samples = paired_samples + single_samples

    assay = _resolve_bisulfite_assay(datajson, samples_info_dict, samples)
    datajson.setdefault("Params", {}).setdefault("workflow", {})["assay"] = assay

    _tg = datajson.setdefault("Params", {}).setdefault("trim_galore", {})
    for _rule in ("trimming_Paired", "trimming_Single"):
        _entry = _tg.setdefault(_rule, {})
        if _entry.get("rrbs") is None:
            _entry["rrbs"] = assay == "RRBS"
    if assay == "RRBS":
        _ext = datajson.setdefault("Params", {}).setdefault("bwameth_extract", {})
        if _ext.get("ignore") is None:
            _ext["ignore"] = 2

    organisms = set()
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.organism:
            organisms.add(sample_info.organism)
    if len(organisms) == 1:
        try:
            organism = resolve_genome(next(iter(organisms)))
        except Exception as e:
            logger.error(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
            raise ValueError(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
        datajson["genome"]["default"] = organism
        datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["genome"] = organism
    elif len(organisms) > 1:
        logger.warning(f"Multiple organisms detected: {organisms}, using config default genome")
    datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["date"] = time.strftime("%Y-%m-%d", time.localtime())

    comparisons = {}
    for gp in group_pairs:
        comparisons[f"{gp.ctr_group_name}_vs_{gp.exp_group_name}"] = {
            "control_group_name": gp.ctr_group_name,
            "experimental_group_name": gp.exp_group_name,
            "control_samples": gp.ctr_sample_ids,
            "experimental_samples": gp.exp_sample_ids,
        }
    if not comparisons:
        logger.warning("Bisulfite: no group comparisons found; DMC/DMR step will not run "
                       "(declare comparisons in the design JSON (--design) or the meta design column)")

    outfiles = []
    for sample_id in samples:
        outfiles.append(f"{outdir}/QC/1_raw_fastqc/{sample_id}/{sample_id}.fastqc.raw.txt")
        outfiles.append(f"{outdir}/QC/2_trimmed_fastqc/{sample_id}/{sample_id}.fastqc.trimmed.txt")
        outfiles.append(f"{outdir}/common/4_bam/{sample_id}/{sample_id}.bam")
        outfiles.append(f"{outdir}/common/4_bam/{sample_id}/{sample_id}_alignment_report.txt")
    if assay == "WGBS":
        for sample_id in samples:
            outfiles.append(f"{outdir}/common/5_dedup_bam/{sample_id}/{sample_id}.dedup.bam")

    _extract_suffix = ".dedup" if assay == "WGBS" else ""
    for sample_id in samples:
        outfiles.append(f"{outdir}/results/methylation_call/{sample_id}/{sample_id}{_extract_suffix}.bismark.cov.gz")
        outfiles.append(f"{outdir}/results/methylation_call/{sample_id}/{sample_id}{_extract_suffix}.cytosine_context_summary.txt")

    _mq_fmts = (datajson.get("Params", {}).get("methyl_qc", {}).get("formats") or ["png"])
    if isinstance(_mq_fmts, str):
        _mq_fmts = [_mq_fmts]
    outfiles.append(f"{outdir}/QC/methyl_qc/methyl_qc.tsv")
    outfiles += _figs(f"{outdir}/QC/methyl_qc/methyl_qc", _mq_fmts)

    _dmr_fmts = (datajson.get("Params", {}).get("dmr", {}).get("formats") or ["png"])
    if isinstance(_dmr_fmts, str):
        _dmr_fmts = [_dmr_fmts]
    for contrast in comparisons:
        outfiles.append(f"{outdir}/results/dmr/{contrast}/dmc.tsv")
        outfiles.append(f"{outdir}/results/dmr/{contrast}/dmr.tsv")
        outfiles += _figs(f"{outdir}/results/dmr/{contrast}/{contrast}.volcano", _dmr_fmts)
        outfiles += _figs(f"{outdir}/results/dmr/{contrast}/{contrast}.dmr_summary", _dmr_fmts)

    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    if _enabled(datajson, "report"):
        outfiles.append(f"{outdir}/Bisulfite_report.pptx")
        outfiles.append(f"{outdir}/Bisulfite_report.xlsx")

    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["samples"] = samples
    datajson["sample_params"]["comparisons"] = comparisons
    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)


def runRIPseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        design_pairs:List[DesignPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for the RIPseq (RNA Immunoprecipitation sequencing) workflow.

    Workflow steps:
    1. FastQC (raw)
    2. Trimming (trim_galore)
    3. FastQC (trimmed)
    4. HISAT2 alignment
    5. AddReadsGroup + MarkDuplicates (GATK4)
    6. BigWig tracks (bamCoverage)
    7. MACS3 peak calling
    8. FRiP score
    9. deeptools enrichment heatmap
    10. HOMER peak annotation

    Supports IP vs Input peak analysis of RNA-protein binding (RIP-seq).
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)

    ip_samples = []
    input_samples = []
    sample_ip_input_map = {}
    outfiles = []
    for design_pair in design_pairs:
        sample_ip_input_map[design_pair.exp_sample_id] = design_pair.ctr_sample_id
        ip_samples.append(design_pair.exp_sample_id)
        input_samples.append(design_pair.ctr_sample_id)

    paired_samples, single_samples = _classify_layouts(samples_info_dict)

    organisms = set()
    for sample_id, sample_info in samples_info_dict.items():
        if sample_info.organism:
            organisms.add(sample_info.organism)
    if len(organisms) == 1:
        try:
            organism = resolve_genome(next(iter(organisms)))
        except Exception as e:
            logger.error(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
            raise ValueError(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
        datajson["genome"]["default"] = organism
        datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["genome"] = organism
    elif len(organisms) > 1:
        logger.warning(f"Multiple organisms detected: {organisms}, using config default genome")
    datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["date"] = time.strftime("%Y-%m-%d", time.localtime())

    cm_params = datajson.get("Params", {}).get("computeMatrix", {})
    cm_heatmap_samples = cm_params.get("samples", None) or ip_samples
    cm_regions = cm_params.get("regions", "tss")
    cm_gene_names = cm_regions.get("genes", []) if isinstance(cm_regions, dict) else []
    if cm_regions == "tss":
        hm_suffix = "tss"
    elif cm_regions == "peaks":
        hm_suffix = "peaks"
    elif isinstance(cm_regions, dict) and "genes" in cm_regions:
        hm_suffix = "per_gene" if (cm_regions.get("per_gene") and cm_gene_names) else "genes"
    else:
        hm_suffix = "heatmap"

    if input_samples:
        for ip_sample in ip_samples:
            outfiles.append(f"{outdir}/QC/1_raw_fastqc/{ip_sample}/{ip_sample}.fastqc.raw.txt")
            outfiles.append(f"{outdir}/QC/2_trimmed_fastqc/{ip_sample}/{ip_sample}.fastqc.trimmed.txt")
            outfiles.append(f"{outdir}/common/4_markdup_bam/{ip_sample}/{ip_sample}.sorted_markdup.bam")
            outfiles.append(f"{outdir}/results/tracks/{ip_sample}/{ip_sample}.bigwig")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_peaks.narrowPeak")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_broad_peaks.broadPeak")
            outfiles.append(f"{outdir}/QC/3_frip_score/{ip_sample}/{ip_sample}.FRiP.txt")
            if ip_sample in cm_heatmap_samples:
                if hm_suffix == "per_gene" and cm_gene_names:
                    for gene_name in cm_gene_names:
                        _hm_gene_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                         .get("heatmap_gene", {}).get("formats") or ["png"])
                        if isinstance(_hm_gene_fmts, str):
                            _hm_gene_fmts = [_hm_gene_fmts]
                        outfiles += _figs(
                            f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{gene_name}_heatmap",
                            _hm_gene_fmts)
                else:
                    _hm_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                .get("heatmap", {}).get("formats") or ["png"])
                    if isinstance(_hm_fmts, str):
                        _hm_fmts = [_hm_fmts]
                    outfiles += _figs(
                        f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{hm_suffix}_heatmap",
                        _hm_fmts)
            outfiles.append(f"{outdir}/results/annotation/{ip_sample}/{ip_sample}_peaks.annotatePeaks.txt")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_te_subfamily_overlap.tsv")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_peak_centric_te.tsv")
        _macs3_cutoff_fmts = (datajson.get("Params", {}).get("macs3", {})
                              .get("macs3_cutoff_plot", {}).get("formats") or ["png"])
        if isinstance(_macs3_cutoff_fmts, str):
            _macs3_cutoff_fmts = [_macs3_cutoff_fmts]
        outfiles += _figs(f"{outdir}/results/peaks/cutoff_analysis",
                          _macs3_cutoff_fmts)
        _pte_fmts = (datajson.get("Params", {}).get("peak_te_overlap", {})
                     .get("peak_te_overlap_fig", {}).get("formats") or ["png"])
        if isinstance(_pte_fmts, str):
            _pte_fmts = [_pte_fmts]
        outfiles += _figs(f"{outdir}/results/te_overlap/te_subfamily_overlap_combined",
                          _pte_fmts)
        for input_sample in input_samples:
            outfiles.append(f"{outdir}/common/4_markdup_bam/{input_sample}/{input_sample}.sorted_markdup.bam")
            outfiles.append(f"{outdir}/results/tracks/{input_sample}/{input_sample}.bigwig")
    else:
        logger.warning("No Input samples found. MACS3 will run without control.")
        for ip_sample in ip_samples:
            sample_ip_input_map[ip_sample] = None
            outfiles.append(f"{outdir}/common/4_markdup_bam/{ip_sample}/{ip_sample}.sorted_markdup.bam")
            outfiles.append(f"{outdir}/results/tracks/{ip_sample}/{ip_sample}.bigwig")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_peaks.narrowPeak")
            outfiles.append(f"{outdir}/results/peaks/{ip_sample}/{ip_sample}_broad_peaks.broadPeak")
            outfiles.append(f"{outdir}/QC/3_frip_score/{ip_sample}/{ip_sample}.FRiP.txt")
            if ip_sample in cm_heatmap_samples:
                if hm_suffix == "per_gene" and cm_gene_names:
                    for gene_name in cm_gene_names:
                        _hm_gene_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                         .get("heatmap_gene", {}).get("formats") or ["png"])
                        if isinstance(_hm_gene_fmts, str):
                            _hm_gene_fmts = [_hm_gene_fmts]
                        outfiles += _figs(
                            f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{gene_name}_heatmap",
                            _hm_gene_fmts)
                else:
                    _hm_fmts = (datajson.get("Params", {}).get("plotHeatmap", {})
                                .get("heatmap", {}).get("formats") or ["png"])
                    if isinstance(_hm_fmts, str):
                        _hm_fmts = [_hm_fmts]
                    outfiles += _figs(
                        f"{outdir}/results/heatmap/{ip_sample}/{ip_sample}_{hm_suffix}_heatmap",
                        _hm_fmts)
            outfiles.append(f"{outdir}/results/annotation/{ip_sample}/{ip_sample}_peaks.annotatePeaks.txt")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_te_subfamily_overlap.tsv")
            outfiles.append(f"{outdir}/results/te_overlap/{ip_sample}/{ip_sample}_peak_centric_te.tsv")
    _pte_fmts = (datajson.get("Params", {}).get("peak_te_overlap", {})
                 .get("peak_te_overlap_fig", {}).get("formats") or ["png"])
    if isinstance(_pte_fmts, str):
        _pte_fmts = [_pte_fmts]
    outfiles += _figs(f"{outdir}/results/te_overlap/te_subfamily_overlap_combined",
                      _pte_fmts)
    outfiles.append(f"{outdir}/results/tracks/ucsc_track.txt")
    outfiles.append(f"{outdir}/results/tracks/igv_track.html")
    if _enabled(datajson, "report"):
        outfiles.append(f"{outdir}/RIPseq_report.pptx")
        outfiles.append(f"{outdir}/RIPseq_report.xlsx")
        outfiles.append(f"{outdir}/figures/manifest.tsv")
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["samples"] = paired_samples + single_samples
    datajson["sample_params"]["ip_samples"] = ip_samples
    datajson["sample_params"]["input_samples"] = input_samples
    datajson["sample_params"]["sample_ip_input_map"] = sample_ip_input_map
    outfiles += _register_regionplot(datajson, samples_info_dict,
                                     ip_samples + input_samples,
                                     outdir, "RIPseq")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)

def runQuantMS(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for QuantMS (quantitative proteomics) workflow.

    Workflow steps:
    1. Raw conversion (optional, when raw_manifest/raw inputs are provided)
    2. Decoy database generation
    3. Database search engines (Comet, MSGF+, Sage)
    4. PSM rescoring (Percolator)
    5. PSM FDR control
    6. Protein inference (EpiFany)
    7. Protein quantification (ProteomicsLFQ or ProteinQuantifier)
    8. Statistical analysis (MSstats)

    Supports TMT, LFQ, DIA, and raw-to-mzML entry points.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, "QuantMS")

    samples: List[str] = []
    outfiles: List[str] = []

    quantification_method = datajson["Params"]["workflow"]["quantification_method"]
    search_engine = datajson["Params"]["search_engine"].get("engine")
    _method_default = "sage" if quantification_method == "dia" else "comet"
    if not search_engine:
        search_engine = _method_default
    elif quantification_method == "dia" and search_engine == "comet":
        print("[runQuantMS] quantification_method=dia cannot use engine=comet "
              "(DDA engine on DIA spectra); switching to sage")
        search_engine = "sage"
    datajson["Params"]["search_engine"]["engine"] = search_engine

    use_diann = (
        quantification_method == "dia"
        and (datajson.get("Params", {}).get("diann", {}) or {}).get("enabled", False)
    )
    if use_diann:
        print("[runQuantMS] quantification_method=dia with Params.diann.enabled: "
              "using DIA-NN, skipping the DDA identification chain")

    for sample_id in samples_info_dict:
        samples.append(sample_id)
        if use_diann:
            continue
        if search_engine== "comet":
            outfiles.append(f"{outdir}/common/3_search_engine/{sample_id}/{sample_id}_comet.idXML")
        elif search_engine == "msgf":
            outfiles.append(f"{outdir}/common/3_search_engine/{sample_id}/{sample_id}_msgf.idXML")
        elif search_engine == "sage":
            outfiles.append(f"{outdir}/common/3_search_engine/{sample_id}/{sample_id}_sage.idXML")
        elif search_engine == "msfragger":
            outfiles.append(f"{outdir}/common/3_search_engine/{sample_id}/{sample_id}.pepXML")
            outfiles.append(f"{outdir}/common/3_search_engine/{sample_id}/{sample_id}_msfragger.idXML")
        else:
            raise ValueError(f"Unknown search engine: {search_engine}")
        outfiles.append(f"{outdir}/common/4_psm_rescoring/{sample_id}/{sample_id}_scored.idXML")
        outfiles.append(f"{outdir}/common/5_psm_fdr/{sample_id}/{sample_id}_filtered.idXML")
        outfiles.append(f"{outdir}/common/6_protein_inference/{sample_id}/{sample_id}_protein.idXML")
    if use_diann:
        outfiles.append(f"{outdir}/common/3_diann/diann.report.tsv")
        outfiles.append(f"{outdir}/common/3_diann/diann.report.stats.tsv")
        outfiles.append(f"{outdir}/common/3_diann/diann_qc.tsv")
        outfiles.append(f"{outdir}/common/3_diann/diann_protein_matrix.tsv")
    elif quantification_method == "tmt":
        if datajson.get("sample_params", {}).get("expdesign", ""):
            outfiles.append(f"{outdir}/common/7_quantification/tmt_quantification.mzTab")
        outfiles.append(f"{outdir}/common/7_quantification/tmt_protein_abundances.csv")
    elif quantification_method == "lfq":
        outfiles.append(f"{outdir}/common/7_quantification/lfq_quantification.mzTab")
        outfiles.append(f"{outdir}/common/7_quantification/lfq_msstats.csv")
        if datajson.get("Params", {}).get("add_triqler_output", False):
            outfiles.append(f"{outdir}/common/7_quantification/lfq_quantification.triqler.tsv")
    elif quantification_method == "dia":
        outfiles.append(f"{outdir}/common/7_quantification/dia_quantification.mzTab")
        outfiles.append(f"{outdir}/common/7_quantification/dia_msstats.csv")
        if datajson.get("Params", {}).get("add_triqler_output", False):
            outfiles.append(f"{outdir}/common/7_quantification/dia_quantification.triqler.tsv")

    if not datajson.get("Params", {}).get("skip_post_msstats", False) and not use_diann:
        if quantification_method == "tmt" and not datajson.get("sample_params", {}).get("expdesign", ""):
            pass
        else:
            outfiles.append(f"{outdir}/common/8_msstats/msstats_input.csv")

    datajson["sample_params"]["samples"] = samples

    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)

def _register_telomere_terra_outfiles(outfiles, datajson, genome_paired_samples,
                                      genome_single_samples, outdir):
    """Append telomere/terra outputs when Params.telomere.enabled.

    TERRA quantification needs a genome reference carrying the published
    CHM13 TERRA annotation (`genome.references.<g>.terra_annotation`); only
    those genomes' RNA samples are counted. No annotated genome present ->
    warn and skip.
    """
    tel = (datajson.get("Params", {}).get("telomere", {}) or {})
    if not tel.get("enabled", False):
        return
    refs = (datajson.get("genome", {}) or {}).get("references", {}) or {}
    terra_refs = {g: (r or {}).get("terra_annotation") for g, r in refs.items()
                  if (r or {}).get("terra_annotation")}
    present = [g for g in terra_refs
               if (genome_paired_samples.get(g) or []) or (genome_single_samples.get(g) or [])]
    if not present:
        logger.warning(
            "telomere enabled but no RNA genome has genome.references.<g>"
            ".terra_annotation; skipping TERRA outputs.")
        return
    if len({terra_refs[g] for g in present}) > 1:
        raise ValueError(
            "telomere terra: multiple genome terra_annotation in one run; "
            "one CHM13 TERRA annotation per run is supported")
    fmts = tel.get("formats") or ["png"]
    if isinstance(fmts, str):
        fmts = [fmts]
    base = f"{outdir}/telomere/terra"
    outfiles.append(f"{base}/terra_summary.tsv")
    outfiles.append(f"{base}/terra_region_counts.tsv")
    outfiles.append(f"{base}/terra_by_end.tsv")
    outfiles += _figs(f"{base}/terra_summary", fmts)


def runRNAseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        group_pairs: List[CompareGroupPair],
        indir:str,
        outdir: str,
        raw_files: List[str],
    ):
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, "RNAseq")
    _fill_organism_samples(datajson, samples_info_dict)
    outfiles = []
    genome_paired_samples = {}
    genome_single_samples = {}
    sample_groups = {}
    sample_contamination = {}
    enable_te = _enabled(datajson, "TEtranscripts")
    enable_fusion = _enabled(datajson, "arriba")
    enable_variation = _enabled(datajson, "gatk_RNAseq")
    enable_deseq2 = _enabled(datajson, "DESeq2")
    enable_TEcount = _enabled(datajson, "TEcount")
    enable_TElocal = _enabled(datajson, "TElocal")
    enable_report = _enabled(datajson, "report")
    enable_StringTie = _enabled(datajson, "StringTie")
    for group_pair in group_pairs:
        if enable_deseq2 and enable_TEcount:
            outfiles.append(f"{outdir}/diff_expression/{group_pair.organism}/{group_pair.ctr_group_name}_vs_{group_pair.exp_group_name}/TEcount/DESeq2.done")
        if enable_deseq2 and enable_TElocal:
            te_figures_dir = f"{outdir}/diff_expression/{group_pair.organism}/{group_pair.ctr_group_name}_vs_{group_pair.exp_group_name}/TElocal"
            outfiles.append(f"{te_figures_dir}/DESeq2.done")
            _manhattan_fmts = (datajson.get("Params", {}).get("DESeq2", {})
                               .get("DESeq2_TElocal_manhattan", {}).get("formats") or ["png"])
            if isinstance(_manhattan_fmts, str):
                _manhattan_fmts = [_manhattan_fmts]
            outfiles += _figs(
                f"{te_figures_dir}/manhattan/{group_pair.ctr_group_name}_vs_{group_pair.exp_group_name}.manhattan",
                _manhattan_fmts)
            for te_fig_rule, te_fig_dir in (("DESeq2_TElocal_locus_boxplot", "locus_box"),
                                            ("DESeq2_TElocal_subfamily_bar", "subfamily_bar")):
                te_fig_families = (datajson.get("Params", {}).get("DESeq2", {}).get(te_fig_rule, {}) or {}).get("families", {}) or {}
                if te_fig_families.get(group_pair.organism, {}).get(f"{group_pair.ctr_group_name}_vs_{group_pair.exp_group_name}"):
                    te_fig_fmts = (datajson.get("Params", {}).get("DESeq2", {})
                                   .get(te_fig_rule, {}).get("formats") or ["png"])
                    if isinstance(te_fig_fmts, str):
                        te_fig_fmts = [te_fig_fmts]
                    outfiles += _figs(
                        f"{te_figures_dir}/{te_fig_dir}/{group_pair.ctr_group_name}_vs_{group_pair.exp_group_name}.{te_fig_dir}",
                        te_fig_fmts)

        if datajson.get("Params", {}).get("function", {}).get(group_pair.organism, {}).get("enabled", False):
            pair_dir = f"{outdir}/function/{group_pair.organism}/{group_pair.ctr_group_name}_vs_{group_pair.exp_group_name}"
            _fn_go_fmts = (datajson.get("Params", {}).get("function", {})
                           .get(group_pair.organism, {})
                           .get("function_go_kegg", {}).get("formats") or ["png"])
            if isinstance(_fn_go_fmts, str):
                _fn_go_fmts = [_fn_go_fmts]
            outfiles += _figs(f"{pair_dir}/go_back_to_back", _fn_go_fmts)
            outfiles += _figs(f"{pair_dir}/kegg_back_to_back", _fn_go_fmts)
            _fn_gsea_fmts = (datajson.get("Params", {}).get("function", {})
                             .get(group_pair.organism, {})
                             .get("function_gsea", {}).get("formats") or ["jpeg"])
            if isinstance(_fn_gsea_fmts, str):
                _fn_gsea_fmts = [_fn_gsea_fmts]
            outfiles += _figs(f"{pair_dir}/GSEA/TEcount_Gene_GSEA", _fn_gsea_fmts)
            outfiles.append(f"{pair_dir}/go_up.csv")
            outfiles.append(f"{pair_dir}/go_down.csv")
            outfiles.append(f"{pair_dir}/kegg_up.csv")
            outfiles.append(f"{pair_dir}/kegg_down.csv")
            outfiles.append(f"{pair_dir}/up_genes.txt")
            outfiles.append(f"{pair_dir}/down_genes.txt")
            outfiles.append(f"{pair_dir}/GSEA/TEcount_Gene_GSEA.csv")
    for _sid, _sinfo in samples_info_dict.items():
        _g = (getattr(_sinfo, "group", "") or "").strip() or str(_sinfo.sample_id).rstrip("0123456789")
        sample_groups.setdefault(_g, []).append(_sinfo.sample_id)
    datajson["sample_params"]["sample_groups"] = sample_groups
    Organisms = set()
    for sample_id, sample_info in samples_info_dict.items():
        Organisms.add(sample_info.organism)
        sample_contamination.setdefault(sample_id,{}).setdefault("host", sample_info.organism)
        if sample_info.contaminated_organism:
            sample_contamination.setdefault(sample_id,{}).setdefault("contaminant", sample_info.contaminated_organism)
        else:
            sample_contamination.setdefault(sample_id,{}).setdefault("contaminant", sample_info.organism)
        if enable_variation:
            outfiles.append(f"{outdir}/variation/germline_snv_indel_RNAseq/{sample_info.organism}/{sample_id}/{sample_id}.filtered.vcf.gz")
        if sample_info.layout == "PE":
            genome_paired_samples.setdefault(sample_info.organism, []).append(sample_id)
            if enable_StringTie:
                outfiles.append(f"{outdir}/transcripts/{sample_info.organism}/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt")
            if enable_fusion:
                outfiles.append(f"{outdir}/fusion/{sample_info.organism}/{sample_id}/{sample_id}_passed_fusions.tsv")
        elif sample_info.layout == "SE":
            genome_single_samples.setdefault(sample_info.organism, []).append(sample_id)
            if enable_StringTie:
                outfiles.append(f"{outdir}/transcripts/{sample_info.organism}/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt")
            if enable_fusion:
                outfiles.append(f"{outdir}/fusion/{sample_info.organism}/{sample_id}/{sample_id}_passed_fusions.tsv")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")
    datajson["Params"]["XenofilteR"]["sample_contamination"] = sample_contamination
    datajson["genome"]["default"] = ""
    datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["genome"] = ""
    rnaseq_ora_gsea_enabled = False
    for organism in Organisms:
        try:
            organism = resolve_genome(organism)
        except Exception as e:
            logger.error(f"Failed to resolve organism {organism}: {e}")
            raise ValueError(f"Failed to resolve organism {organism}: {e}")
        datajson["genome"]["default"] += organism
        datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["genome"] += organism
        if organism in ["Homo sapiens", "human", "GRCh38", "CHM13"]:
            _fn_species = "human"
        elif organism in ["Mus musculus", "mouse", "GRCm39"]:
            _fn_species = "mouse"
        else:
            raise ValueError(f"function module don't support {organism}, only support human or mouse(Homo sapiens or Mus musculus)")
        _fn_org = datajson["Params"].setdefault("function", {}).setdefault(organism, {})
        for _fn_rule in ("function_go_kegg", "function_gsva"):
            _fn_org.setdefault(_fn_rule, {})["species"] = _fn_species
        if (_fn_org.get("rnaseq_ora_gsea", {}) or {}).get("enabled"):
            _fill_rnaseq_ora_gsea_species(datajson, organism, "RNAseq")
            rnaseq_ora_gsea_enabled = True
    if rnaseq_ora_gsea_enabled:
        outfiles.append(f"{outdir}/function/rnaseq_ora_gsea/enrichment.done")
    datajson["Params"].setdefault("report", {}).setdefault("generate_report", {})["date"] = time.strftime("%Y-%m-%d", time.localtime())
    for organism in Organisms:
        if enable_fusion:
            outfiles.append(f"{outdir}/fusion/{organism}/arriba_report/arriba_fusion_report.html")
        if enable_StringTie:
            outfiles.append(f"{outdir}/transcripts/{organism}/stringtie_merged.gtf")
            if len(group_pairs) > 0:
                for _st_fig in ("TE_chimeric_group_stacked",
                                "TE_chimeric_te_type_top",
                                "TE_chimeric_te_type_by_group"):
                    _st_fmts = (datajson.get("Params", {}).get("StringTie", {})
                                .get("formats") or ["png"])
                    if isinstance(_st_fmts, str):
                        _st_fmts = [_st_fmts]
                    outfiles += _figs(
                        f"{outdir}/transcripts/{organism}/TE_chimeric/{_st_fig}",
                        _st_fmts)
                outfiles.append(f"{outdir}/transcripts/{organism}/TE_chimeric/TE_chimeric_sample_summary.tsv")
                outfiles.append(f"{outdir}/transcripts/{organism}/TE_chimeric/TE_chimeric_group_summary.tsv")
                outfiles.append(f"{outdir}/transcripts/{organism}/TE_chimeric/TE_chimeric_te_type_counts.tsv")
        if enable_te or enable_deseq2:
            outfiles.append(f"{outdir}/counts/TEtranscripts/{organism}/{organism}_TEcount.tsv")
            outfiles.append(f"{outdir}/counts/TEtranscripts/{organism}/{organism}_TEcount_name.tsv")
        if enable_TElocal:
            outfiles.append(f"{outdir}/counts/TEtranscripts/{organism}/{organism}_TElocal.tsv")
            outfiles.append(f"{outdir}/counts/TEtranscripts/{organism}/{organism}_TElocal_name.tsv")

        outfiles.append(f"{outdir}/counts/featureCounts/{organism}/{organism}_featureCounts.tsv")
        if datajson.get("Params", {}).get("function", {}).get(organism, {}).get("enabled", False):
            outfiles.append(f"{outdir}/function/{organism}/gsva/gsva_scores.tsv")
            _fn_gsva_fmts = (datajson.get("Params", {}).get("function", {})
                             .get(organism, {})
                             .get("function_gsva", {}).get("formats") or ["png"])
            if isinstance(_fn_gsva_fmts, str):
                _fn_gsva_fmts = [_fn_gsva_fmts]
            outfiles += _figs(f"{outdir}/function/{organism}/gsva/gsva_heatmap",
                              _fn_gsva_fmts)
        if enable_report:
            outfiles.append(f"{outdir}/results/{organism}/RNAseq_report.pptx")
            outfiles.append(f"{outdir}/results/{organism}/RNAseq_report_files.xlsx")
            outfiles.append(f"{outdir}/results/{organism}/figures/manifest.tsv")
        # overlap (Venn/UpSet) needs >= 2 contrasts of the same organism;
        # consumes TEcount name tables, same gate as their producer.
        _org_contrasts = [gp for gp in group_pairs if gp.organism == organism]
        if enable_deseq2 and enable_TEcount and len(_org_contrasts) >= 2:
            _ov_fmts = (datajson.get("Params", {}).get("overlap", {})
                        .get("overlap_run", {}).get("formats") or ["png"])
            if isinstance(_ov_fmts, str):
                _ov_fmts = [_ov_fmts]
            for _ov_panel in ("gene_up", "gene_down", "te_up", "te_down"):
                outfiles += _figs(
                    f"{outdir}/venn/{organism}/venn_{_ov_panel}", _ov_fmts)
                outfiles.append(
                    f"{outdir}/venn/{organism}/venn_{_ov_panel}_shared.tsv")
    _rs = datajson.get("Params", {}).get("ReplicationStress", {})
    if (_rs.get("enabled", False) and (enable_te or enable_deseq2) and sample_groups
            and _rs.get("geneset_mouse") and _rs.get("geneset_human")):
        _rs_fmts = _rs.get("formats") or ["png"]
        if isinstance(_rs_fmts, str):
            _rs_fmts = [_rs_fmts]
        _rs_base = _rs.get("basename") or "replication_stress_overview"
        outfiles += _figs(f"{outdir}/function/replication_stress/{_rs_base}", _rs_fmts)
        outfiles.append(f"{outdir}/function/replication_stress/module_scores.tsv")
        outfiles.append(f"{outdir}/function/replication_stress/robustness.tsv")
        if (_rs.get("heatmap_columns") or "samples") == "groups":
            outfiles.append(f"{outdir}/function/replication_stress/module_scores_group_mean.tsv")
            outfiles.append(f"{outdir}/function/replication_stress/module_scores_by_group.tsv")
            outfiles.append(f"{outdir}/function/replication_stress/te_reads_fraction.tsv")
    _se = datajson.get("Params", {}).get("SignallingEntropy", {})
    if _se.get("enabled", False):
        _se_fmts = _se.get("formats") or ["png"]
        if isinstance(_se_fmts, str):
            _se_fmts = [_se_fmts]
        _se_nets = _se.get("networks") or {}
        for organism in sorted(Organisms):
            if not _se_nets.get(organism):
                logger.warning(f"SignallingEntropy enabled but no network configured "
                               f"for organism {organism}")
                continue
            outfiles.append(f"{outdir}/function/signalling_entropy/{organism}/signalling_entropy.tsv")
            outfiles += _figs(f"{outdir}/function/signalling_entropy/{organism}/signalling_entropy",
                              _se_fmts)
    _hu = datajson.get("Params", {}).get("hUSI", {})
    if (_hu.get("enabled", False) and _hu.get("features_rdata")):
        _hu_fmts = _hu.get("formats") or ["png"]
        if isinstance(_hu_fmts, str):
            _hu_fmts = [_hu_fmts]
        _hu_refs = (datajson.get("genome", {}) or {}).get("references", {}) or {}
        for organism in sorted(Organisms):
            if not (_hu_refs.get(organism) or {}).get("gtf"):
                logger.warning(f"hUSI enabled but no gtf configured "
                               f"for organism {organism}")
                continue
            outfiles.append(f"{outdir}/function/husi/{organism}/hUSI_scores.tsv")
            outfiles += _figs(f"{outdir}/function/husi/{organism}/hUSI_scores_barplot",
                              _hu_fmts)
    _register_telomere_terra_outfiles(outfiles, datajson,
                                      genome_paired_samples, genome_single_samples,
                                      outdir)
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    datajson["sample_params"]["genome_paired_samples"] = genome_paired_samples
    datajson["sample_params"]["genome_single_samples"] = genome_single_samples
    return _write_raw_json(datajson, outdir)

def runtRNAseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        meta: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for tRNAseq (mim-tRNAseq) workflow.

    mim-tRNAseq is an all-in-one pipeline for tRNA sequencing analysis:
    tRNA clustering, GSNAP alignment, coverage analysis, modification
    quantification, CCA analysis, and DESeq2 differential expression.

    The pipeline processes all samples together via a sample data sheet.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)
    if not (datajson.get("Params", {}).get("mimseq", {})
            .get("mimseq_tRNAtools", {}) or {}).get("data_dir"):
        datajson.setdefault("Params", {}).setdefault("mimseq", {}).setdefault(
            "mimseq_tRNAtools", {})["data_dir"] = os.path.join(
            root_dir, "modules", "mimseq", "mimseq", "data")
    datajson.setdefault("Params", {}).setdefault("workflow", {})["meta"] = meta
    samples = []
    for sample_id in samples_info_dict:
        samples.append(sample_id)

    outfiles = [f"{outdir}/mimseq/mimseq.done"]

    datajson["sample_params"]["samples"] = samples
    datajson["outfiles"] = outfiles

    return _write_raw_json(datajson, outdir)

def runncRNAseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        design_pairs:List[DesignPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ):
    """Prepare input JSON for ncRNAseq (small/non-coding RNA-seq) workflow.

    Pipeline: jla-demultiplexer -> trim_galore -> subsample -> STAR (star / star_3pass / star_3pass_gene) -> featureCounts + Tailer.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, "ncRNAseq")
    sample_ip_input_map = {}
    ip_samples = []
    input_samples = []
    outfiles = []
    paired_samples = []
    single_samples = []
    layouts = set()
    organisms = set()
    for design_pair in design_pairs:
        sample_ip_input_map[design_pair.exp_sample_id] = design_pair.ctr_sample_id
        ip_samples.append(design_pair.exp_sample_id)
        input_samples.append(design_pair.ctr_sample_id)
    aligner = datajson.get("Params", {}).get("workflow",{}).get("aligner") or "star"
    if aligner == "star_3pass":
        bam_subdir = "common/3_raw_bam"
    elif aligner == "star_3pass_gene":
        bam_subdir = "common/4_per_gene_bam"
    else:
        bam_subdir = "common/3_raw_bam"
    for sample_id, sample_info in samples_info_dict.items():
        organisms.add(sample_info.organism)
        outfiles.append(f"{outdir}/{bam_subdir}/{sample_id}/{sample_id}.bam")
        if aligner in ["star_3pass", "star_3pass_gene"]:
            outfiles.append(f"{outdir}/{bam_subdir}/{sample_id}/{sample_id}_tail.csv")
        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            layouts.add("PE")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            layouts.add("SE")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")
    if len(organisms) != 1:
        raise ValueError(f"meta don't support multiple organsim temporarily, please check your meta file, found: {organisms}")
    for organism in organisms:
        try:
            datajson["Params"]["track"]["igv"]["default"] = resolve_genome(organism)
            datajson["genome"]["default"] = resolve_genome(organism)
        except Exception as e:
            logger.error(f"Failed to resolve genome for organism {organism}: {e}")
            raise ValueError(f"Failed to resolve genome for organism {organism}: {e}")
    for layout in layouts:
        if layout == "PE":
            outfiles.append(f"{outdir}/counts/all_paired_featureCounts.tsv")
        elif layout == "SE":
            outfiles.append(f"{outdir}/counts/all_single_featureCounts.tsv")
    all_samples = paired_samples + single_samples
    outfiles.append(f"{outdir}/tracks/igv_track.html")
    outfiles.append(f"{outdir}/tracks/ucsc_track.txt")
    outfiles.append(f"{outdir}/ncRNAseq_report.pptx")
    outfiles.append(f"{outdir}/ncRNAseq_report_files.xlsx")
    outfiles.append(f"{outdir}/figures/manifest.tsv")
    outfiles += _register_regionplot(datajson, samples_info_dict,
                                     all_samples, outdir, "ncRNAseq")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    datajson["sample_params"]["samples"] = all_samples
    datajson["sample_params"]["raw_files"] = raw_files
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["ip_samples"] = ip_samples
    datajson["sample_params"]["input_samples"] = input_samples
    datajson["sample_params"]["sample_ip_input_map"] = sample_ip_input_map
    return _write_raw_json(datajson, outdir)

def runscRNAseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        raw_files: List[str],
        cellranger_input_dict: Dict[str, CellrangerInput]
    ):
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, "scRNAseq")
    datajson["sample_params"]["cellranger_input_dict"] = {k: v.__dict__ for k, v in cellranger_input_dict.items()}
    outfiles = []
    organisms = set()
    _wf = datajson["Params"]["workflow"]
    counters = datajson.pop("counters", None) or _wf.get("counters") or ["scTE", "cellranger"]
    _wf["counters"] = counters
    paired_samples = []
    single_samples = []
    cellranger_dirs = []
    first_sample_id = next(iter(samples_info_dict))
    first_sample_info = samples_info_dict[first_sample_id]
    if first_sample_info.cellranger_dir and os.path.exists(first_sample_info.cellranger_dir):
        datajson["Params"]["workflow"]["input_mode"] = "cellranger_dir"
    elif first_sample_info.bam and os.path.exists(first_sample_info.bam):
        datajson["Params"]["workflow"]["input_mode"] = "bam"
    else:
        datajson["Params"]["workflow"]["input_mode"] = "fastq"
    for sample_id, sample_info in samples_info_dict.items():
        organisms.add(sample_info.organism)
        if sample_info.cellranger_dir and os.path.exists(sample_info.cellranger_dir):
            cellranger_dirs.append(sample_info.cellranger_dir)
        if sample_info.layout == "PE":
            paired_samples.append(sample_id)
            if "scTE" in counters:
                outfiles.append(f"{outdir}/common/3_raw_h5ad/{sample_id}/{sample_id}_scTE.h5ad")
                outfiles.append(f"{outdir}/common/4_qc_h5ad/{sample_id}/{sample_id}_scTE_qc.h5ad")
            if "cellranger" in counters:
                outfiles.append(f"{outdir}/common/3_raw_h5ad/{sample_id}/{sample_id}_cellranger.h5ad")
                outfiles.append(f"{outdir}/common/4_qc_h5ad/{sample_id}/{sample_id}_cellranger_qc.h5ad")
        elif sample_info.layout == "SE":
            single_samples.append(sample_id)
            if "scTE" in counters:
                outfiles.append(f"{outdir}/common/3_raw_h5ad/{sample_id}/{sample_id}_scTE.h5ad")
                outfiles.append(f"{outdir}/common/4_qc_h5ad/{sample_id}/{sample_id}_scTE_qc.h5ad")
            if "cellranger" in counters:
                outfiles.append(f"{outdir}/common/3_raw_h5ad/{sample_id}/{sample_id}_cellranger.h5ad")
                outfiles.append(f"{outdir}/common/4_qc_h5ad/{sample_id}/{sample_id}_cellranger_qc.h5ad")
        else:
            logger.error(f"Unknown layout type for sample {sample_id}: {sample_info.layout}")
    datajson["sample_params"]["paired_samples"] = paired_samples
    datajson["sample_params"]["single_samples"] = single_samples
    datajson["sample_params"]["cellranger_dirs"] = cellranger_dirs


    cmp_design = datajson.get("sample_params", {}).get("design", {}) or {}
    # design 形状归一化(v2 唯一):groups 平铺全局 +
    # comparisons:{tissue:{对比名:entry}}
    from src.common.util.MetaUtil import design_derived_entries, normalize_design
    _cmp_scopes = normalize_design(cmp_design)[0]

    def _tissue_has_design(t):
        return bool((_cmp_scopes.get(t) or {}).get("comparisons"))

    if len(organisms) != 1:
        raise ValueError(f"meta don't support multiple organsim temporarily, please check your meta file, found: {organisms}")
    try:
        organism = resolve_genome(next(iter(organisms)))
    except Exception as e:
        logger.error(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")
        raise ValueError(f"Failed to resolve genome for organism {next(iter(organisms))}: {e}")

    datajson["genome"]["default"] = organism
    datajson["Params"]["scTE"]["genome"] = organism
    datajson["Params"]["cellranger"]["mkref"]["genome_name"] = organism
    datajson["Params"]["cellranger"]["mkref"]["version"] = time.strftime("%Y-%m-%d", time.localtime())
    counters = _wf["counters"]
    aligner = datajson.pop("aligner", None) or _wf.get("aligner") or "cellranger"
    _wf["aligner"] = aligner
    if "scTE" in counters:
        datajson["Params"]["scanpy"]["scTE"]["scanpy_qc"]["min_genes"] = 200
        datajson["Params"]["scanpy"]["scTE"]["scanpy_qc"]["max_genes"] = 6000
        datajson["Params"]["scanpy"]["scTE"]["scanpy_qc"]["scrublet"] = True
        if aligner == "star":
            datajson["Params"]["scTE"]["cb_tag"] = "CR"
            datajson["Params"]["scTE"]["umi_tag"] = "UR"
        elif aligner == "cellranger":
            datajson["Params"]["scTE"]["cb_tag"] = "CB"
            datajson["Params"]["scTE"]["umi_tag"] = "UB"
        else:
            raise ValueError(f"Unsupported aligner for scTE counter: {aligner}, must be star or cellranger")
    elif "cellranger" in counters:
        datajson["Params"]["scanpy"]["cellranger"]["scanpy_qc"]["min_genes"] = 200
        datajson["Params"]["scanpy"]["cellranger"]["scanpy_qc"]["max_genes"] = 6000
        datajson["Params"]["scanpy"]["cellranger"]["scanpy_qc"]["scrublet"] = True
    else:
        raise ValueError(f"Unsupported counter type: {counters}, must be scTE or cellranger")
    env_llm_method = os.environ.get("LLM_METHOD", None)
    env_llm_model = os.environ.get("LLM_MODEL", None)
    env_llm_api_key = os.environ.get("LLM_API_KEY", None)
    env_llm_base_url = os.environ.get("LLM_BASE_URL", None)
    tissue_samples = {}
    for sid in paired_samples + single_samples:
        tissue = getattr(samples_info_dict.get(sid), "tissue", None) or "unknown"
        tissue_samples.setdefault(tissue, []).append(sid)
    for tissue in tissue_samples.keys():
        for counter in counters:
            if env_llm_method and env_llm_model and env_llm_api_key and env_llm_base_url:
                outfiles.append(f"{outdir}/common/5_combine_h5ad/{tissue}/{tissue}_{counter}_advanced.h5ad")
            else:
                outfiles.append(f"{outdir}/common/5_combine_h5ad/{tissue}/{tissue}_{counter}_merged.h5ad")
            pb_cfg = ((datajson["Params"].get("scanpy", {}).get(counter, {}) or {})
                      .get("scanpy_pseudobulk", {}) or {})
            if pb_cfg.get("enabled") and _tissue_has_design(tissue):
                outfiles.append(f"{outdir}/diff/pseudobulk/{tissue}/{counter}/pseudobulk_report.html")
            sc_cfg = ((datajson["Params"].get("sccoda", {}) or {}).get(counter, {})
                      or {}).get("sccoda_run", {}) or {}
            if sc_cfg.get("enabled") and _tissue_has_design(tissue):
                outfiles.append(f"{outdir}/diff/abundance/{tissue}/{counter}/sccoda_report.html")
            ca = ((datajson["Params"].get("scanpy", {}).get(counter, {}) or {})
                  .get("scanpy_reannotate", {}) or {}).get("cluster_annotations", {}) or {}
            if tissue in ca:
                outfiles.append(f"{outdir}/common/5_combine_h5ad/{tissue}/{tissue}_{counter}_auto.h5ad.reannotated")
    datajson["sample_params"]["tissue_samples"] = tissue_samples
    sample_groups = {}
    for sid in paired_samples + single_samples:
        group = (getattr(samples_info_dict.get(sid), "group", None) or "").strip()
        if group:
            sample_groups.setdefault(group, []).append(sid)
    datajson["sample_params"]["sample_groups"] = sample_groups
    pbgo_cfg = (datajson["Params"].get("function", {}) or {}).get("pseudobulk_ora_gsea", {}) or {}
    if pbgo_cfg.get("enabled"):
        _fill_pseudobulk_ora_gsea_species(datajson, "scRNAseq")
        outfiles.append(f"{outdir}/function/go_kegg/enrichment.done")
        # cross_cell panel: scheduled like every pseudobulk_ora_gsea product once
        # gsea.gmt + set_focus.sets are configured; gene mode only.
        if ((pbgo_cfg.get("gsea") or {}).get("gmt")
                and (pbgo_cfg.get("set_focus") or {}).get("sets")
                and "gene" in (pbgo_cfg.get("modes") or ["all", "gene", "te"])):
            outfiles.append(f"{outdir}/function/go_kegg/cross_cell_index.tsv")
    ccc_cfg = datajson["Params"].get("cell_communication", {}) or {}
    if ccc_cfg.get("enabled"):
        outfiles.append(
            f"{outdir}/function/cell_communication/cell_communication.done")
    tedom_cfg = datajson["Params"].get("tedominant", {}) or {}
    if tedom_cfg.get("enabled"):
        outfiles.append(f"{outdir}/diff/figures_te/te_dominant_clusters.csv")
        outfiles.append(f"{outdir}/diff/figures_te/markers_dotplot.png")
        outfiles.append(f"{outdir}/diff/figures_te/te_dominant.done")
        for tissue in tissue_samples.keys():
            outfiles.append(f"{outdir}/diff/figures_te/cluster_burden_{tissue}.png")
            outfiles.append(f"{outdir}/diff/figures_te/umap_te_{tissue}.png")
    me_cfg = datajson["Params"].get("markerexpr", {}) or {}
    if me_cfg.get("enabled"):
        me_formats = me_cfg.get("formats") or ["png"]
        for me_query in (me_cfg.get("queries") or {}):
            outfiles.append(f"{outdir}/diff/markerexpr/{me_query}/{me_query}_expression.tsv")
            outfiles.append(f"{outdir}/diff/markerexpr/{me_query}/README.md")
            for me_fmt in me_formats:
                outfiles.append(f"{outdir}/diff/markerexpr/{me_query}/{me_query}_dotplot.{me_fmt}")
    scnv_cfg = datajson["Params"].get("scCNV", {}) or {}
    if scnv_cfg.get("enabled"):
        outfiles.append(f"{outdir}/stability/scCNV/scCNV.done")
    tep_cfg = datajson["Params"].get("teprofile", {}) or {}
    if tep_cfg.get("enabled"):
        tep_formats = tep_cfg.get("formats")
        if tep_formats is None:
            tep_formats = ["png"]
        elif isinstance(tep_formats, str):
            tep_formats = [tep_formats]
        tep_layer3 = bool(tep_cfg.get("groups") or tep_cfg.get("contrasts")) \
            or any(_tissue_has_design(t) for t in tissue_samples)
        outfiles.append(f"{outdir}/diff/te_profile/te_profile_baseline.csv")
        outfiles.append(f"{outdir}/diff/te_profile/te_profile_clusters.csv")
        outfiles.append(f"{outdir}/diff/te_profile/te_profile.done")
        for tissue in tissue_samples.keys():
            for fmt in tep_formats:
                outfiles.append(f"{outdir}/diff/te_profile/baseline_te_fraction_{tissue}.{fmt}")
                outfiles.append(f"{outdir}/diff/te_profile/baseline_family_comp_{tissue}.{fmt}")
                outfiles.append(f"{outdir}/diff/te_profile/cluster_deviation_{tissue}.{fmt}")
        if tep_layer3:
            outfiles.append(f"{outdir}/diff/te_profile/te_profile_remodeling.csv")
            outfiles.append(f"{outdir}/diff/te_profile/te_profile_design.json")
            for tissue in tissue_samples.keys():
                for fmt in tep_formats:
                    outfiles.append(f"{outdir}/diff/te_profile/remodeling_shift_{tissue}.{fmt}")
        if any(_tissue_has_design(t) for t in tissue_samples):
            for fmt in tep_formats:
                outfiles.append(f"{outdir}/diff/te_profile/te_fraction_cross_tissue.{fmt}")
            outfiles.append(f"{outdir}/diff/te_profile/te_fraction_compare_design.json")
    rnb_cfg = datajson["Params"].get("RenewalBaseline", {}) or {}
    if rnb_cfg.get("enabled"):
        rnb_formats = rnb_cfg.get("formats") or ["png"]
        if isinstance(rnb_formats, str):
            rnb_formats = [rnb_formats]
        rnb_base = rnb_cfg.get("basename") or "renewal_baseline"
        outfiles += _figs(f"{outdir}/stability/{rnb_base}", rnb_formats)
        outfiles.append(
            f"{outdir}/stability/renewing_compartment_fraction.tsv")
        outfiles.append(
            f"{outdir}/stability/baseline_proliferation.tsv")
    pbo_cfg = datajson["Params"].get("pseudobulk_overlap", {}) or {}
    pbo_run = pbo_cfg.get("pseudobulk_overlap_run", {}) or {}
    pbo_overlap: Dict[str, Any] = {}
    pbo_deg_inputs: Dict[str, str] = {}
    if pbo_cfg.get("enabled"):
        overlap_block = normalize_design(cmp_design).overlap or {}
        if not overlap_block:
            logger.warning(
                "pseudobulk_overlap enabled but the design has no overlap block; "
                "register analyses under 'overlap' in the design JSON")
        entries = design_derived_entries(cmp_design)
        counter = pbo_cfg.get("counter") or "scTE"
        deg_mode = "gene" if (pbo_run.get("unit") or "te_subfamily") == "gene" else "te"
        pb_cfg = ((datajson["Params"].get("scanpy", {}).get(counter, {}) or {})
                  .get("scanpy_pseudobulk", {}) or {})
        for aname, members in overlap_block.items():
            member_tables: Dict[str, str] = {}
            for m in members:
                tissue = (entries.get(m) or {}).get("tissue")
                if not (counter in counters and tissue in tissue_samples
                        and _tissue_has_design(tissue) and pb_cfg.get("enabled")
                        and deg_mode in (pb_cfg.get("deg_mode") or ["gene"])):
                    logger.warning(
                        f"pseudobulk_overlap: analysis {aname!r} member {m!r} has "
                        f"no DEG table source (tissue {tissue!r}, counter "
                        f"{counter!r}, deg_mode {deg_mode!r}); need "
                        f"Params.scanpy.{counter}.scanpy_pseudobulk.enabled with "
                        f"deg_mode containing {deg_mode!r} and {counter!r} in "
                        f"Params.workflow.counters — analysis skipped")
                    member_tables = {}
                    break
                member_tables[m] = (
                    f"{outdir}/diff/pseudobulk/{tissue}/{counter}/"
                    f"deg_pseudobulk_{deg_mode}/all_pseudobulk_DEG.csv")
            if not member_tables:
                continue
            if len(members) > 4:
                logger.warning(
                    f"pseudobulk_overlap: analysis {aname!r} has {len(members)} "
                    f"members; the module rule covers 2-4 member analyses only "
                    f"(venn geometry) — split it in the design overlap block, "
                    f"analysis skipped")
                continue
            pbo_overlap[aname] = list(members)
            pbo_deg_inputs.update(member_tables)
        if pbo_overlap:
            datajson["sample_params"]["overlap_analyses"] = pbo_overlap
            datajson["sample_params"]["deg_inputs"] = pbo_deg_inputs
            pbo_formats = pbo_run.get("formats") or ["png"]
            if isinstance(pbo_formats, str):
                pbo_formats = [pbo_formats]
            for aname in pbo_overlap:
                pbo_base = f"{outdir}/diff/overlap/{aname}"
                outfiles.append(f"{pbo_base}/overlap_counts.tsv")
                outfiles.append(f"{pbo_base}/region_members.tsv")
                for fmt in pbo_formats:
                    outfiles.append(f"{pbo_base}/venn.{fmt}")
    outfiles += _register_teposition(datajson, outdir, "scRNAseq")
    datajson["outfiles"] = outfiles
    return _write_raw_json(datajson, outdir)



def _contrasts_from_group_pairs(
        group_pairs: List[CompareGroupPair],
) -> Dict[str, Dict[str, List[str]]]:
    """Meta-derived contrast map: name -> {group -> [samples]}.

    Shared by every group-level Fiber-seq analysis (mods, diff, ...):
    one source of grouping (the meta design/group columns that drive
    group_pairs), no per-module design files.
    """
    contrasts: Dict[str, Dict[str, List[str]]] = {}
    for gp in group_pairs:
        contrasts[f"{gp.ctr_group_name}_vs_{gp.exp_group_name}"] = {
            gp.ctr_group_name: list(gp.ctr_sample_ids),
            gp.exp_group_name: list(gp.exp_sample_ids),
        }
    return contrasts


def _derive_two_groups(
        group_pairs: List[CompareGroupPair],
) -> Dict[str, List[str]]:
    """Single-contrast meta-derived groups: control first, experimental second.

    Empty when the meta design yields zero or multiple contrasts — a two-group
    analysis cannot pick one automatically.
    """
    contrasts = _contrasts_from_group_pairs(group_pairs)
    if len(contrasts) != 1:
        return {}
    return next(iter(contrasts.values()))


def runFiberseq(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        group_pairs: List[CompareGroupPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ) -> str:
    """Prepare input JSON for Fiber-seq workflow.

    Pipeline: ft predict-m6a → ft fire → pbmm2 align → ft extract/call-peaks/qc
    Reference: Stergachis et al., 2020, Science (DOI: 10.1126/science.aaz1646).
    Guide: https://fiberseq.github.io/

    `Params.sv.enabled` gates the SV comparison analysis (modules/sv).
    Comparisons follow the DESeq2 group_pairs design (name -> group names
    + sample name lists), derived from the design model group pairs.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, "Fiberseq")
    _fill_organism_samples(datajson, samples_info_dict)

    outfiles = []
    samples = []
    genome_versions = set()
    default_ref = _resolve_genome_ref(datajson, samples_info_dict, "Fiberseq")
    enable_annotate = _enabled(datajson, "annotate")
    enable_motif = _enabled(datajson, "motif")
    enable_footprint = _enabled(datajson, "footprint")
    enable_nucpos = _enabled(datajson, "nucpos")
    enable_track = _enabled(datajson, "track")
    enable_coactuation = _enabled(datajson, "coactuation")
    enable_censat = _enabled(datajson, "censat")
    _fh_cfg = datajson.get("Params", {}).get("fiberhmm", {}) or {}
    enable_fiberhmm = (bool(_fh_cfg.get("enabled", False))
                       if isinstance(_fh_cfg, dict) else False)
    enable_rnap = _enabled(datajson, "rnap")
    _rnap_genes_bed = default_ref.get("genes_bed") or ""
    _rnap_gtf = default_ref.get("gtf") or ""
    _rnap_genes_valid = bool(_rnap_genes_bed) and os.path.isfile(_rnap_genes_bed)
    _rnap_can_generate = bool(_rnap_gtf) and os.path.isfile(_rnap_gtf)
    if enable_rnap and not _rnap_genes_valid and not _rnap_can_generate:
        logger.warning(
            "Fiberseq: neither a valid genome.references.<version>.genes_bed "
            "nor an existing GTF to generate one (rule genome_genes_bed) is "
            "available; skipping the rnap analysis.")
        enable_rnap = False
    elif enable_rnap and not _rnap_genes_valid:
        logger.info(
            "Fiberseq: genome.references.<version>.genes_bed missing or "
            "invalid; rule genome_genes_bed will generate "
            "genes_tss.bed under the workflow genome dir.")
    _fh_mg_cfg = ((_fh_cfg.get("fiberhmm_metagene") or {})
                  if isinstance(_fh_cfg, dict) else {})
    enable_fh_metagene = bool(enable_fiberhmm and isinstance(_fh_mg_cfg, dict)
                              and _fh_mg_cfg.get("enabled", True))
    _fh_mg_run_compare = False
    if enable_fh_metagene and not (_rnap_genes_valid or _rnap_can_generate):
        logger.warning(
            "Fiberseq: fiberhmm_metagene requires genome.references."
            "<version>.genes_bed (or a GTF readable by the genome dir); "
            "skipping the TSS metagene analysis.")
        enable_fh_metagene = False
    if enable_fh_metagene:
        _fh_gr = _fh_mg_cfg.get("groups") or {}
        if not _fh_gr:
            _fh_gr = _derive_two_groups(group_pairs)
            if _fh_gr:
                datajson.setdefault("Params", {}).setdefault(
                    "fiberhmm", {}).setdefault(
                    "fiberhmm_metagene", {})["groups"] = _fh_gr
                logger.info(
                    "Fiberseq: Params.fiberhmm.fiberhmm_metagene.groups "
                    "auto-derived from the meta design columns (control "
                    f"first, experimental second): {_fh_gr!r}")
        if not _fh_gr:
            logger.warning(
                "Fiberseq: Params.fiberhmm.fiberhmm_metagene.groups is not "
                "configured and the meta design yields no single contrast; "
                "skipping the metagene comparison (per-sample metagene tables "
                "are still produced).")
        elif len(_fh_gr) != 2 or not all(_fh_gr.values()):
            raise ValueError(
                "Fiberseq: Params.fiberhmm.fiberhmm_metagene.groups must "
                "define exactly 2 non-empty groups (label -> [samples]); got: "
                f"{_fh_gr!r}. Set Params.fiberhmm.fiberhmm_metagene.enabled="
                "false to skip this analysis.")
        else:
            _fh_mg_run_compare = True
    enable_spacing = _enabled(datajson, "spacing")
    _spacing_pairs = ((datajson.get("Params", {}).get("spacing", {}) or {})
                      .get("pairs_tsv") or "")
    if enable_spacing and not _spacing_pairs:
        logger.warning(
            "Fiberseq: Params.spacing.pairs_tsv is empty (no LASSI ligation "
            "pair table configured); skipping the spacing analysis. "
            "Set Params.spacing.pairs_tsv to enable.")
        enable_spacing = False
    enable_quant = _enabled(datajson, "quant")
    enable_diff = _enabled(datajson, "diff")
    enable_haplotype = _enabled(datajson, "haplotype")
    enable_lsdc = _enabled(datajson, "ldsc")
    enable_function = _enabled(datajson, "function")
    enable_sv = _enabled(datajson, "sv")
    enable_telomere = _enabled(datajson, "telomere")
    _fill_hifiasm_enabled(datajson, "Fiberseq")
    if enable_telomere:
        enable_telomere = _telomere_skip_unavailable_methods(
            datajson, "Fiberseq",
            datajson.get("assembly_dir") or f"{outdir}/assembly",
            list(samples_info_dict))
    want_motif = enable_motif or enable_footprint
    want_quant = enable_quant or enable_diff or enable_haplotype
    want_eccdna = _enabled(datajson, "decoil") and default_ref.get("gtf")
    _sawfish_params = datajson.get("Params", {}).get("sawfish", {}) or {}
    enable_cnv = bool(_sawfish_params.get("enabled", False))
    cnv_call_sv = bool(_sawfish_params.get("call_sv", False))

    for sample_id, sample_info in samples_info_dict.items():
        genome_versions.add(sample_info.organism)
        samples.append(sample_id)
        outfiles.append(f"{outdir}/common/2_fiberseq_bam/{sample_id}/{sample_id}.fiberseq.fire.bam")
        outfiles.append(f"{outdir}/common/3_align_bam/{sample_id}/{sample_id}.fiberseq.fire.sorted.bam")
        outfiles.append(f"{outdir}/common/3_align_bam/{sample_id}/{sample_id}.fiberseq.fire.sorted.bai")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.m6a.bed.gz")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.nuc.bed.gz")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.msp.bed.gz")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.cpg.bed.gz")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.fire_peaks.bed")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.fire_fdr_table.tsv")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.fire.bed.gz")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.qc.tsv")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.fibers.bed")
        outfiles.append(f"{outdir}/common/4_elements/{sample_id}/{sample_id}.fibers.shuffled.bed")
        outfiles.append(f"{outdir}/common/6_coverage_bw/{sample_id}/{sample_id}.coverage.bw")

        if enable_annotate:
            outfiles.append(f"{outdir}/fiberseq_analysis/annotate/{sample_id}/{sample_id}.peaks_annotated.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/annotate/{sample_id}/{sample_id}.peaks_summary.tsv")
        if want_motif:
            outfiles.append(f"{outdir}/fiberseq_analysis/motif/{sample_id}/{sample_id}.motif_sites.bed")
        if enable_motif:
            outfiles.append(f"{outdir}/fiberseq_analysis/motif/{sample_id}/{sample_id}.motif_profile.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/motif/{sample_id}/{sample_id}.motif_footprint_scores.tsv")
            _motif_fmts = (datajson.get("Params", {}).get("motif", {})
                           .get("motif_profile", {}).get("formats") or ["pdf"])
            if isinstance(_motif_fmts, str):
                _motif_fmts = [_motif_fmts]
            outfiles += _figs(
                f"{outdir}/fiberseq_analysis/motif/{sample_id}/{sample_id}.motif_profile",
                _motif_fmts)
        if enable_footprint:
            outfiles.append(f"{outdir}/fiberseq_analysis/footprint/{sample_id}/{sample_id}.footprint_categories.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/footprint/{sample_id}/{sample_id}.footprint_profiles.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/footprint/{sample_id}/{sample_id}.footprint_scores.tsv")
            _footprint_fmts = (datajson.get("Params", {}).get("footprint", {})
                               .get("footprint_run", {}).get("formats") or ["pdf"])
            if isinstance(_footprint_fmts, str):
                _footprint_fmts = [_footprint_fmts]
            outfiles += _figs(
                f"{outdir}/fiberseq_analysis/footprint/{sample_id}/{sample_id}.footprint_profile",
                _footprint_fmts)
        if enable_nucpos:
            outfiles.append(f"{outdir}/fiberseq_analysis/nucpos/{sample_id}/{sample_id}.nuc_offset_per_anchor.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/nucpos/{sample_id}/{sample_id}.nuc_offset_summary.tsv")
            _nucpos_fmts = (datajson.get("Params", {}).get("nucpos", {})
                            .get("nucpos_run", {}).get("formats") or ["pdf"])
            if isinstance(_nucpos_fmts, str):
                _nucpos_fmts = [_nucpos_fmts]
            outfiles += _figs(
                f"{outdir}/fiberseq_analysis/nucpos/{sample_id}/{sample_id}.nucpos",
                _nucpos_fmts)
        if enable_track:
            outfiles.append(f"{outdir}/fiberseq_analysis/track/{sample_id}/{sample_id}.accessibility.bw")
            outfiles.append(f"{outdir}/fiberseq_analysis/track/{sample_id}/{sample_id}.m6a_density.bw")
            outfiles.append(f"{outdir}/fiberseq_analysis/track/{sample_id}/trackDb.txt")
        if enable_fiberhmm:
            _fh_bam_dir = f"{outdir}/common/7_fiberhmm_bam/{sample_id}"
            _fh_keep = ((datajson.get("Params", {}) or {}).get("fiberhmm", {}) or {}).get("keep_intermediates", True)
            if _fh_keep is not False:
                outfiles.append(f"{_fh_bam_dir}/{sample_id}.fiberhmm.bam")
                outfiles.append(f"{_fh_bam_dir}/{sample_id}.fiberhmm.bam.bai")
            outfiles.append(f"{_fh_bam_dir}/qc/{sample_id}.fiberhmm.qc.tsv")
            outfiles.append(f"{_fh_bam_dir}/qc/{sample_id}.fiberhmm.qc.json")
            outfiles.append(f"{_fh_bam_dir}/qc/{sample_id}.fiberhmm.qc.curves.json")
            outfiles.append(f"{_fh_bam_dir}/qc/{sample_id}.fiberhmm.qc.png")
            outfiles.append(f"{_fh_bam_dir}/qc/{sample_id}.fiberhmm.qc.pdf")
            _fh_sdir = f"{outdir}/fiberhmm/{sample_id}"
            for _fh_track in ("nucleosome", "msp", "tf", "m6a"):
                outfiles.append(
                    f"{_fh_sdir}/tracks/{sample_id}.fiberhmm_{_fh_track}.bed.gz")
            if enable_fh_metagene:
                _fh_mg_dir = f"{_fh_sdir}/metagene"
                outfiles.append(f"{_fh_mg_dir}/{sample_id}.fiberhmm_metagene.tsv")
                outfiles.append(f"{_fh_mg_dir}/{sample_id}.fiberhmm_tss_proximal.tsv")
        if enable_rnap:
            _rnap_sdir = f"{outdir}/fiberseq_analysis/rnap/{sample_id}"
            outfiles.append(f"{_rnap_sdir}/{sample_id}.rnap_footprints.tsv")
            outfiles.append(f"{_rnap_sdir}/{sample_id}.rnap_gene_reads.tsv")
            outfiles.append(f"{_rnap_sdir}/{sample_id}.rnap_nuc_gmm.tsv")
            outfiles.append(f"{_rnap_sdir}/{sample_id}.rnap_summary.tsv")
        if want_quant:
            outfiles.append(f"{outdir}/fiberseq_analysis/quant/{sample_id}/{sample_id}.region_quant.tsv")
        if enable_coactuation:
            outfiles.append(f"{outdir}/fiberseq_analysis/coactuation/{sample_id}/{sample_id}.coactuation_pairs.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/coactuation/{sample_id}/{sample_id}.coactuation_unit_scan.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/coactuation/{sample_id}/{sample_id}.coactuation_hotspots.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/coactuation/{sample_id}/{sample_id}.coactuation_summary.tsv")
        if enable_censat:
            outfiles.append(f"{outdir}/fiberseq_analysis/censat/{sample_id}/{sample_id}.censat_regions.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/censat/{sample_id}/{sample_id}.censat_class_summary.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/censat/{sample_id}/{sample_id}.censat_profile.tsv")
            _censat_fmts = (datajson.get("Params", {}).get("censat", {})
                            .get("censat_run", {}).get("formats") or ["pdf"])
            if isinstance(_censat_fmts, str):
                _censat_fmts = [_censat_fmts]
            outfiles += _figs(
                f"{outdir}/fiberseq_analysis/censat/{sample_id}/{sample_id}.censat_profile",
                _censat_fmts)
        if enable_spacing:
            _sp_sdir = f"{outdir}/fiberseq_analysis/spacing/{sample_id}"
            outfiles.append(f"{_sp_sdir}/{sample_id}.fiber_types.tsv")
            outfiles.append(f"{_sp_sdir}/{sample_id}.fiber_type_summary.tsv")
            outfiles.append(f"{_sp_sdir}/{sample_id}.fiber_type_profiles.tsv")
            _spacing_typing_fmts = (datajson.get("Params", {}).get("spacing", {})
                                    .get("spacing_typing", {}).get("formats")
                                    or ["png", "pdf"])
            if isinstance(_spacing_typing_fmts, str):
                _spacing_typing_fmts = [_spacing_typing_fmts]
            outfiles += _figs(
                f"{_sp_sdir}/{sample_id}.fiber_types", _spacing_typing_fmts)

        if enable_telomere:
            _TEL_METHODS = ("telogator2", "assembly_scan", "read_density", "tidk", "telseq")
            _tel_methods = (datajson.get("Params", {}).get("telomere", {}).get("method")
                            or list(_TEL_METHODS))
            if isinstance(_tel_methods, str):
                _tel_methods = [_tel_methods]
            _bad_tel = [m for m in _tel_methods if m not in _TEL_METHODS]
            if _bad_tel:
                raise ValueError(
                    f"Fiberseq: Params.telomere.method has unknown method(s) {_bad_tel}; "
                    f"valid methods: {list(_TEL_METHODS)}.")
            _tel_fmts = (datajson.get("Params", {}).get("telomere", {})
                         .get("formats") or ["png"])
            if isinstance(_tel_fmts, str):
                _tel_fmts = [_tel_fmts]
            _tb = f"{outdir}/telomere/length"
            if "telogator2" in _tel_methods:
                outfiles.append(f"{_tb}/telogator2/{sample_id}/tlens_by_allele.tsv")
                outfiles.append(f"{_tb}/telogator2/{sample_id}/all_final_alleles.png")
                outfiles.append(f"{_tb}/telogator2/{sample_id}/violin_atl.png")
            if "assembly_scan" in _tel_methods:
                outfiles.append(f"{_tb}/assembly_scan/{sample_id}/{sample_id}_assembly_telomere_stats.txt")
                outfiles += _figs(
                    f"{_tb}/assembly_scan/{sample_id}/{sample_id}_assembly_telomere_length", _tel_fmts)
            if "read_density" in _tel_methods:
                outfiles.append(f"{_tb}/read_density/{sample_id}/{sample_id}_read_telomere_stats.txt")
                outfiles += _figs(
                    f"{_tb}/read_density/{sample_id}/{sample_id}_read_telomere_content", _tel_fmts)
            if "tidk" in _tel_methods:
                outfiles.append(f"{_tb}/tidk/{sample_id}/{sample_id}_tidk_telomeres.tsv")
                outfiles += _figs(f"{_tb}/tidk/{sample_id}/{sample_id}_tidk_telomeres", _tel_fmts)
            if "telseq" in _tel_methods:
                outfiles.append(f"{_tb}/telseq/{sample_id}/{sample_id}_telseq.tsv")
                outfiles.append(f"{_tb}/telseq/{sample_id}/{sample_id}_telseq_stats.txt")
                outfiles += _figs(f"{_tb}/telseq/{sample_id}/{sample_id}_telseq", _tel_fmts)
            if ("assembly_scan" in _tel_methods or "read_density" in _tel_methods
                    or "telseq" in _tel_methods):
                for _p in ("reference_telomere_tracts.bed", "reference_its_blacklist.bed",
                           "reference_ref_arm_telomeres.tsv", "reference_genome_size.txt",
                           "reference_genome_tel_gc_length.txt",
                           "reference_ref_telomere_stats.txt"):
                    outfiles.append(f"{_tb}/ref_annot/{_p}")
                outfiles += _figs(f"{_tb}/ref_annot/reference_ref_telomere_lengths", _tel_fmts)
            if "read_density" in _tel_methods:
                for _f in _tel_fmts:
                    outfiles.append(f"{_tb}/read_density/combined.{_f}")
            if "telseq" in _tel_methods:
                for _f in _tel_fmts:
                    outfiles.append(f"{_tb}/telseq/combined.{_f}")
            _dq_bed = ((datajson.get("Params", {}).get("telomere", {})
                        .get("depth_qc", {}) or {}).get("telomere_bed"))
            if _dq_bed:
                outfiles.append(f"{_tb}/depth_qc/{sample_id}/{sample_id}_telomere_region_depth_stats.txt")
            outfiles.append(f"{outdir}/telomere/composition/telomere_summary.tsv")
            outfiles.append(f"{outdir}/telomere/composition/telomere_composition.tsv")
            for _f in _tel_fmts:
                outfiles.append(f"{outdir}/telomere/composition/telomere_length_violin.{_f}")
            if "assembly_scan" in _tel_methods:
                outfiles.append(f"{outdir}/telomere/regions/{sample_id}/{sample_id}.telomere.bed")

        _register_hifiasm_qc(outfiles, datajson, f"{outdir}/assembly", sample_id)

        if enable_haplotype:
            outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_snv_indel/{sample_id}/{sample_id}.vcf.gz.csi")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.svsig.gz")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.vcf.gz.csi")
            _hip_keep = ((datajson.get("Params", {}) or {}).get("hiphase", {}) or {}).get("keep_intermediates", True)
            if _hip_keep is not False:
                outfiles.append(f"{outdir}/common/5_phased_bam/{sample_id}/{sample_id}.phased.bam")
            outfiles.append(f"{outdir}/common/5_phased_bam/{sample_id}/{sample_id}.phased.vcf.gz")
            outfiles.append(f"{outdir}/common/5_phased_bam/{sample_id}/{sample_id}.phased.vcf.gz.tbi")
            phased_dir = f"{outdir}/common/5_phased_bam"
            for hap in ("hap1", "hap2"):
                outfiles.append(f"{phased_dir}/{sample_id}/{sample_id}.{hap}.m6a.bed.gz")
                outfiles.append(f"{phased_dir}/{sample_id}/{sample_id}.{hap}.nuc.bed.gz")
                outfiles.append(f"{phased_dir}/{sample_id}/{sample_id}.{hap}.msp.bed.gz")
                outfiles.append(f"{phased_dir}/{sample_id}/{sample_id}.{hap}.cpg.bed.gz")
                outfiles.append(f"{outdir}/fiberseq_analysis/quant/{sample_id}/{sample_id}.{hap}.region_quant.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/haplotype/{sample_id}/{sample_id}.haplotype_diff.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/haplotype/{sample_id}/{sample_id}.haplotype_summary.tsv")

        if want_eccdna:
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/reconstruct.bed")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/reconstruct.ecDNA.bed")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/reconstruct.ecDNA.filtered.bed")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/decoil/summary.txt")
            formats = datajson.get("Params", {}).get("decoil", {}).get("structure", {}).get("formats") or ["png"]
            if isinstance(formats, str):
                formats = [formats]
            if not isinstance(formats, list) or not all(isinstance(f, str) for f in formats):
                raise ValueError("Params.decoil.structure.formats must be a list of strings")
            for fmt in formats:
                outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/decoil_stats.{fmt}")
                outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/decoil_structure.{fmt}")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/decoil_structure_genes.tsv")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/igv_ecdna.html")
            outfiles.append(f"{outdir}/eccdna/sample/{sample_id}/visualization/ucsc_track.txt")
            _decoil_cmp_fmts = (datajson.get("Params", {}).get("decoil", {})
                                .get("compare", {}).get("formats") or ["png"])
            if isinstance(_decoil_cmp_fmts, str):
                _decoil_cmp_fmts = [_decoil_cmp_fmts]
            outfiles += _figs(f"{outdir}/eccdna/analysis/compare/decoil_compare",
                              _decoil_cmp_fmts)
            outfiles.append(f"{outdir}/eccdna/analysis/compare/decoil_compare_shared_unique.tsv")
        if enable_sv:
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.svsig.gz")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_sv/{sample_id}/{sample_id}.sv.vcf.gz.csi")

    if enable_cnv:
        outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.cnv.vcf.gz")
        outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.cnv.vcf.gz.csi")
        outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish_cnv_summary.tsv")
        if cnv_call_sv:
            outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.sv.vcf.gz")
            outfiles.append(f"{outdir}/variation/germline_cnv/cnv/sawfish.sv.vcf.gz.csi")

    _run_compare = {}
    _compare_refs = {
        "telocen_norm": ("telocen_bed",),
        "repeatome": ("telocen_bed", "sat_arrays_bed", "repeat_universe_bed",
                      "fai_index"),
        "cen_read_level": ("sat_arrays_bed", "alphasat_panel"),
        "epi_drift": ("fai_index",),
        "mods_relationship": ("fasta", "fai_index"),
    }
    for _step in ("telocen_norm", "epi_drift", "cen_read_level",
                  "repeatome", "mods_relationship"):
        if not _enabled(datajson, _step):
            _run_compare[_step] = False
            continue
        _missing_refs = [k for k in _compare_refs.get(_step, ())
                         if not default_ref.get(k)]
        if _missing_refs:
            logger.warning(
                f"Fiberseq: Params.{_step} requires "
                f"{', '.join('genome.' + k for k in _missing_refs)} which is "
                f"not configured for genome "
                f"'{datajson.get('genome', {}).get('default')}'; skipping the "
                f"{_step} analysis. Set Params.{_step}.enabled=false to "
                f"silence this warning.")
            _run_compare[_step] = False
            continue
        _gr = (datajson.get("Params", {}).get(_step, {}) or {}).get("groups") or {}
        if not _gr:
            _gr = _derive_two_groups(group_pairs)
            if _gr:
                datajson.setdefault("Params", {}).setdefault(_step, {})["groups"] = _gr
                logger.info(
                    f"Fiberseq: Params.{_step}.groups auto-derived from the meta "
                    f"design columns (control first, experimental second): {_gr!r}")
        if not _gr:
            logger.warning(
                f"Fiberseq: Params.{_step}.groups is not configured and the meta "
                f"design yields no single contrast to derive from; skipping "
                f"the {_step} analysis (set groups={{label: [samples]}} or add "
                f"ctr_/exp_ design columns to the meta to enable).")
            _run_compare[_step] = False
        elif len(_gr) != 2 or not all(_gr.values()):
            raise ValueError(
                f"Fiberseq: Params.{_step}.groups must define exactly 2 "
                f"non-empty groups (label -> [samples]); got: {_gr!r}. "
                f"Set Params.{_step}.enabled=false to skip this analysis.")
        else:
            _run_compare[_step] = True
    if _run_compare.get("telocen_norm"):
        _tn_fmts = (datajson.get("Params", {}).get("telocen_norm", {})
                    .get("formats") or ["png"])
        if isinstance(_tn_fmts, str):
            _tn_fmts = [_tn_fmts]
        outfiles.append(f"{outdir}/fiberseq_analysis/telocen_norm/region_normalized.tsv")
        outfiles.append(f"{outdir}/fiberseq_analysis/telocen_norm/class_diff_normalized.tsv")
        outfiles += _figs(f"{outdir}/fiberseq_analysis/telocen_norm/telocen_normalized",
                          _tn_fmts)
    if _run_compare.get("epi_drift"):
        _ed_fmts = (datajson.get("Params", {}).get("epi_drift", {})
                    .get("formats") or ["png"])
        if isinstance(_ed_fmts, str):
            _ed_fmts = [_ed_fmts]
        _ed_mods = (datajson.get("Params", {}).get("epi_drift", {})
                    .get("mod") or ["5mC"])
        if isinstance(_ed_mods, str):
            _ed_mods = [_ed_mods]
        _ed_tags = [{"5mC": "_5mC", "5hmC": "_5hmC", "5mC+5hmC": "_5mC_5hmC"}.get(
            m, "_" + m) for m in _ed_mods]
        for _ed_tag in _ed_tags:
            outfiles.append(f"{outdir}/fiberseq_analysis/epi_drift/"
                            f"epigenetic_drift{_ed_tag}_windows.tsv")
            outfiles.append(f"{outdir}/fiberseq_analysis/epi_drift/"
                            f"epigenetic_drift{_ed_tag}.json")
            outfiles += _figs(f"{outdir}/fiberseq_analysis/epi_drift/"
                              f"epigenetic_drift{_ed_tag}", _ed_fmts)
    if enable_fiberhmm and enable_fh_metagene and _fh_mg_run_compare:
        _fh_mg_fmts = _fh_mg_cfg.get("formats") or ["png", "pdf"]
        if isinstance(_fh_mg_fmts, str):
            _fh_mg_fmts = [_fh_mg_fmts]
        _fh_cmp_base = f"{outdir}/fiberhmm/metagene_compare"
        outfiles.append(f"{_fh_cmp_base}/metagene_compare.tsv")
        outfiles.append(f"{_fh_cmp_base}/proximal_class_tests.tsv")
        outfiles += _figs(f"{_fh_cmp_base}/tss_metagene", _fh_mg_fmts)
    if _run_compare.get("mods_relationship"):
        _mr_fmts = (datajson.get("Params", {}).get("mods_relationship", {})
                    .get("formats") or ["png"])
        if isinstance(_mr_fmts, str):
            _mr_fmts = [_mr_fmts]
        _mr_base = f"{outdir}/fiberseq_analysis/mods_relationship"
        outfiles.append(f"{_mr_base}/summary/global_stats.tsv")
        outfiles.append(f"{_mr_base}/summary/window_rates.tsv")
        outfiles.append(f"{_mr_base}/summary/context_stats_long.tsv")
        outfiles.append(f"{_mr_base}/summary/stats_summary.tsv")
        outfiles.append(f"{_mr_base}/data_manifest.tsv")
        _mr_ref = ((datajson.get("genome", {}) or {}).get("references", {}) or {}).get(
            (datajson.get("genome", {}) or {}).get("default", ""), {}) or {}
        _mr_stems = ["fig1_global_composition", "fig2_m5c_5hmc_relationship",
                     "fig3_aging_delta", "fig6_single_molecule"]
        if _mr_ref.get("genes_bed") and _mr_ref.get("repeat_bed"):
            _mr_stems += ["fig4_context_5mc", "fig5_context_5hmc"]
        for _mr_stem in _mr_stems:
            outfiles += _figs(f"{_mr_base}/conclusion_figures/{_mr_stem}",
                              _mr_fmts)
    if _run_compare.get("cen_read_level"):
        _cl_fmts = (datajson.get("Params", {}).get("cen_read_level", {})
                    .get("formats") or ["png"])
        if isinstance(_cl_fmts, str):
            _cl_fmts = [_cl_fmts]
        _cl_out = f"{outdir}/fiberseq_analysis/cen_read_level"
        _cl_groups = (datajson.get("Params", {}).get("cen_read_level", {})
                      .get("groups") or {})
        for _cl_s in [s for v in _cl_groups.values() for s in v]:
            outfiles.append(f"{_cl_out}/{_cl_s}_known_aligned_names.txt")
            outfiles.append(f"{_cl_out}/{_cl_s}_alphasat_reads.tsv")
            outfiles.append(f"{_cl_out}/{_cl_s}_scan_summary.json")
        outfiles.append(f"{_cl_out}/cen_read_level_stats.tsv")
        outfiles += _figs(f"{_cl_out}/fig1_attrition_abundance", _cl_fmts)
        outfiles += _figs(f"{_cl_out}/fig2_accessibility", _cl_fmts)
        outfiles += _figs(f"{_cl_out}/fig3_mcpg", _cl_fmts)
    if _run_compare.get("repeatome"):
        _ra_out = f"{outdir}/fiberseq_analysis/repeatome"
        _rt_mods = (datajson.get("Params", {}).get("repeatome", {})
                    .get("mod") or ["m6A", "5mC", "5hmC"])
        if isinstance(_rt_mods, str):
            _rt_mods = [_rt_mods]
        _rt_tags = [{"m6A": "_m6A", "5mC": "_5mC", "5hmC": "_5hmC",
                     "5mC+5hmC": "_5mC_5hmC"}.get(m, "_" + m)
                    for m in _rt_mods]
        outfiles.append(f"{_ra_out}/random_windows.bed")
        for _rt_tag in _rt_tags:
            for _ra_tsv in ("random_windows", "telocen_regions_quant",
                            "sat_arrays_quant", "te_family_quant",
                            "class_summary"):
                outfiles.append(f"{_ra_out}/{_ra_tsv}{_rt_tag}.tsv")
        _rt_fmts = (datajson.get("Params", {}).get("repeatome", {})
                    .get("formats") or ["png"])
        if isinstance(_rt_fmts, str):
            _rt_fmts = [_rt_fmts]
        outfiles += _figs(f"{_ra_out}/fig_repeatome_mod_channels", _rt_fmts)

    enable_replication = _enabled(datajson, "replication")
    _rep_labeled = ((datajson.get("Params", {}).get("replication", {}) or {})
                    .get("labeled") or {})
    if enable_replication and not _rep_labeled:
        logger.warning(
            "Fiberseq: Params.replication.labeled is empty (no BrdU(+) "
            "read-name lists configured); skipping the replication analysis. "
            "Set Params.replication.labeled = {sample_id: path} to enable.")
        enable_replication = False
    if enable_replication:
        _rep_out = f"{outdir}/fiberseq_analysis/replication"
        for _rep_tsv in ("accessibility_foldchange", "footprint_sizes",
                         "type_enrichment", "tf_windows", "tf_profile"):
            outfiles.append(f"{_rep_out}/{_rep_tsv}.tsv")
        _rep_fmts = (datajson.get("Params", {}).get("replication", {})
                     .get("replication_run", {}).get("formats") or ["png"])
        if isinstance(_rep_fmts, str):
            _rep_fmts = [_rep_fmts]
        outfiles += _figs(f"{_rep_out}/replicating", _rep_fmts)

    if enable_spacing:
        _sp_out = f"{outdir}/fiberseq_analysis/spacing"
        for _sp_tsv in ("pair_or", "homotypy_score", "distance_decay",
                        "stratified_tests"):
            outfiles.append(f"{_sp_out}/homotypy/{_sp_tsv}.tsv")
        _spacing_hom_fmts = (datajson.get("Params", {}).get("spacing", {})
                             .get("spacing_homotypy", {}).get("formats")
                             or ["png", "pdf"])
        if isinstance(_spacing_hom_fmts, str):
            _spacing_hom_fmts = [_spacing_hom_fmts]
        outfiles += _figs(f"{_sp_out}/homotypy/homotypy", _spacing_hom_fmts)

    if enable_rnap:
        _rnap_c = (datajson.get("Params", {}).get("rnap", {})
                   .get("rnap_coupling", {}) or {})
        _rnap_feature = _rnap_c.get("feature") or "ppp"
        _rnap_fmts = _rnap_c.get("formats") or ["png", "pdf"]
        if isinstance(_rnap_fmts, str):
            _rnap_fmts = [_rnap_fmts]
        _rnap_coupling_dir = f"{outdir}/fiberseq_analysis/rnap/coupling"
        outfiles.append(
            f"{_rnap_coupling_dir}/rnap_pair_coupling.{_rnap_feature}.tsv")
        outfiles.append(
            f"{_rnap_coupling_dir}/rnap_binned_or.{_rnap_feature}.tsv")
        outfiles += _figs(
            f"{_rnap_coupling_dir}/rnap_coupling.{_rnap_feature}", _rnap_fmts)

    coactuation_fig_groups = {}
    if enable_coactuation:
        _co_fig_cfg = ((datajson.get("Params", {}).get("coactuation", {}) or {})
                       .get("coactuation_fig", {}) or {})
        coactuation_fig_groups = _co_fig_cfg.get("groups") or {}
        if not coactuation_fig_groups:
            coactuation_fig_groups = _derive_two_groups(group_pairs)
            if coactuation_fig_groups:
                datajson.setdefault("Params", {}).setdefault(
                    "coactuation", {}).setdefault(
                    "coactuation_fig", {})["groups"] = \
                    coactuation_fig_groups
                logger.info(
                    "Fiberseq: Params.coactuation.coactuation_fig."
                    "groups auto-derived from the meta design columns "
                    f"(control first, experimental second): "
                    f"{coactuation_fig_groups!r}")
        if not coactuation_fig_groups:
            logger.warning(
                "Fiberseq: coactuation comparison figures skipped — "
                "Params.coactuation.coactuation_fig.groups is not "
                "configured and the meta design yields no single contrast to "
                "derive from (per-sample coactuation outputs are unaffected; "
                "set groups={label: [samples]} or add ctr_/exp_ design columns "
                "to the meta to enable).")
        elif len(coactuation_fig_groups) != 2 \
                or not all(coactuation_fig_groups.values()):
            raise ValueError(
                "Fiberseq: Params.coactuation.coactuation_fig.groups "
                "must define exactly 2 non-empty groups (label -> [samples]); "
                f"got: {coactuation_fig_groups!r}.")
    if enable_coactuation and coactuation_fig_groups:
        _co_fig_fmts = ((datajson.get("Params", {}).get("coactuation", {}) or {})
                        .get("coactuation_fig", {}).get("formats")
                        or ["png"])
        if isinstance(_co_fig_fmts, str):
            _co_fig_fmts = [_co_fig_fmts]
        _co_fig_dir = f"{outdir}/fiberseq_analysis/coactuation/figures"
        outfiles += _figs(f"{_co_fig_dir}/fig1_coactuation_structure",
                          _co_fig_fmts)
        outfiles += _figs(f"{_co_fig_dir}/fig2_coactuation_map",
                          _co_fig_fmts)
        outfiles.append(f"{_co_fig_dir}/fig1c_nesting_counts.tsv")
        outfiles.append(f"{_co_fig_dir}/README.md")

    if len(genome_versions) != 1:
        raise ValueError(f"meta don't support multiple organsim temporarily, please check your meta file, found: {genome_versions}")
    genome_version = next(iter(genome_versions))
    order_genome_version = datajson["genome"]["default"]
    if genome_version == "UNKNOWN":
        logger.warning(
            f"meta organism column is UNKNOWN; using genome.default from config.json "
            f"({order_genome_version}) for Params.sv.exp_specific instead of the literal UNKNOWN."
        )
        genome_version = order_genome_version
    if genome_version != order_genome_version:
        logger.warning(
            f"user defined genome versions in meta file ({genome_version}) do not match the genome version defined in config.json ({order_genome_version}) it may come from default value or command-line arguments. "
            f"Using the genome version from meta file ({genome_version}) for downstream analysis."
        )
    sv_params = datajson.get("Params", {}).get("sv", {})
    _validate_te_lib(datajson, "Fiberseq")
    _fill_mei_rm_species(datajson, "Fiberseq")
    _fill_telomere_species(datajson, "Fiberseq")
    _fill_telomere_n_chrom_arms(datajson, "Fiberseq")
    _fill_expected_chrom_ends(datajson, "Fiberseq")
    _fill_repeatmasker_species(datajson, "Fiberseq")
    comparisons = {f"{gp.ctr_group_name}_vs_{gp.exp_group_name}": {
        "control_group_name": gp.ctr_group_name,
        "experimental_group_name": gp.exp_group_name,
        "control_samples": gp.ctr_sample_ids,
        "experimental_samples": gp.exp_sample_ids,
    } for gp in group_pairs}
    if enable_sv and not comparisons:
        logger.warning(
            "Fiberseq: Params.sv.enabled=true but no SV comparisons are defined; "
            "declare comparisons in the design JSON (--design) or the meta design column. "
            "Skipping SV comparison outputs."
        )
    if enable_sv and comparisons:
        sv_outdir = f"{outdir}/variation/germline_sv_analysis"
        _vep_outdir_sv = f"{sv_outdir}/vep"
        if genome_version != order_genome_version:
            logger.warning(
                f"Fiberseq: meta organism '{genome_version}' differs from "
                f"config genome.default '{order_genome_version}'; vep "
                f"annotation follows genome.default (the reference used by "
                f"the subworkflow fasta/gtf) to keep annotation aligned")
        _vep_ok = _fill_vep_params(datajson, "Fiberseq", order_genome_version,
                                   default_ref.get("custom_gtf"),
                                   default_ref.get("custom_fasta"))
        if _vep_ok:
            _vep_params = datajson.setdefault("Params", {}).setdefault("vep", {})
            _vep_units = dict(_vep_params.get("unit_vcf_dict") or {})
            for name in comparisons:
                _vep_units[name] = f"{sv_outdir}/{name}/{name}_only.vcf"
            _vep_params["unit_vcf_dict"] = _vep_units
        else:
            logger.warning(
                f"Fiberseq: VEP resources unavailable for genome "
                f"'{order_genome_version}'; skipping VEP annotation (vep.tab) "
                f"and VEP-dependent outputs (sv_go_kegg, sv_oncoprint)")
        sv_genes = (datajson.get("Params", {}).get("sv", {})
                    .get("sv_gene_model", {}).get("genes") or [])
        sv_oncoprint = sv_params.get("oncoprint") or {}
        known_samples = set(samples_info_dict)
        for name, c in comparisons.items():
            for key in ("control_samples", "experimental_samples"):
                unknown = [s for s in (c.get(key) or []) if s not in known_samples]
                if unknown:
                    logger.warning(
                        f"Fiberseq: design comparison '{name}'.{key} lists "
                        f"samples not in the meta: {unknown}"
                    )
            base = f"{sv_outdir}/{name}"
            outfiles.append(f"{base}/{name}_merged.vcf")
            outfiles.append(f"{base}/{name}_only.vcf")
            if _vep_ok:
                outfiles.append(f"{_vep_outdir_sv}/{name}/{name}.vep.tab")
            outfiles.append(f"{base}/repeatmasker/repeatmasker.done")
            outfiles.append(f"{base}/statistics/statistics.done")
            outfiles.append(f"{base}/circos/circos.done")
            if (datajson.get("Params", {}).get("sv", {}).get("mei", {}) or {}).get("enabled", True):
                outfiles.append(f"{base}/mei/mei.done")
            sv_tra_bp_motif = sv_params.get("tra_bp_motif", {}) or {}
            if sv_tra_bp_motif.get("enabled", True):
                outfiles.append(f"{base}/tra_te/tra_te.done")
                outfiles.append(f"{base}/tra_te/tra_event_checkpoint.tsv")
                outfiles.append(f"{base}/tra_te/bp_motif/bp_motif.done")
                outfiles.append(f"{base}/tra_te/bp_motif/verify_te_strata.tsv")
                if (sv_tra_bp_motif.get("homer", {}) or {}).get("enabled", True):
                    outfiles.append(f"{base}/tra_te/bp_motif/homer/homer.done")
            if sv_genes:
                outfiles.append(f"{base}/gene_model/gene_model.done")
        svgokegg_params = datajson.get("Params", {}).get("function", {}).get("sv_go_kegg", {}) or {}
        if svgokegg_params.get("enabled"):
            if not _vep_ok:
                logger.warning(
                    "Fiberseq: Params.function.sv_go_kegg skipped - VEP "
                    "resources unavailable")
            else:
                svgokegg_species = resolve_genome(genome_version,"alias")
                if svgokegg_species not in ("human", "mouse", "macaque"):
                    raise ValueError(
                        "Fiberseq: Params.function.sv_go_kegg.enabled=true requires "
                        "Params.function.sv_go_kegg.species to be one of "
                        f"human/mouse/macaque (got: {svgokegg_species!r})."
                    )
                datajson["Params"]["function"]["sv_go_kegg"]["species"] = svgokegg_species
                for name in comparisons:
                    outfiles.append(f"{sv_outdir}/{name}/sv_go_kegg/sv_go_kegg.done")
        outfiles.append(f"{sv_outdir}/sv_diff_analysis/sv_diff_analysis.done")
        if sv_oncoprint.get("cosmic_file"):
            if _vep_ok:
                outfiles.append(f"{sv_outdir}/sv_oncoprint/oncoprint_matrix.csv")
            else:
                logger.warning(
                    "Fiberseq: Params.sv.oncoprint skipped - VEP resources "
                    "unavailable")

    if enable_quant or enable_diff:
        for metric in ("percent_accessible", "nuc_occupancy", "m6a_per_fiber", "fire_frac"):
            outfiles.append(f"{outdir}/fiberseq_analysis/quant/matrix/{metric}_matrix.tsv")

    enable_mods = _enabled(datajson, "fiberseq_mods")
    if enable_mods:
        mods_params = (datajson.setdefault("Params", {}).get("fiberseq_mods")
                       or datajson["Params"].setdefault("fiberseq_mods", {}))
        mod_type = ((datajson.get("Params", {}).get("fiberseq_mods", {})
                     .get("mods_longtable", {}) or {})
                    .get("mod_type") or "m6a")
        _ra = ((datajson.get("Params", {}).get("fiberseq_mods", {})
                .get("mods_longtable", {}) or {})
               .get("region_axis") or {})
        if not isinstance(_ra, dict):
            raise ValueError(
                "Params.fiberseq_mods.<rule>.region_axis must be a discriminant "
                'object {default, options} (genome-shaped); flat strings '
                "are not accepted")
        region_axis = _ra.get("default") or "fire_peaks"
        axis_opts = (_ra.get("options", {}) or {}).get(region_axis) or {}
        if region_axis not in (_ra.get("options") or {}):
            raise ValueError(
                f"Params.fiberseq_mods.<rule>.region_axis.default must name a key "
                f"of its options (got {region_axis!r}, "
                f"options={sorted(_ra.get('options') or {})})")
        metric = axis_opts.get("metric", f"{mod_type}_per_fiber")
        if region_axis == "te":
            sigtest_params = datajson["Params"].setdefault("sigtest", {})
            te_levels = ([lv for lv in sigtest_params.get("te_levels", ["subfamily", "family"])
                          if lv in ("subfamily", "family")])
            if not te_levels:
                raise ValueError(
                    "Params.sigtest.te_levels must name at least one of "
                    "subfamily/family."
                )
            long_name = f"te_{mod_type}_long.tsv"
        else:
            te_levels = []
            long_name = f"{metric}_long.tsv"
        if not group_pairs:
            raise ValueError(
                "Params.fiberseq_mods.enabled=true needs the meta "
                "design/group columns filled (they drive group_pairs)."
            )
        mods_contrasts = _contrasts_from_group_pairs(group_pairs)
        contrast_names = sorted(
            f"{c}.{lv}" if lv else c
            for c in mods_contrasts
            for lv in (te_levels or [None])
        )
        mods_params["contrasts"] = contrast_names
        _group_samples = {
            g: samples for ctr in mods_contrasts.values() for g, samples in ctr.items()
        }
        _groups_by_contrast = {
            f"{c}.{lv}" if lv else c: sorted(groups)
            for c, groups in mods_contrasts.items()
            for lv in (te_levels or [None])
        }
        for _mr in ("mods_longtable", "mods_top_loci"):
            mods_params.setdefault(_mr, {})["group_samples"] = _group_samples
        mods_params.setdefault("mods_top_loci", {})["groups_by_contrast"] = _groups_by_contrast
        mods_base = f"{outdir}/fiberseq_analysis/mods"
        sigtest_params = datajson["Params"].setdefault("sigtest", {})
        sigtest_params["sigtest_table"] = f"{mods_base}/{long_name}"
        sigtest_params["contrasts"] = contrast_names
        sigtest_params["groups_by_contrast"] = {
            f"{c}.{lv}" if lv else c: sorted(groups)
            for c, groups in mods_contrasts.items()
            for lv in (te_levels or [None])
        }
        if te_levels:
            sigtest_params["feature_col_by_contrast"] = {
                f"{c}.{lv}": lv for c in mods_contrasts for lv in te_levels
            }
        _st_plot = (sigtest_params.get("plot", {}) or {})
        _plot_fmts = _st_plot.get("formats")
        if _plot_fmts is None:
            _plot_fmts = ["png"]
        if isinstance(_plot_fmts, str):
            _plot_fmts = [_plot_fmts]
        outfiles.append(f"{mods_base}/{long_name}")
        for contrast in contrast_names:
            sig_base = f"{outdir}/fiberseq_analysis/sigtest/{contrast}"
            outfiles.append(f"{sig_base}/significance_test.tsv")
            for fmt in _plot_fmts:
                pass
            if _plot_fmts:
                outfiles.append(f"{sig_base}/significance_bars.done")
            outfiles.append(f"{sig_base}/significant_objects.tsv")
            if region_axis != "te":
                outfiles.append(f"{sig_base}/significant_objects.bed")
            outfiles.append(f"{sig_base}/nonsignificant_objects.tsv")
            if region_axis == "te":
                outfiles.append(f"{sig_base}/top_loci.tsv")
                outfiles.append(f"{sig_base}/top_loci.bed")

    if enable_diff:
        if not group_pairs:
            raise ValueError(
                "Params.diff.enabled=true needs the meta "
                "design/group columns filled (they drive group_pairs)."
            )
        contrast_groups = _contrasts_from_group_pairs(group_pairs)
        datajson["Params"].setdefault("diff", {}).setdefault(
            "diff_run", {})["group_spec"] = ",".join(
            f"{c}:" + "|".join(f"{g}:{'+'.join(ss)}" for g, ss in gs.items())
            for c, gs in contrast_groups.items()
        )
        for contrast, groups in sorted(contrast_groups.items()):
            base = f"{outdir}/fiberseq_analysis/diff/{contrast}"
            outfiles.append(f"{base}/diff_{contrast}.tsv")
            _diff_fmts = (datajson.get("Params", {}).get("diff", {})
                          .get("diff_run", {}).get("formats") or ["pdf"])
            if isinstance(_diff_fmts, str):
                _diff_fmts = [_diff_fmts]
            outfiles += _figs(f"{base}/volcano_{contrast}", _diff_fmts)
            outfiles.append(f"{base}/class_summary_{contrast}.tsv")
            outfiles.append(f"{base}/TEcount/{contrast}.TEcount_Gene.name.tsv")


        if enable_function:
            for contrast in sorted(contrast_groups):
                base = f"{outdir}/function/{contrast}"
                _fn_go_fmts = (datajson.get("Params", {}).get("function", {})
                               .get("function_go_kegg", {}).get("formats") or ["png"])
                if isinstance(_fn_go_fmts, str):
                    _fn_go_fmts = [_fn_go_fmts]
                outfiles += _figs(f"{base}/go_back_to_back", _fn_go_fmts)
                outfiles += _figs(f"{base}/kegg_back_to_back", _fn_go_fmts)
                outfiles.append(f"{base}/go_up.csv")
                outfiles.append(f"{base}/go_down.csv")
                outfiles.append(f"{base}/kegg_up.csv")
                outfiles.append(f"{base}/kegg_down.csv")
                outfiles.append(f"{base}/up_genes.txt")
                outfiles.append(f"{base}/down_genes.txt")
            if ((datajson.get("Params", {}).get("function", {})
                 .get("function_gsea", {}) or {}).get("gmt")
                    and default_ref.get("geneIDAnno")):
                for contrast in sorted(contrast_groups):
                    base = f"{outdir}/function/{contrast}/GSEA"
                    _fn_gsea_fmts = (datajson.get("Params", {}).get("function", {})
                                     .get("function_gsea", {}).get("formats") or ["jpeg"])
                    if isinstance(_fn_gsea_fmts, str):
                        _fn_gsea_fmts = [_fn_gsea_fmts]
                    outfiles += _figs(f"{base}/TEcount_Gene_GSEA", _fn_gsea_fmts)
                    outfiles.append(f"{base}/TEcount_Gene_GSEA.csv")

    if enable_lsdc:
        prefix = ((datajson.get("Params", {}).get("ldsc", {})
                   .get("ldsc_annot", {}) or {}).get("annot_prefix") or "peaks")
        outfiles.append(f"{outdir}/ldsc/annot/{prefix}.annot_manifest.tsv")
        for trait in sorted((datajson.get("Params", {}).get("ldsc", {}).get("gwas") or {}).keys()):
            outfiles.append(f"{outdir}/ldsc/{trait}/{trait}.sumstats.gz")
            outfiles.append(f"{outdir}/ldsc/{trait}/{trait}.cts.results")

    datajson["sample_params"]["samples"] = samples
    datajson["sample_params"]["raw_files"] = raw_files
    outfiles += _register_regionplot(datajson, samples_info_dict, samples, outdir, "Fiberseq")
    outfiles += _register_fiberbrowser(datajson, samples_info_dict, samples, outdir, "Fiberseq")
    outfiles += _register_fibercluster(datajson, outdir, "Fiberseq")
    outfiles += _register_provirus(datajson, outdir, "Fiberseq")
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    instance_json = os.path.join(outdir, "raw.json")
    with open(instance_json, 'w', encoding='utf-8') as wf:
        json.dump(datajson, wf, indent=2, ensure_ascii=False)
    return instance_json

def runLRtranscriptome(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ) -> str:
    """Prepare input JSON for LRtranscriptome (Long-Read Transcriptome) workflow.

    Long-read full-length transcriptome analysis pipeline:
    1. minimap2 alignment (PacBio HiFi / ONT)
    2. StringTie assembly (long-read mode, -L)
    3. StringTie merge (merge transcripts across samples)
    4. StringTie quantification (-e -B -L, re-estimate with merged GTF)
    5. IsoQuant isoform discovery and quantification (reference-based gene/transcript
       counts + TPM, novel transcript models, exon/splice-junction/intron-retention
       counts, polyA prediction; Params.isoquant.enabled gates the step)
    6. SQANTI3 QC/classification of the IsoQuant transcript models (FSM/ISM/NIC/NNC
       categories + junction/QC tables; Params.sqanti3.enabled gates the step,
       input overridable via Params.sqanti3.transcripts_gtf)

    Supports both PacBio (map-hifi) and ONT (map-ont) sequencing data.
    """
    datajson["ROOT_DIR"] = os.path.dirname(__file__)
    wf = datajson.setdefault("Params", {}).setdefault("workflow", {})
    wf["indir"] = indir
    wf["outdir"] = outdir
    logdir = os.path.join(outdir, "log")
    os.makedirs(logdir, exist_ok=True)
    wf["logdir"] = logdir
    tmp_dir = datajson.get("tmp_dir") or os.path.join(outdir, "tmp")
    if not datajson.get("tmp_dir"):
        os.makedirs(tmp_dir, exist_ok=True)
    datajson["tmp_dir"] = tmp_dir

    outfiles = []
    samples = []
    skip_quant = datajson.get("Params", {}).get("skip_quant", False)

    for sample_id, sample_info in samples_info_dict.items():
        samples.append(sample_id)
        outfiles.append(f"{outdir}/alignment/{sample_id}/{sample_id}.sorted.bam")
        outfiles.append(f"{outdir}/alignment/{sample_id}/{sample_id}.sorted.bam.bai")
        outfiles.append(f"{outdir}/stringtie/raw/{sample_id}/{sample_id}.gtf")

    outfiles.append(f"{outdir}/stringtie/stringtie_merged.gtf")

    if not skip_quant:
        for sample_id in samples:
            outfiles.append(f"{outdir}/quantification/{sample_id}/{sample_id}.gene_abund.tab")
            outfiles.append(f"{outdir}/quantification/{sample_id}/{sample_id}.quant.gtf")

    if _enabled(datajson, "isoquant"):
        iso_prefix = (datajson.get("Params", {}).get("isoquant") or {}).get("prefix") or "isoquant"
        iso_sub = f"{outdir}/isoquant/{iso_prefix}"
        outfiles.append(f"{iso_sub}/{iso_prefix}.transcript_models.gtf")
        outfiles.append(f"{iso_sub}/{iso_prefix}.extended_annotation.gtf")
        outfiles.append(f"{iso_sub}/{iso_prefix}.gene_grouped_file_name_counts.tsv")
        outfiles.append(f"{iso_sub}/{iso_prefix}.transcript_grouped_file_name_counts.tsv")
        outfiles.append(f"{iso_sub}/{iso_prefix}.gene_grouped_file_name_tpm.tsv")
        outfiles.append(f"{iso_sub}/{iso_prefix}.transcript_grouped_file_name_tpm.tsv")
        outfiles.append(f"{iso_sub}/{iso_prefix}.summary_stats.json")

    if _enabled(datajson, "sqanti3"):
        sq3_prefix = (datajson.get("Params", {}).get("sqanti3") or {}).get("prefix") or "sqanti3"
        sq3_sub = f"{outdir}/sqanti3"
        outfiles.append(f"{sq3_sub}/{sq3_prefix}_classification.txt")
        outfiles.append(f"{sq3_sub}/{sq3_prefix}_corrected.gtf")
        outfiles.append(f"{sq3_sub}/{sq3_prefix}_corrected.fasta")
        outfiles.append(f"{sq3_sub}/{sq3_prefix}_junctions.txt")

    datajson["sample_params"]["samples"] = samples
    outfiles.append(f"{outdir}/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/QC/qc_summary/qc_summary.html")
    datajson["outfiles"] = outfiles
    return _write_raw_json(datajson, outdir)


def runDR(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        designPairs: List[DesignPair],
        group_pairs: List[CompareGroupPair],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ) -> str:
    """Prepare input JSON for the DR workflow (DNA x RNA joint evidence).

    End-to-end pipeline (subworkflow/DR.smk):
    0. DNA chain (data_type=DNA rows) from raw fastq (dna_indir) mirroring the
       full Mutation.smk analysis set: fastqc -> cutadapt -> bwa-mem2 -> samtools
       -> gatk_prepare markdup -> targets -> Mutect2+Filter -> msi ->
       gatk_germline -> somatic spectrum/signature -> fragment_size ->
       Manta (germline + somatic SV) -> CNVkit -> burden -> sexcheck ->
       qc_summary. Outputs under {outdir}/DNA/.
       Assay-aware via the meta assay column (WGS / Exome / Panel): it drives
       CNVkit --seq-method and the exome capture targets BED; nothing is
       WES-specific by default.
    1. RNA chain (data_type=RNA rows) from raw fastq (indir), replicating the
       full RNAseq.smk analysis set: trimmer -> TE quantification (TEtranscripts)
       -> featureCounts -> DESeq2 -> function (GO/KEGG/GSEA/GSVA) ->
       StringTie -> fusion (RmrRNA/bowtie2/STAR-chimera/arriba) -> RNA SNP
       (star -> XenofilteR -> markdup -> gatk_RNAseq) ->
       sexcheck -> qc_summary. Outputs under {outdir}/RNA/.
       The final report is the DR-own module (modules/DR_report): one
       PPTX + XLSX pair under {outdir}/ covering both chains plus the
       DR-unique analyses (burden / DRclass / TransEffect), gated by
       Params.report.enabled.
    2. DRclass module: anchors -> bcftools pileup -> state-machine
       classification -> per-sample tables + summary ({outdir}/DRclass/).

    Meta conventions:
      - Chain routing is by the meta data_type column (required on every row,
        case-insensitive): DNA rows run chain 0, RNA rows run chain 1.
        MetaUtil stages each row's fastq with <ID>_{1,2}.fq.gz naming into
        {outdir}/DNA/common/1_raw_data/ or {outdir}/RNA/common/1_raw_data/.
      - design (meta design column shorthand or --design JSON): DNA entries
        are matched normal/tumor somatic pairs (control = normal). Design pairs are never used for chain
        routing; mixed DNA-RNA pairs are ignored with a warning (DRclass
        evidence pairing is expressed by group or Params.workflow.dr_pairs
        instead).
      - RNA differential expression contrasts: RNA-only design group pairs.
      - DRclass evidence pairing: a DNA sample and a RNA sample with the SAME
        sample name (different data_type) are the two assays of one biological
        sample and form one DRclass pairing; hand-filled Params.workflow
        .dr_pairs ({dna_name: rna_name}) overrides. Entries need a somatic VCF,
        so only somatic tumors of the DNA design pairs get classified.
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files, workflow="DR")
    _fill_organism_samples(datajson, samples_info_dict)
    _resolve_genome_ref(datajson, samples_info_dict, "DR")

    dna_samples: List[str] = []
    rna_samples: List[str] = []
    for sample_id, info in samples_info_dict.items():
        dt = (getattr(info, "data_type", None) or "").strip().upper()
        if dt == "DNA":
            dna_samples.append(sample_id)
        elif dt == "RNA":
            rna_samples.append(sample_id)
        else:
            raise ValueError(
                f"DR: sample {sample_id} has data_type={getattr(info, 'data_type', None)!r}; "
                "every DR meta row must carry data_type=DNA or data_type=RNA "
                "(case-insensitive) — it is the only chain routing axis")
    if not dna_samples or not rna_samples:
        raise ValueError(
            f"DR: meta must contain both data_type=DNA rows (got {len(dna_samples)}) "
            f"and data_type=RNA rows (got {len(rna_samples)})")

    # samples_dict keys are unique sample keys; modules/paths use the real
    # sample name (display). The same display name under two data_types is one
    # biological sample assayed twice — the DRclass pairing key.
    def _disp(key: str) -> str:
        return samples_info_dict[key].sample_id
    dna_info = {_disp(k): samples_info_dict[k] for k in dna_samples}
    rna_info_by_name = {_disp(k): samples_info_dict[k] for k in rna_samples}

    outfiles = []
    dna_paired_samples: List[str] = []
    dna_single_samples: List[str] = []
    genome_paired_samples = {}
    genome_single_samples = {}
    paired_design = []
    pair_strains = {}
    drclass_samples = {}
    strain_vcfs = datajson.get("sample_params", {}).get("drclass_strain_vcfs", {})

    dna_set, rna_set = set(dna_samples), set(rna_samples)
    dna_design_pairs = []
    for designPair in designPairs:
        ctr_id, exp_id = designPair.ctr_sample_id, designPair.exp_sample_id
        if ctr_id in dna_set and exp_id in dna_set:
            dna_design_pairs.append(designPair)
        elif ctr_id in rna_set and exp_id in rna_set:
            continue
        else:
            logger.warning(
                f"DR: ignoring mixed DNA/RNA design pair {ctr_id} vs {exp_id}; "
                "design pairs never route chains (data_type does) and DRclass "
                "evidence pairing comes from group or sample_params.dr_pairs")
    for designPair in dna_design_pairs:
        paired_design.append({"control": _disp(designPair.ctr_sample_id),
                              "experimental": _disp(designPair.exp_sample_id)})
        strain = getattr(samples_info_dict.get(designPair.exp_sample_id), "strain", None)
        if strain:
            pair_strains[_disp(designPair.exp_sample_id)] = strain
    if pair_strains:
        logger.info(f"DR: strain-aware germline filtering enabled for pairs: {pair_strains}")

    # --- Raw staging roots (MetaUtil data_type routing) ---
    # Derived from where the fastq were actually linked: MetaUtil is the
    # single authority on the staging layout. Falls back to the shared root
    # when nothing was staged (the per-sample verification below reports).
    def _raw_staging_root(sample_ids: List[str]) -> str:
        for sid in sample_ids:
            info = samples_info_dict.get(sid)
            if info and info.fastq_1:
                return os.path.dirname(os.path.dirname(info.fastq_1))
        return os.path.join(outdir, "common", "1_raw_data")

    dna_raw_staging = _raw_staging_root(dna_samples)
    rna_raw_staging = _raw_staging_root(rna_samples)
    datajson["Params"]["workflow"]["indir"] = rna_raw_staging
    datajson["Params"]["workflow"]["dna_indir"] = dna_raw_staging

    for key in dna_samples:
        dna_id = _disp(key)
        info = samples_info_dict[key]
        if info.layout == "PE":
            dna_paired_samples.append(dna_id)
        elif info.layout == "SE":
            dna_single_samples.append(dna_id)
        else:
            raise ValueError(f"DR: unknown layout for DNA sample {dna_id}: {info.layout}")
        staged = [info.fastq_1] + ([info.fastq_2] if info.layout == "PE" else [])
        if not all(p and os.path.exists(p) for p in staged):
            raise ValueError(f"DR: DNA fastq not staged for {dna_id} under {dna_raw_staging} "
                             f"(expected {staged}; meta must carry fastq_1/fastq_2 for DNA rows)")

    for key in rna_samples:
        rna_id = _disp(key)
        rna_info = samples_info_dict[key]
        organism = rna_info.organism
        if rna_info.layout == "PE":
            genome_paired_samples.setdefault(organism, []).append(rna_id)
        elif rna_info.layout == "SE":
            genome_single_samples.setdefault(organism, []).append(rna_id)
        else:
            raise ValueError(f"DR: unknown layout for RNA sample {rna_id}: {rna_info.layout}")

    enable_te = _enabled(datajson, "TEtranscripts")
    enable_fusion = _enabled(datajson, "arriba")
    enable_deseq2 = _enabled(datajson, "DESeq2")
    enable_TEcount = _enabled(datajson, "TEcount")
    enable_TElocal = _enabled(datajson, "TElocal")
    enable_report = _enabled(datajson, "report")
    enable_StringTie = _enabled(datajson, "StringTie")

    rna_group_pairs = {}
    for gp in group_pairs:
        if set(gp.ctr_sample_ids) <= rna_set and set(gp.exp_sample_ids) <= rna_set:
            rna_group_pairs.setdefault(gp.organism, {})[f"{gp.ctr_group_name}_vs_{gp.exp_group_name}"] = {
                "control_group_name": gp.ctr_group_name,
                "experimental_group_name": gp.exp_group_name,
                "control_samples": [_disp(k) for k in gp.ctr_sample_ids],
                "experimental_samples": [_disp(k) for k in gp.exp_sample_ids],
            }
    if not rna_group_pairs:
        logger.info("DR: no RNA DE contrasts (declare RNA-row comparisons in the "
                    "design JSON (--design)); DE/function pair outputs skipped")

    _sample_groups = {}
    for sid in rna_samples:
        _g = (samples_info_dict[sid].group or "").strip()
        if _g:
            _sample_groups.setdefault(_g, []).append(_disp(sid))
    datajson["sample_params"]["sample_groups"] = _sample_groups

    _sample_contamination = {}
    for sid in rna_samples:
        _info = samples_info_dict[sid]
        _sample_contamination[_disp(sid)] = {
            "host": _info.organism,
            "contaminant": _info.contaminated_organism or _info.organism,
        }
    datajson["Params"].setdefault("XenofilteR", {})["sample_contamination"] = _sample_contamination

    for _org, _pairs in rna_group_pairs.items():
        for _pair_name in _pairs:
            if enable_deseq2 and enable_TEcount:
                outfiles.append(f"{outdir}/RNA/diff_expression/{_org}/{_pair_name}/TEcount/DESeq2.done")
            if enable_deseq2 and enable_TElocal:
                _te_dir = f"{outdir}/RNA/diff_expression/{_org}/{_pair_name}/TElocal"
                outfiles.append(f"{_te_dir}/DESeq2.done")
                _m_fmts = (datajson.get("Params", {}).get("DESeq2", {})
                           .get("DESeq2_TElocal_manhattan", {}).get("formats") or ["png"])
                if isinstance(_m_fmts, str):
                    _m_fmts = [_m_fmts]
                outfiles += _figs(f"{_te_dir}/manhattan/{_pair_name}.manhattan", _m_fmts)
                for _te_fig_rule, _te_fig_dir in (("DESeq2_TElocal_locus_boxplot", "locus_box"),
                                                  ("DESeq2_TElocal_subfamily_bar", "subfamily_bar")):
                    _fam = (datajson.get("Params", {}).get("DESeq2", {}).get(_te_fig_rule, {}) or {}).get("families", {}) or {}
                    if _fam.get(_org, {}).get(_pair_name):
                        _f_fmts = (datajson.get("Params", {}).get("DESeq2", {}).get(_te_fig_rule, {}).get("formats") or ["png"])
                        if isinstance(_f_fmts, str):
                            _f_fmts = [_f_fmts]
                        outfiles += _figs(f"{_te_dir}/{_te_fig_dir}/{_pair_name}.{_te_fig_dir}", _f_fmts)
            if (datajson.get("Params", {}).get("function", {}).get(_org, {}) or {}).get("enabled", False):
                _pair_dir = f"{outdir}/RNA/function/{_org}/{_pair_name}"
                _go_fmts = (datajson.get("Params", {}).get("function", {}).get(_org, {})
                            .get("function_go_kegg", {}).get("formats") or ["png"])
                if isinstance(_go_fmts, str):
                    _go_fmts = [_go_fmts]
                outfiles += _figs(f"{_pair_dir}/go_back_to_back", _go_fmts)
                outfiles += _figs(f"{_pair_dir}/kegg_back_to_back", _go_fmts)
                _gsea_fmts = (datajson.get("Params", {}).get("function", {}).get(_org, {})
                              .get("function_gsea", {}).get("formats") or ["jpeg"])
                if isinstance(_gsea_fmts, str):
                    _gsea_fmts = [_gsea_fmts]
                outfiles += _figs(f"{_pair_dir}/GSEA/TEcount_Gene_GSEA", _gsea_fmts)
                outfiles.append(f"{_pair_dir}/go_up.csv")
                outfiles.append(f"{_pair_dir}/go_down.csv")
                outfiles.append(f"{_pair_dir}/kegg_up.csv")
                outfiles.append(f"{_pair_dir}/kegg_down.csv")
                outfiles.append(f"{_pair_dir}/up_genes.txt")
                outfiles.append(f"{_pair_dir}/down_genes.txt")
                outfiles.append(f"{_pair_dir}/GSEA/TEcount_Gene_GSEA.csv")

    for key in rna_samples:
        sid = _disp(key)
        _org = samples_info_dict[key].organism
        if enable_StringTie:
            outfiles.append(f"{outdir}/RNA/transcripts/{_org}/raw/{sid}/{sid}_TE_chimeric_transcripts.txt")
        if enable_fusion:
            outfiles.append(f"{outdir}/RNA/fusion/{_org}/{sid}/{sid}_passed_fusions.tsv")

    for _org in dict.fromkeys(samples_info_dict[sid].organism for sid in rna_samples):
        _fn_org = datajson["Params"].setdefault("function", {}).setdefault(_org, {})
        if _fn_org.get("enabled", False):
            if _org in ("Homo sapiens", "human", "GRCh38", "CHM13"):
                _fn_species = "human"
            elif _org in ("Mus musculus", "mouse", "GRCm39"):
                _fn_species = "mouse"
            else:
                raise ValueError(f"function module don't support {_org}, only support human or mouse(Homo sapiens or Mus musculus)")
            for _fn_rule in ("function_go_kegg", "function_gsva"):
                _fn_org.setdefault(_fn_rule, {})["species"] = _fn_species
            outfiles.append(f"{outdir}/RNA/function/{_org}/gsva/gsva_scores.tsv")
            _gsva_fmts = (_fn_org.get("function_gsva", {}).get("formats") or ["png"])
            if isinstance(_gsva_fmts, str):
                _gsva_fmts = [_gsva_fmts]
            outfiles += _figs(f"{outdir}/RNA/function/{_org}/gsva/gsva_heatmap", _gsva_fmts)
        if enable_fusion:
            outfiles.append(f"{outdir}/RNA/fusion/{_org}/arriba_report/arriba_fusion_report.html")
        if enable_StringTie:
            outfiles.append(f"{outdir}/RNA/transcripts/{_org}/stringtie_merged.gtf")
            if rna_group_pairs.get(_org):
                _st_fmts = (datajson.get("Params", {}).get("StringTie", {}).get("formats") or ["png"])
                if isinstance(_st_fmts, str):
                    _st_fmts = [_st_fmts]
                for _st_fig in ("TE_chimeric_group_stacked",
                                "TE_chimeric_te_type_top",
                                "TE_chimeric_te_type_by_group"):
                    outfiles += _figs(f"{outdir}/RNA/transcripts/{_org}/TE_chimeric/{_st_fig}", _st_fmts)
                outfiles.append(f"{outdir}/RNA/transcripts/{_org}/TE_chimeric/TE_chimeric_sample_summary.tsv")
                outfiles.append(f"{outdir}/RNA/transcripts/{_org}/TE_chimeric/TE_chimeric_group_summary.tsv")
                outfiles.append(f"{outdir}/RNA/transcripts/{_org}/TE_chimeric/TE_chimeric_te_type_counts.tsv")
        if enable_te or enable_deseq2:
            outfiles.append(f"{outdir}/RNA/counts/TEtranscripts/{_org}/{_org}_TEcount.tsv")
            outfiles.append(f"{outdir}/RNA/counts/TEtranscripts/{_org}/{_org}_TEcount_name.tsv")
        if enable_TElocal:
            outfiles.append(f"{outdir}/RNA/counts/TEtranscripts/{_org}/{_org}_TElocal.tsv")
            outfiles.append(f"{outdir}/RNA/counts/TEtranscripts/{_org}/{_org}_TElocal_name.tsv")
        outfiles.append(f"{outdir}/RNA/counts/featureCounts/{_org}/{_org}_featureCounts.tsv")

    _rs = datajson.get("Params", {}).get("ReplicationStress", {})
    if (_rs.get("enabled", False) and (enable_te or enable_deseq2) and _sample_groups
            and _rs.get("geneset_mouse") and _rs.get("geneset_human")):
        _rs_fmts = _rs.get("formats") or ["png"]
        if isinstance(_rs_fmts, str):
            _rs_fmts = [_rs_fmts]
        _rs_base = _rs.get("basename") or "replication_stress_overview"
        outfiles += _figs(f"{outdir}/RNA/function/replication_stress/{_rs_base}", _rs_fmts)
        outfiles.append(f"{outdir}/RNA/function/replication_stress/module_scores.tsv")
        outfiles.append(f"{outdir}/RNA/function/replication_stress/robustness.tsv")
        if (_rs.get("heatmap_columns") or "samples") == "groups":
            outfiles.append(f"{outdir}/RNA/function/replication_stress/module_scores_group_mean.tsv")
            outfiles.append(f"{outdir}/RNA/function/replication_stress/module_scores_by_group.tsv")
            outfiles.append(f"{outdir}/RNA/function/replication_stress/te_reads_fraction.tsv")

    _register_telomere_terra_outfiles(outfiles, datajson,
                                      genome_paired_samples, genome_single_samples,
                                      f"{outdir}/RNA")
    outfiles.append(f"{outdir}/RNA/QC/sexcheck/sexcheck.tsv")
    outfiles.append(f"{outdir}/RNA/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/RNA/QC/qc_summary/qc_summary.html")

    _paired_map = {
        rec["experimental"]: rec["control"]
        for rec in paired_design
        if rec.get("experimental") and rec.get("control")
    }
    dr_pairs_cfg = datajson.get("sample_params", {}).get("dr_pairs") or {}
    if dr_pairs_cfg:
        dr_pairs = dict(dr_pairs_cfg)
        for _dna_name, _rna_name in dr_pairs.items():
            if _dna_name not in dna_info or _rna_name not in rna_info_by_name:
                raise ValueError(
                    f"DR: sample_params.dr_pairs entry {_dna_name} -> {_rna_name} must map a "
                    f"data_type=DNA sample name to a data_type=RNA sample name")
        logger.info(f"DR: DRclass evidence pairing taken from sample_params.dr_pairs: {dr_pairs}")
    else:
        dr_pairs = {_n: _n for _n in sorted(dna_info) if _n in rna_info_by_name}
        if dr_pairs:
            logger.info(f"DR: DRclass pairing by same sample name across data_type: {dr_pairs}")
        else:
            logger.info("DR: no DNA/RNA sample-name matches, no DRclass pair (give the two "
                        "assays of one sample the same name, or set sample_params.dr_pairs)")
    _tumors_without_rna = [t for t in sorted(_paired_map) if t not in dr_pairs]
    if _tumors_without_rna:
        logger.warning(f"DR: somatic tumors without same-name RNA evidence, no DRclass "
                       f"entry: {_tumors_without_rna}")

    for tumor_name, rna_name in dr_pairs.items():
        if tumor_name not in _paired_map:
            logger.info(f"DR: {tumor_name} is not a somatic tumor of a DNA design pair "
                        "(no somatic VCF), skipping DRclass entry")
            continue
        rna_info = rna_info_by_name[rna_name]
        organism = rna_info.organism
        control_id = _paired_map[tumor_name]
        somatic_vcf = (f"{outdir}/DNA/variation/somatic_snv_indel/"
                       f"{control_id}_vs_{tumor_name}/{control_id}_vs_{tumor_name}.filtered.vcf.gz")
        germline_vcf = (f"{outdir}/DNA/variation/germline_snv_indel/"
                        f"{tumor_name}/{tumor_name}.raw.vcf.gz")
        rna_vcf = (f"{outdir}/RNA/variation/germline_snv_indel_RNAseq/"
                   f"{organism}/{rna_name}/{rna_name}.filtered.vcf.gz")
        rna_bam = (f"{outdir}/RNA/common/10_markdup_deContaimation_bam/"
                   f"{organism}/{rna_name}/{rna_name}.sorted_markdup.bam")
        drclass_samples[tumor_name] = {
            "somatic_vcf": somatic_vcf,
            "germline_vcf": germline_vcf,
            "rna_vcf": rna_vcf,
            "rna_bam": rna_bam,
            "rna_bam_index": rna_bam.replace(".bam", ".bai"),
            "strain_vcf": strain_vcfs.get(tumor_name) or strain_vcfs.get("*") or [],
            "splice_bed": [],
            "editing_bed": [],
        }
        outfiles += [
            f"{outdir}/DRclass/{tumor_name}/{tumor_name}.dna_anchored.tsv",
            f"{outdir}/DRclass/{tumor_name}/{tumor_name}.rna_anchored.tsv",
        ]
        outfiles += [rna_vcf, rna_bam]

    if dr_pairs and not drclass_samples:
        logger.warning(
            f"DR: all {len(dr_pairs)} sample_params.dr_pairs entries were "
            "skipped (none is a somatic tumor of a DNA design pair), so the "
            "DRclass chain and DRclass_summary.tsv are not registered for "
            "this run")

    _ref_entry = datajson["genome"]["references"][datajson["genome"]["default"]]
    _ASSAY_TO_CNVKIT_METHOD = {
        "wgs": "wgs", "exome": "hybrid", "wes": "hybrid",
        "panel": "amplicon", "amplicon": "amplicon",
    }
    _dna_assays = sorted({
        (getattr(samples_info_dict.get(sid), "assay", "") or "").strip().lower()
        for sid in dna_samples
    } - {""})
    if len(_dna_assays) > 1:
        raise ValueError(
            f"DR: meta assay column holds mixed assay types {_dna_assays}; "
            "CNVkit needs a single sequencing method per run."
        )
    _dna_assay_method = (_ASSAY_TO_CNVKIT_METHOD.get(_dna_assays[0])
                         if _dna_assays else None)
    if _dna_assays and _dna_assay_method is None:
        raise ValueError(
            f"DR: unknown meta assay '{_dna_assays[0]}'; expected one of "
            f"{sorted(_ASSAY_TO_CNVKIT_METHOD)}"
        )
    if _ref_entry.get("targets"):
        _targets = _ref_entry["targets"]
    elif _dna_assay_method == "hybrid":
        _targets = f"{outdir}/DNA/common/5_targets_bed/targets.bed"
        outfiles.append(_targets)
        _ref_entry["targets"] = _targets
    else:
        _targets = None
        _ref_entry["targets"] = None

    sample_somatic_vcf_dict = {}
    sample_group_dict = {}
    for rec in paired_design:
        somatic_file = (f"{outdir}/DNA/variation/somatic_snv_indel/"
                        f"{rec['control']}_vs_{rec['experimental']}/"
                        f"{rec['control']}_vs_{rec['experimental']}.filtered.vcf.gz")
        sample_somatic_vcf_dict[rec["experimental"]] = somatic_file
        sample_group_dict[rec["experimental"]] = (
            getattr(dna_info.get(rec["experimental"]), "group", "") or "")
        outfiles.append(somatic_file)
    for key in dna_samples:
        dna_id = _disp(key)
        outfiles.append(f"{outdir}/DNA/variation/germline_snv_indel/"
                        f"{dna_id}/{dna_id}.raw.vcf.gz")
        outfiles.append(f"{outdir}/DNA/variation/germline_snv_indel/"
                        f"{dna_id}/{dna_id}.filtered.vcf.gz")

    for key in dna_samples:
        dna_id = _disp(key)
        outfiles.append(f"{outdir}/DNA/common/3_sorted_bam/{dna_id}/{dna_id}_flagstat.txt")
        if _targets:
            outfiles.append(f"{outdir}/DNA/common/4_markdup_bam/{dna_id}/{dna_id}.hs_metrics.txt")

    if paired_design:
        _spectrum_fmts = (datajson.get("Params", {}).get("somatic_spectrum", {})
                          .get("plot", {}).get("formats") or ["png"])
        if isinstance(_spectrum_fmts, str):
            _spectrum_fmts = [_spectrum_fmts]
        outfiles += _figs(f"{outdir}/DNA/stability/spectrum/somatic_spectrum_stacked_bar",
                          _spectrum_fmts)
        outfiles += _figs(f"{outdir}/DNA/stability/spectrum/somatic_spectrum_heatmap",
                          _spectrum_fmts)
        outfiles.append(f"{outdir}/DNA/stability/spectrum/somatic_spectrum.csv")
        outfiles.append(f"{outdir}/DNA/stability/spectrum/somatic_spectrum_per_sample.csv")
        outfiles.append(f"{outdir}/DNA/stability/spectrum/somatic_spectrum_sample_stats.csv")
        _sig_cfg = datajson["Params"].get("somatic_spectrum", {}).get("signature", {}) or {}
        if _sig_cfg.get("enabled"):
            _sig_mode = str(_sig_cfg.get("mode", "both")).lower()
            _sig_mode = _nmf_sample_guard(
                _sig_cfg, len(sample_somatic_vcf_dict), _sig_mode)
            if _sig_mode in ("refit", "both"):
                _sig_fmts = (datajson.get("Params", {}).get("somatic_spectrum", {})
                             .get("signature", {}).get("formats") or ["png"])
                if isinstance(_sig_fmts, str):
                    _sig_fmts = [_sig_fmts]
                for _f in ("signature_refit_exposures.csv",
                           "signature_refit_exposure_fractions.csv",
                           "signature_refit_family_exposures.csv",
                           "signature_refit_summary.csv"):
                    outfiles.append(f"{outdir}/DNA/stability/spectrum/{_f}")
                for _b in ("signature_refit_exposure_stacked_bar",
                           "signature_refit_exposure_heatmap",
                           "signature_refit_signature_cosine"):
                    outfiles += _figs(f"{outdir}/DNA/stability/spectrum/{_b}",
                                      _sig_fmts)
            if _sig_mode in ("nmf", "both"):
                _sig_fmts = (datajson.get("Params", {}).get("somatic_spectrum", {})
                             .get("signature", {}).get("formats") or ["png"])
                if isinstance(_sig_fmts, str):
                    _sig_fmts = [_sig_fmts]
                for _f in ("signature_nmf_signatures.csv",
                           "signature_nmf_exposures.csv",
                           "signature_nmf_rank_diagnostics.csv",
                           "signature_nmf_cosmic_similarity.csv",
                           "signature_nmf_cosmic_best_match.csv"):
                    outfiles.append(f"{outdir}/DNA/stability/spectrum/{_f}")
                for _b in ("signature_nmf_rank_diagnostics",
                           "signature_nmf_exposures_stacked_bar",
                           "signature_nmf_cosmic_match"):
                    outfiles += _figs(f"{outdir}/DNA/stability/spectrum/{_b}",
                                      _sig_fmts)

    if _enabled(datajson, "fragment_size"):
        outfiles.append(f"{outdir}/DNA/results/fragment_size/fragment/FragmentSize.txt")
        _frag_fmts = (datajson.get("Params", {}).get("fragment_size", {})
                      .get("plotFragmentSize", {}).get("formats") or ["png"])
        if isinstance(_frag_fmts, str):
            _frag_fmts = [_frag_fmts]
        outfiles += _figs(f"{outdir}/DNA/results/fragment_size/fragment/FragmentSize",
                          _frag_fmts)

    _pair_members = ({rec["control"] for rec in paired_design}
                     | {rec["experimental"] for rec in paired_design})
    if _enabled(datajson, "manta"):
        for rec in paired_design:
            outfiles.append(f"{outdir}/DNA/variation/somatic_sv/"
                            f"{rec['control']}_vs_{rec['experimental']}/"
                            f"results/variants/somaticSV.vcf.gz")
        for key in dna_samples:
            dna_id = _disp(key)
            if dna_id in _pair_members:
                logger.info(f"Sample {dna_id} is involved in manta somatic analysis, skipping germline SV workflow for this sample.")
                continue
            outfiles.append(f"{outdir}/DNA/variation/germline_sv/{dna_id}/results/variants/candidateSV.vcf.gz")

    sv_params = datajson.get("Params", {}).get("sv", {})
    enable_sv = _enabled(datajson, "sv")
    _dna_sv_only = set(dna_paired_samples) | set(dna_single_samples)
    _dna_sv_keys = set(dna_samples)
    comparisons_sv = {}
    for gp in (group_pairs or []):
        if not (set(gp.ctr_sample_ids) | set(gp.exp_sample_ids)) <= _dna_sv_keys:
            continue
        ctr_ids = [_disp(x) for x in gp.ctr_sample_ids]
        exp_ids = [_disp(x) for x in gp.exp_sample_ids]
        comparisons_sv[f"{gp.ctr_group_name}_vs_{gp.exp_group_name}"] = {
            "control_group_name": gp.ctr_group_name,
            "experimental_group_name": gp.exp_group_name,
            "control_samples": ctr_ids,
            "experimental_samples": exp_ids,
        }
    if enable_sv and not comparisons_sv:
        logger.warning(
            "DR: Params.sv.enabled=true but no DNA-only comparisons are defined; "
            "skipping DNA SV/TRA comparison outputs."
        )
    if enable_sv and comparisons_sv:
        sv_outdir = f"{outdir}/DNA/variation/germline_sv_analysis"
        _vep_outdir_sv = f"{outdir}/DNA/stability/vep"
        _vep_ok = _fill_vep_params(datajson, "DR",
                                   str(datajson.get("genome", {}).get("default") or ""),
                                   _ref_entry.get("custom_gtf"),
                                   _ref_entry.get("custom_fasta"))
        if _vep_ok:
            _vep_params = datajson.setdefault("Params", {}).setdefault("vep", {})
            _vep_units = dict(_vep_params.get("unit_vcf_dict") or {})
            for name in comparisons_sv:
                _vep_units[name] = f"{sv_outdir}/{name}/{name}_only.vcf"
            _vep_params["unit_vcf_dict"] = _vep_units
        else:
            logger.warning(
                "DR: VEP resources unavailable; skipping VEP annotation "
                "(vep.tab)")
        tra_bp_motif = (sv_params.get("tra_bp_motif", {}) or {})
        for name, c in comparisons_sv.items():
            for key in ("control_samples", "experimental_samples"):
                unknown = [s for s in (c.get(key) or []) if s not in dna_info]
                if unknown:
                    logger.warning(
                        f"DR: design comparison '{name}'.{key} lists "
                        f"samples not in the DNA samples: {unknown}"
                    )
            base = f"{sv_outdir}/{name}"
            outfiles.append(f"{base}/{name}_merged.vcf")
            outfiles.append(f"{base}/{name}_only.vcf")
            if _vep_ok:
                outfiles.append(f"{_vep_outdir_sv}/{name}/{name}.vep.tab")
            outfiles.append(f"{base}/repeatmasker/repeatmasker.done")
            outfiles.append(f"{base}/statistics/statistics.done")
            if tra_bp_motif.get("enabled", True):
                outfiles.append(f"{base}/tra_te/tra_te.done")
                outfiles.append(f"{base}/tra_te/tra_event_checkpoint.tsv")
                outfiles.append(f"{base}/tra_te/bp_motif/bp_motif.done")
                outfiles.append(f"{base}/tra_te/bp_motif/verify_te_strata.tsv")
                if (tra_bp_motif.get("homer", {}) or {}).get("enabled", True):
                    outfiles.append(f"{base}/tra_te/bp_motif/homer/homer.done")

    if _enabled(datajson, "msi") and paired_design:
        for rec in paired_design:
            outfiles.append(
                f"{outdir}/DNA/stability/msi/{rec['experimental']}/"
                f"{rec['experimental']}_msi_pro.tsv")
        outfiles.append(f"{outdir}/DNA/stability/msi/msi_input.txt")
        _msi_fmts = (datajson.get("Params", {}).get("msi", {})
                     .get("msi_plot", {}).get("formats") or ["jpg"])
        if isinstance(_msi_fmts, str):
            _msi_fmts = [_msi_fmts]
        outfiles += _figs(f"{outdir}/DNA/stability/msi/msi_barplot", _msi_fmts)

    if _enabled(datajson, "hrd") and paired_design:
        _hrd_cfg = datajson.setdefault("Params", {}).setdefault("hrd", {})
        if not _hrd_cfg.get("reference"):
            _hrd_genome = str(datajson.get("genome", {}).get("default") or "")
            _hrd_reference = GENOME_HRD_REFERENCE.get(_hrd_genome)
            if not _hrd_reference:
                raise ValueError(
                    f"genome '{_hrd_genome}' has no GENOME_HRD_REFERENCE entry in "
                    "node.py; set Params.hrd.reference (grch38/grch37/mouse) "
                    "explicitly in the config JSON — never guess a reference build"
                )
            _hrd_cfg["reference"] = _hrd_reference
            logger.info(f"hrd reference: {_hrd_reference} (from genome.default={_hrd_genome})")
        for rec in paired_design:
            outfiles.append(
                f"{outdir}/DNA/stability/hrd/{rec['experimental']}/"
                f"{rec['experimental']}.seqz.gz")
            outfiles.append(
                f"{outdir}/DNA/stability/hrd/{rec['experimental']}/"
                f"{rec['experimental']}_hrd.tsv")
        outfiles.append(f"{outdir}/DNA/stability/hrd/hrd_summary.tsv")

    _cnv_cfg = datajson["Params"].setdefault("cnvkit", {})
    if _dna_assays:
        configured = _cnv_cfg.get("method")
        if configured != _dna_assay_method:
            logger.info(
                f"DR: meta assay '{_dna_assays[0]}' -> Params.cnvkit.method "
                f"'{configured}' overridden to '{_dna_assay_method}'"
            )
        _cnv_cfg["method"] = _dna_assay_method
    _cnv_mode = _cnv_cfg.get("mode") or "auto"
    if _cnv_mode == "auto":
        _cnv_mode = "paired" if _paired_map else (
            "pooled" if (datajson["sample_params"].get("control_samples") or []) else "flat"
        )
        _cnv_cfg["mode"] = _cnv_mode
        logger.info(f"DR: cnvkit mode auto -> {_cnv_mode} "
                    f"(design pairs: {len(_paired_map)}, "
                    f"control_samples: {len(datajson['sample_params'].get('control_samples') or [])})")
    if _cnv_mode == "paired" and not _paired_map:
        raise ValueError(
            "DR: Params.cnvkit.mode 'paired' requires matched normal "
            "samples in the meta design; none found. Use mode 'pooled' (with "
            "control_samples) or 'flat'."
        )
    if _cnv_mode == "pooled" and not (datajson["sample_params"].get("control_samples") or []):
        raise ValueError(
            "DR: Params.cnvkit.mode 'pooled' requires "
            "sample_params.control_samples; none found. Use mode 'flat' "
            "or provide a normal panel."
        )
    if _cnv_mode == "paired":
        datajson["sample_params"]["control_samples"] = []
    for _cnv_rule in ("cnvkit_reference", "cnvkit_batch", "cnvkit_paired"):
        _cnv_sub = _cnv_cfg.setdefault(_cnv_rule, {})
        _cnv_sub["mode"] = _cnv_mode
        if _cnv_cfg.get("method"):
            _cnv_sub["method"] = _cnv_cfg["method"]
    if _enabled(datajson, "cnvkit"):
        if _cnv_mode == "paired":
            for sample_id in _paired_map:
                outfiles.append(f"{outdir}/DNA/variation/cnv/{sample_id}/{sample_id}.cnr")
                outfiles.append(f"{outdir}/DNA/variation/cnv/{sample_id}/{sample_id}.cns")
        else:
            for sample_id in [_disp(k) for k in dna_samples]:
                outfiles.append(f"{outdir}/DNA/variation/cnv/{sample_id}/{sample_id}.cnr")
                outfiles.append(f"{outdir}/DNA/variation/cnv/{sample_id}/{sample_id}.cns")
            if _cnv_mode == "pooled":
                outfiles.append(f"{outdir}/DNA/variation/cnv/reference/reference.cnn")

    if _enabled(datajson, "burden"):
        burden_cfg = datajson["Params"].setdefault("burden", {})
        snv_vcf_dict = dict(sample_somatic_vcf_dict)
        sv_vcf_dict = {
            rec["experimental"]:
                f"{outdir}/DNA/variation/somatic_sv/"
                f"{rec['control']}_vs_{rec['experimental']}/"
                f"results/variants/somaticSV.vcf.gz"
            for rec in paired_design
        }
        if _cnv_mode == "paired":
            burden_cnv_samples = list(_paired_map)
        else:
            burden_cnv_samples = [_disp(k) for k in dna_samples]
        cnv_dict = {
            sample_id: f"{outdir}/DNA/variation/cnv/{sample_id}/{sample_id}.cns"
            for sample_id in burden_cnv_samples
        }
        for key, derived in (("sample_snv_vcf_dict", snv_vcf_dict),
                             ("sample_sv_vcf_dict", sv_vcf_dict),
                             ("sample_cnv_dict", cnv_dict)):
            if not burden_cfg.get(key):
                burden_cfg[key] = derived
        _burden_snvi = burden_cfg.setdefault("burden_snv_indel", {})
        _vep_outdir = f"{outdir}/DNA/stability/vep"
        if _burden_snvi.get("annotate", True):
            _dr_genome = str(datajson.get("genome", {}).get("default") or "")
            _vep_ok = _fill_vep_params(datajson, "DR",
                                       _dr_genome,
                                       _ref_entry.get("custom_gtf"),
                                       _ref_entry.get("custom_fasta"))
            if _vep_ok:
                _raw_snv_vcfs = dict(burden_cfg["sample_snv_vcf_dict"])
                _vep_params = datajson.setdefault("Params", {}).setdefault("vep", {})
                _vep_units = dict(_vep_params.get("unit_vcf_dict") or {})
                _vep_units.update(_raw_snv_vcfs)
                _vep_params["unit_vcf_dict"] = _vep_units
                burden_cfg["sample_snv_vcf_dict"] = {
                    sample_id: f"{_vep_outdir}/{sample_id}/{sample_id}.vep.vcf"
                    for sample_id in _raw_snv_vcfs
                }
            else:
                _burden_snvi["annotate"] = False
                logger.warning(
                    f"DR: genome '{_dr_genome}' has no VEP resources; "
                    f"skipping VEP annotation of sample SNV VCFs and running "
                    f"burden without consequence annotation")
        for sample_id in burden_cfg["sample_snv_vcf_dict"]:
            outfiles.append(f"{outdir}/DNA/stability/burden/{sample_id}/{sample_id}.snv_indel_burden.tsv")
        for sample_id in burden_cfg["sample_sv_vcf_dict"]:
            outfiles.append(f"{outdir}/DNA/stability/burden/{sample_id}/{sample_id}.sv_burden.tsv")
        for sample_id in burden_cfg["sample_cnv_dict"]:
            outfiles.append(f"{outdir}/DNA/stability/burden/{sample_id}/{sample_id}.cnv_burden.tsv")
        if (burden_cfg["sample_snv_vcf_dict"] or burden_cfg["sample_sv_vcf_dict"]
                or burden_cfg["sample_cnv_dict"]):
            outfiles.append(f"{outdir}/DNA/stability/burden/burden_summary.tsv")

    datajson["Params"].setdefault("somatic_spectrum", {})["sample_somatic_vcf_dict"] = sample_somatic_vcf_dict
    datajson["Params"]["somatic_spectrum"]["sample_group_dict"] = sample_group_dict

    if _enabled(datajson, "variantmap"):
        _variantmap_burden = datajson["Params"].setdefault("burden", {})
        if _variantmap_burden.get("burden_snv_indel", {}).get("annotate", True):
            variantmap_cfg = datajson["Params"].setdefault("variantmap", {})
            if not variantmap_cfg.get("sample_vep_vcf_dict"):
                variantmap_cfg["sample_vep_vcf_dict"] = {
                    sample_id: f"{outdir}/DNA/stability/vep/{sample_id}/{sample_id}.vep.vcf"
                    for sample_id in (_variantmap_burden.get("sample_snv_vcf_dict") or {})
                }
            if not variantmap_cfg.get("sample_group_dict"):
                variantmap_cfg["sample_group_dict"] = sample_group_dict
            _variantmap_fmts = (variantmap_cfg.get("plot", {}).get("formats")
                                or ["png"])
            if isinstance(_variantmap_fmts, str):
                _variantmap_fmts = [_variantmap_fmts]
            outfiles.append(f"{outdir}/DNA/stability/variantmap/variantmap_te_sample_stats.tsv")
            outfiles.append(f"{outdir}/DNA/stability/variantmap/variantmap_te_family_counts.tsv")
            outfiles.append(f"{outdir}/DNA/stability/variantmap/variantmap_te_distance_bins.tsv")
            outfiles += _figs(f"{outdir}/DNA/stability/variantmap/variantmap_te_distance_hist",
                              _variantmap_fmts)
            outfiles += _figs(f"{outdir}/DNA/stability/variantmap/variantmap_te_family_heatmap",
                              _variantmap_fmts)
            outfiles += _figs(f"{outdir}/DNA/stability/variantmap/variantmap_te_family_bar",
                              _variantmap_fmts)
            outfiles.append(f"{outdir}/DNA/stability/variantmap/variantmap_program_variant.tsv")
            outfiles.append(f"{outdir}/DNA/stability/variantmap/variantmap_program_summary.tsv")
            outfiles += _figs(f"{outdir}/DNA/stability/variantmap/variantmap_program_type_heatmap",
                              _variantmap_fmts)
        else:
            logger.warning(
                "DR: variantmap skipped - burden VEP annotation is disabled "
                "(Params.burden.burden_snv_indel.annotate=false), so the "
                "<sample>.vep.vcf inputs do not exist")

    if _enabled(datajson, "ProteinConsequence"):
        _pc_cfg = datajson["Params"].setdefault("ProteinConsequence", {})
        _pc_burden = datajson["Params"].setdefault("burden", {})
        if (not _enabled(datajson, "variantmap")
                or not _pc_burden.get("burden_snv_indel", {}).get("annotate", True)):
            logger.warning(
                "DR: ProteinConsequence skipped - requires Params.variantmap "
                "and burden VEP annotation (Params.burden.burden_snv_indel.annotate)")
        else:
            if not _pc_cfg.get("sample_vep_vcf_dict"):
                _pc_cfg["sample_vep_vcf_dict"] = {
                    sample_id: f"{outdir}/DNA/stability/vep/{sample_id}/{sample_id}.vep.vcf"
                    for sample_id in (_pc_burden.get("sample_snv_vcf_dict") or {})
                }
            outfiles.append(f"{outdir}/DNA/stability/variantmap/variantmap_program_variant.tsv")
            outfiles.append(f"{outdir}/DNA/stability/ProteinConsequence/variant_consequence_detail.tsv")
            outfiles.append(f"{outdir}/DNA/stability/ProteinConsequence/protein_sequences_wildtype.fasta")
            outfiles.append(f"{outdir}/DNA/stability/ProteinConsequence/protein_sequences_mutant.fasta")
            outfiles.append(f"{outdir}/DNA/stability/ProteinConsequence/readingframe_figures.tsv")
            if _pc_cfg.get("structures_dir"):
                outfiles.append(f"{outdir}/DNA/stability/ProteinConsequence/structure_figures.tsv")

    outfiles.append(f"{outdir}/DNA/QC/sexcheck/sexcheck.tsv")

    outfiles.append(f"{outdir}/DNA/QC/qc_summary/qc_summary.tsv")
    outfiles.append(f"{outdir}/DNA/QC/qc_summary/qc_summary.html")

    if enable_report:
        _dr_report_params = datajson["Params"].setdefault("report", {}).setdefault(
            "generate_report", {})
        if not _dr_report_params.get("genome"):
            _dr_report_params["genome"] = "".join(dict.fromkeys(
                samples_info_dict[s].organism for s in samples_info_dict))
        if not _dr_report_params.get("date"):
            _dr_report_params["date"] = time.strftime("%Y-%m-%d", time.localtime())
        outfiles.append(f"{outdir}/DR_report.pptx")
        outfiles.append(f"{outdir}/DR_report_files.xlsx")
        outfiles.append(f"{outdir}/figures/manifest.tsv")

    if drclass_samples:
        outfiles.append(f"{outdir}/DRclass/DRclass_summary.tsv")

    if _enabled(datajson, "TransEffect") and drclass_samples:
        teffect_cfg = datajson["Params"].setdefault("TransEffect", {})
        if not teffect_cfg.get("sample_group_dict"):
            teffect_cfg["sample_group_dict"] = {
                t: sample_group_dict.get(t, "") or "G" for t in drclass_samples
            }
        _teffect_genome = str(datajson["genome"].get("default") or "")
        if not teffect_cfg.get("counts_matrix") and _teffect_genome:
            teffect_cfg["counts_matrix"] = (
                f"{outdir}/RNA/counts/featureCounts/{_teffect_genome}/"
                f"{_teffect_genome}_featureCounts.tsv")
        if not teffect_cfg.get("gmt"):
            teffect_cfg["gmt"] = (
                datajson["Params"].get("function", {}).get(_teffect_genome, {})
                .get("function_gsva", {}).get("gmt"))
        outfiles.append(f"{outdir}/TransEffect/teffect_report.md")
        outfiles.append(f"{outdir}/TransEffect/fig_rna_support_vaf.png")
        outfiles.append(f"{outdir}/TransEffect/fig_variant_gene_delta.png")
        outfiles.append(f"{outdir}/TransEffect/fig_cnv_overview.png")
        if teffect_cfg.get("gmt"):
            outfiles.append(f"{outdir}/TransEffect/fig_program_overlap.png")

    datajson["sample_params"]["dr_pairs"] = dr_pairs
    datajson["sample_params"]["drclass_samples"] = drclass_samples
    datajson["sample_params"]["genome_paired_samples"] = genome_paired_samples
    datajson["sample_params"]["genome_single_samples"] = genome_single_samples
    datajson["sample_params"]["dna_paired_samples"] = dna_paired_samples
    datajson["sample_params"]["dna_single_samples"] = dna_single_samples
    datajson["sample_params"]["paired_design"] = paired_design
    datajson["sample_params"]["pair_strains"] = pair_strains
    datajson["sample_params"]["control_samples"] = datajson["sample_params"].get("control_samples", []) or []
    datajson["outfiles"] = outfiles
    return _write_raw_json(datajson, outdir)

def runPopulation_genomics(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ) -> str:
    """Prepare input JSON for the Population_genomics workflow.

    Population-level variant analysis chain: gatk HaplotypeCaller (per-sample
    gVCF) -> joint genotyping -> bcftools filtering -> plink2 / vcftools /
    admixture / easySFS / PopLDdecay analyses gated by Params.analysis.

    sample_params.sample_bams and sample_params.populations are
    user-supplied maps; empty ones fall back to the meta (per-sample ``bam``
    column for sample_bams, ``group`` column for populations).
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)
    analysis = datajson.get("Params", {}).get("analysis", {}) or {}

    datajson["sample_params"]["samples"] = list(samples_info_dict) or sorted(datajson["sample_params"].get("sample_bams") or {})
    sample_bams = dict(datajson["sample_params"].get("sample_bams") or {})
    for sid, info in samples_info_dict.items():
        bam = getattr(info, "bam", None)
        if bam and not sample_bams.get(sid):
            sample_bams[sid] = bam
    datajson["sample_params"]["sample_bams"] = sample_bams
    missing = [sid for sid in datajson["sample_params"]["samples"] if sid not in sample_bams]
    if missing:
        raise ValueError(
            f"Population_genomics: no BAM for sample(s) {missing}; fill "
            f"sample_params.sample_bams or record the meta 'bam' column"
        )
    populations = datajson["sample_params"].get("populations") or {}
    if not populations:
        by_group: Dict[str, List[str]] = {}
        for sid, info in samples_info_dict.items():
            group = getattr(info, "group", None)
            if group:
                by_group.setdefault(group, []).append(sid)
        populations = by_group
    datajson["sample_params"]["populations"] = populations

    pop_names = sorted(populations)
    pop_pairs = list(combinations(pop_names, 2))
    filtered_vcf = f"{outdir}/variants/filtered/population_snps.vcf.gz"
    plink_prefix = f"{outdir}/analysis/plink/population_snps"
    outfiles = [filtered_vcf, f"{filtered_vcf}.tbi"]
    if analysis.get("pca", True):
        outfiles += [f"{plink_prefix}.eigenvec", f"{plink_prefix}.eigenval"]
    if analysis.get("structure", True):
        outfiles += [f"{outdir}/analysis/structure/admixture.K{int(k)}.Q"
                     for k in analysis.get("admixture_k", [2, 3, 4, 5, 6])]
    if analysis.get("diversity", True):
        for population in pop_names:
            outfiles += [f"{outdir}/analysis/diversity/{population}.windowed.pi",
                         f"{outdir}/analysis/diversity/{population}.Tajima.D"]
    if analysis.get("fst", True):
        outfiles += [f"{outdir}/analysis/fst/{a}_vs_{b}.weir.fst"
                     for a, b in pop_pairs]
    if analysis.get("history", False):
        outfiles.append(f"{outdir}/analysis/history/easySFS.done")
    if analysis.get("ld_decay", False):
        outfiles += [f"{outdir}/analysis/ld_decay/{population}.stat.gz"
                     for population in pop_names]
    if analysis.get("gwas", False):
        outfiles.append(f"{outdir}/analysis/gwas/gwas.done")
    datajson["outfiles"] = outfiles
    return _write_raw_json(datajson, outdir)

def runspatial_transcriptomics(
        datajson: Dict[str, Any],
        samples_info_dict: Dict[str, SampleInfo],
        indir: str,
        outdir: str,
        raw_files: List[str],
    ) -> str:
    """Prepare input JSON for the spatial_transcriptomics workflow.

    Scanpy-based Visium analysis: QC -> clustering -> spatial
    autocorrelation (advanced, gated by
    Params.spatial.spatial_scanpy_advanced.spatial_autocorrelation) over one
    h5ad input (Params.workflow.input_h5ad or Params.workflow.visium_h5).
    """
    root_dir = _init_raw_json(datajson, indir, outdir, raw_files)
    wf = datajson.setdefault("Params", {}).setdefault("workflow", {})
    if not wf.get("input_h5ad") and not wf.get("visium_h5"):
        raise ValueError(
            "spatial_transcriptomics: Params.workflow.input_h5ad or "
            "Params.workflow.visium_h5 is required"
        )
    spatial_cfg = datajson.get("Params", {}).get("spatial", {}) or {}
    advanced_enabled = (spatial_cfg.get("spatial_scanpy_advanced") or {}).get(
        "spatial_autocorrelation", True)

    outfiles = [
        f"{outdir}/spatial/qc/filtered.h5ad",
        f"{outdir}/spatial/qc/qc_metrics.tsv",
        f"{outdir}/spatial/cluster/clustered.h5ad",
        f"{outdir}/spatial/cluster/spatial_markers.tsv",
    ]
    if advanced_enabled:
        outfiles.append(
            f"{outdir}/spatial/advanced/spatial_autocorrelation.h5ad")
    datajson["outfiles"] = outfiles
    return _write_raw_json(datajson, outdir)
