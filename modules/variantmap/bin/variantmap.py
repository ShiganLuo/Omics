#!/usr/bin/env python
"""Somatic variant genome-context mapping: TE-family placement and
stability-program gene consequences.

Two analyses over the SAME canonical somatic callset (FILTER PASS/. +
canonical autosomes + tumor VAF >= --min-vaf, matching the burden
module's high-confidence scope):

  te       Where do canonical somatic SNVs sit relative to transposable
           elements: distance to the nearest TE base, TE-family counts
           of TE-internal SNVs, and the top-family landscape.
           Outputs (one file per requested -f/--format, default png):
             <prefix>_te_sample_stats.tsv    per-sample canonical/TE counts
             <prefix>_te_family_counts.tsv   family x sample TE-internal counts
             <prefix>_te_distance_bins.tsv   distance-bin x sample counts
             <prefix>_te_distance_hist.<fmt> distance distribution per group
             <prefix>_te_family_heatmap.<fmt> top-N families x groups
             <prefix>_te_family_bar.<fmt>    top-N families, colored by class
  program  Which stability-program genes carry canonical somatic SNVs and
           with what VEP consequence (input VCFs must carry CSQ):
             <prefix>_program_variant.tsv    one row per variant x gene
             <prefix>_program_summary.tsv    per-sample hit/type counts
             <prefix>_program_type_heatmap.<fmt> gene x sample type heatmap

Usage:
    python variantmap.py te \\
        --vcf-map vep_vcf_map.tsv --group-map group_map.tsv \\
        --te-bed rmsk_TE.bed -o outdir/variantmap
    python variantmap.py program \\
        --vcf-map vep_vcf_map.tsv --group-map group_map.tsv \\
        --gmt GSI_mouse.gmt -o outdir/variantmap
"""

import argparse
import csv
import gzip
import logging
import math
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, TextIO, Tuple

# setup_logger copied verbatim from src/download/LogUtil.py (module bin
# scripts are self-contained; see modules.md 脚本撰写规范 #0).
def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    Parameters
    ----------
    logger_name : str
        Logger name.
    level : int, default=logging.INFO
        Logging level.
    log_file : Optional[str], default=None
        Optional log file path. If provided, file logging is enabled.
    stream : Optional[TextIO], default=None
        Console output stream for the stream handler. None keeps the
        logging default (sys.stderr); pass sys.stdout to log to stdout.

    Returns
    -------
    logging.Logger
        Configured logger instance.
    """
    logger = logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()

    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        logger.addHandler(file_handler)

    stream_handler = logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    logger.addHandler(stream_handler)

    return logger


logger = setup_logger("VariantMap", stream=sys.stdout)

PlotFormat = str

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

# DEFAULT_GENE_SETS copied verbatim from modules/TransEffect/bin/transeffect.py
# so the program gene set matches TransEffect's 12 stability pathways.
DEFAULT_GENE_SETS = [
    "Activation of ATR in response to replication stress",
    "DNA Double Strand Break Response",
    "HDR through Homologous Recombination (HRR)",
    "Nonhomologous End-Joining (NHEJ)",
    "Mismatch Repair",
    "Nucleotide Excision Repair",
    "Base Excision Repair",
    "Fanconi Anemia Pathway",
    "Telomere Maintenance",
    "Chromosome Maintenance",
    "Cell Cycle",
    "Mitotic Spindle Checkpoint",
]

# Display classes for the program heatmap, ordered most -> least severe.
DISPLAY_CLASSES = ("nonsense", "splice", "missense", "synonymous",
                   "UTR", "intron/other")

# VEP consequence terms mapped to display classes (worst term per cell wins).
_CSQ_DISPLAY = {
    "transcript_ablation": "splice",
    "splice_acceptor_variant": "splice",
    "splice_donor_variant": "splice",
    "stop_gained": "nonsense",
    "frameshift_variant": "missense",
    "stop_lost": "missense",
    "start_lost": "missense",
    "transcript_amplification": "missense",
    "inframe_insertion": "missense",
    "inframe_deletion": "missense",
    "missense_variant": "missense",
    "protein_altering_variant": "missense",
    "splice_region_variant": "splice",
    "incomplete_terminal_codon_variant": "synonymous",
    "start_retained_variant": "synonymous",
    "stop_retained_variant": "synonymous",
    "synonymous_variant": "synonymous",
    "coding_sequence_variant": "synonymous",
    "mature_miRNA_variant": "intron/other",
    "5_prime_UTR_variant": "UTR",
    "3_prime_UTR_variant": "UTR",
    "non_coding_transcript_exon_variant": "intron/other",
    "intron_variant": "intron/other",
    "NMD_transcript_variant": "intron/other",
    "non_coding_transcript_variant": "intron/other",
    "upstream_gene_variant": "intron/other",
    "downstream_gene_variant": "intron/other",
    "TFBS_ablation": "intron/other",
    "TFBS_amplification": "intron/other",
    "TF_binding_site_variant": "intron/other",
    "regulatory_region_ablation": "intron/other",
    "regulatory_region_amplification": "intron/other",
    "regulatory_region_variant": "intron/other",
    "intergenic_variant": "intron/other",
    "sequence_variant": "intron/other",
}

_DIST_BINS = (
    ("inside TE", 0, 0),
    ("1-9", 1, 9),
    ("10-99", 10, 99),
    ("100-999", 100, 999),
    ("1k-9,999", 1000, 9999),
    ("10k-99,999", 10000, 99999),
    (">=100k", 100000, None),
)


# _chrom_universe, _sample_allele_fraction and _allele_matches copied verbatim
# from modules/burden/bin/burden.py (module bin scripts are self-contained;
# see modules.md 脚本撰写规范 #0) so the canonical callset follows the same
# counting universe and allele semantics as burden.
def _chrom_universe(include_sex: bool) -> set[str]:
    """Build the set of chromosome names eligible for counting.

    Canonical human (1-22) and mouse (1-19) autosomes, with and without the
    ``chr`` prefix; X/Y are only included when ``include_sex`` is set.
    Non-canonical scaffolds are always excluded.

    Parameters
    ----------
    include_sex : bool
        Include X/Y alongside the autosomes.

    Returns
    -------
    set[str]
        Eligible chromosome names.
    """
    chroms = {str(i) for i in range(1, 23)} | {f"chr{i}" for i in range(1, 23)}
    chroms |= {str(i) for i in range(1, 20)} | {f"chr{i}" for i in range(1, 20)}
    if include_sex:
        chroms |= {"X", "Y", "chrX", "chrY"}
    return chroms


def _sample_allele_fraction(format_field: str, sample_field: str,
                            alt_idx: int) -> Optional[float]:
    """Extract one ALT allele's fraction in the tumor sample column.

    Uses the FORMAT ``AF`` field (comma-separated per ALT); falls back to a
    fraction computed from ``AD`` (ref + alt depths) when AF is absent.

    Parameters
    ----------
    format_field : str
        VCF FORMAT column value (``AF:AD:...``).
    sample_field : str
        Tumor sample column value.
    alt_idx : int
        Zero-based index of the ALT allele within the record.

    Returns
    -------
    Optional[float]
        Allele fraction, or None when not computable from AF/AD.
    """
    keys = format_field.split(":")
    parts = sample_field.split(":")

    def _get(key: str) -> Optional[str]:
        if key not in keys:
            return None
        idx = keys.index(key)
        return parts[idx] if idx < len(parts) else None

    af = _get("AF")
    if af is not None:
        values = af.split(",")
        if alt_idx < len(values):
            try:
                return float(values[alt_idx])
            except ValueError:
                pass
    ad = _get("AD")
    if ad is not None:
        try:
            depths = [float(t) for t in ad.split(",")]
        except ValueError:
            return None
        if alt_idx + 1 < len(depths):
            total = depths[0] + depths[alt_idx + 1]
            if total > 0:
                return depths[alt_idx + 1] / total
    return None


def _allele_matches(csq_allele: str, alt: str, ref: str) -> bool:
    """Match a CSQ allele token against a VCF REF/ALT pair.

    VEP encodes deletions as ``-``; treat them as matching shorter ALT
    alleles.

    Parameters
    ----------
    csq_allele : str
        Allele token taken from the first CSQ field.
    alt : str
        VCF ALT allele.
    ref : str
        VCF REF allele.

    Returns
    -------
    bool
        True when the CSQ allele describes the ALT allele.
    """
    if csq_allele == alt:
        return True
    return csq_allele == "-" and len(alt) < len(ref)


def _norm_chrom(chrom: str) -> str:
    """Strip a leading ``chr`` so VCF and BED contig names compare equal."""
    return chrom[3:] if chrom.startswith("chr") else chrom


def _vcf_column_names(vcf_file: str) -> List[str]:
    """Return the ``#CHROM`` header column names of a (gzipped) VCF.

    Parameters
    ----------
    vcf_file : str
        VCF path; ``.gz`` files are opened as gzip streams.

    Returns
    -------
    List[str]
        Tab-split column names of the ``#CHROM`` line, first name stripped
        of its ``#`` prefix.

    Raises
    ------
    ValueError
        When no ``#CHROM`` header line is present.
    """
    opener = gzip.open if str(vcf_file).endswith(".gz") else open
    with opener(vcf_file, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")
                names[0] = names[0].lstrip("#")
                return names
    raise ValueError(f"{vcf_file} has no #CHROM header line")


def _open_text(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def _parse_csq(info: str) -> List[List[str]]:
    """Split the INFO ``CSQ`` field into per-transcript field lists."""
    csq = None
    for kv in info.split(";"):
        if kv.startswith("CSQ="):
            csq = kv[4:]
            break
    if not csq:
        return []
    return [entry.split("|") for entry in csq.split(",")]


def iter_canonical_snvs(vcf_file: str, sample_id: str, pass_only: bool = True,
                        min_vaf: float = 0.05,
                        contig_scope: str = "autosome") -> Tuple[List[Tuple], Dict[str, int]]:
    """Stream one somatic VCF and yield canonical SNV alleles.

    Canonical scope mirrors the burden module: FILTER PASS/. (unless
    ``pass_only`` is False), canonical autosomes when ``contig_scope`` is
    ``autosome``, and tumor VAF >= ``min_vaf`` (FORMAT AF, AD-derived
    fallback; 0 disables the floor).

    Parameters
    ----------
    vcf_file : str
        Somatic VCF (plain or gzipped); records with a CSQ INFO field are
        annotated, others simply carry no CSQ.
    sample_id : str
        Tumor sample name; must match a column in the ``#CHROM`` header.
    pass_only, min_vaf, contig_scope
        Canonical scope switches, see above.

    Returns
    -------
    (rows, stats)
        rows: list of (chrom, pos, ref, alt, csq_entries) tuples.
        stats: drop accounting per filter stage.
    """
    columns = _vcf_column_names(vcf_file)
    if sample_id not in columns:
        raise ValueError(
            f"Tumor sample column {sample_id!r} not found in {vcf_file}; "
            f"available columns: {columns[9:]}")
    tumor_idx = columns.index(sample_id)
    universe = _chrom_universe(include_sex=False)
    stats = Counter()
    rows: List[Tuple] = []
    with _open_text(vcf_file) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            stats["n_records"] += 1
            chrom, pos, ref, alt_field = fields[0], fields[1], fields[3], fields[4]
            if pass_only and fields[6] not in (".", "PASS"):
                stats["n_filter_fail"] += 1
                continue
            if contig_scope == "autosome" and _norm_chrom(chrom) not in universe:
                stats["n_contig_scope"] += 1
                continue
            fmt = fields[8] if len(fields) > 8 else ""
            tumor = fields[tumor_idx] if len(fields) > tumor_idx else ""
            csq_entries = _parse_csq(fields[7])
            for alt_idx, alt in enumerate(alt_field.upper().split(",")):
                if len(ref) != 1 or len(alt) != 1 or ref.upper() not in "ACGT" or alt not in "ACGT":
                    stats["n_non_snv"] += 1
                    continue
                stats["n_snv_alleles"] += 1
                if min_vaf > 0:
                    af = _sample_allele_fraction(fmt, tumor, alt_idx)
                    if af is None:
                        stats["n_no_af"] += 1
                        continue
                    if af < min_vaf:
                        stats["n_vaf_fail"] += 1
                        continue
                rows.append((chrom, int(pos), ref.upper(), alt, csq_entries))
    stats["n_canonical"] = len(rows)
    return rows, dict(stats)


def read_mapping_tsv(file_path: str, key_col: str, value_col: str) -> Dict[str, str]:
    """Read a two-column TSV mapping (header required) into a dict."""
    mapping: Dict[str, str] = {}
    with open(file_path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if key_col not in reader.fieldnames or value_col not in reader.fieldnames:
            raise ValueError(f"Missing required columns: {key_col}, {value_col}")
        for row in reader:
            key = row[key_col].strip()
            value = row[value_col].strip()
            if key:
                mapping[key] = value
    return mapping


def write_tsv(path: str, header: List[str], rows: Iterable[Iterable]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


# --------------------------------------------------------------------------
# te: TE-family placement of canonical somatic SNVs
# --------------------------------------------------------------------------

def load_te_bed(bed_file: str) -> Tuple[Dict[str, tuple], Dict[str, str]]:
    """Load the rmsk TE BED into per-chromosome interval arrays.

    Parameters
    ----------
    bed_file : str
        Canonical TE BED TSV with header: chrom, start, end, subfamily_id,
        score, strand, family_id, class_id (the header may be '#'-prefixed;
        column names are located by name, so a legacy 7-col GENCODE header
        chrom/start/end/strand/gene_id/family_id/class_id is also accepted).

    Returns
    -------
    dict chrom -> (starts, ends, families, class_ids, uni_starts, uni_ends,
                   max_len)
        starts/ends/families/class_ids: raw intervals sorted by start.
        uni_starts/uni_ends: merged (disjoint) union intervals sorted by
        start, for nearest-distance queries. max_len: longest interval on
        the chromosome (containment-query bound).
    dict family -> class_id
        Dominant TE class per family (second return value).
    """
    raw: Dict[str, List[Tuple[int, int, str, str]]] = defaultdict(list)
    family_class: Dict[str, Counter] = defaultdict(Counter)
    with open(bed_file) as fh:
        idx = None
        for line in fh:
            if not line.strip() or line.startswith(("track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or f[0].strip().lower() in ("chrom", "chr"):
                names = [x.lstrip("#").strip() for x in f]
                if all(c in names for c in ("chrom", "start", "end",
                                            "family_id", "class_id")):
                    idx = {name: names.index(name) for name in names}
                    continue
                continue
            if idx is None:
                raise ValueError(
                    f"{bed_file} must carry a header with chrom/start/end/"
                    f"family_id/class_id columns, got {f}")
            fam = f[idx["family_id"]]
            cls = f[idx["class_id"]]
            family_class[fam][cls] += 1
            raw[_norm_chrom(f[idx["chrom"]])].append(
                (int(f[idx["start"]]), int(f[idx["end"]]), fam, cls))
        if idx is None:
            raise ValueError(
                f"{bed_file} must carry a header with chrom/start/end/"
                f"family_id/class_id columns")
    out: Dict[str, tuple] = {}
    for chrom, items in raw.items():
        items.sort(key=lambda x: x[0])
        starts = [it[0] for it in items]
        ends = [it[1] for it in items]
        families = [it[2] for it in items]
        class_ids = [it[3] for it in items]
        uni_s: List[int] = []
        uni_e: List[int] = []
        for s, e, _f, _c in items:
            if uni_s and s <= uni_e[-1]:
                uni_e[-1] = max(uni_e[-1], e)
            else:
                uni_s.append(s)
                uni_e.append(e)
        max_len = max(e - s for s, e, _f, _c in items)
        out[chrom] = (starts, ends, families, class_ids, uni_s, uni_e, max_len)
    fam_cls = {fam: cnt.most_common(1)[0][0] for fam, cnt in family_class.items()}
    logger.info(f"Loaded {sum(len(v[0]) for v in out.values())} TE intervals "
                f"on {len(out)} chromosomes, {len(fam_cls)} families")
    return out, fam_cls


def nearest_te_distance(pos: int, uni_s: List[int], uni_e: List[int]) -> int:
    """Distance from 1-based ``pos`` to the nearest merged TE interval."""
    i = bisect_right(uni_s, pos) - 1
    if i >= 0 and uni_s[i] <= pos <= uni_e[i]:
        return 0
    dists = []
    if i >= 0:
        dists.append(pos - uni_e[i])
    if i + 1 < len(uni_s):
        dists.append(uni_s[i + 1] - pos)
    return min(dists) if dists else 10 ** 12


def te_families_at(pos: int, starts: List[int], ends: List[int],
                   families: List[str], max_len: int) -> Set[str]:
    """All TE families whose interval covers the 1-based position ``pos``.

    Walks left over all candidate starts within ``max_len`` of ``pos``;
    interval ends are not monotonic under start-sorted order, so no
    early exit on a short interval is allowed.
    """
    j = bisect_right(starts, pos) - 1
    hits: Set[str] = set()
    while j >= 0 and starts[j] >= pos - max_len:
        if starts[j] <= pos <= ends[j]:
            hits.add(families[j])
        j -= 1
    return hits


def cmd_te(args) -> None:
    vcf_files = read_mapping_tsv(args.vcf_map, "experiment_sample_id", "vcf")
    groups = read_mapping_tsv(args.group_map, "experiment_sample_id", "group")
    sample_order = list(vcf_files.keys())
    for s in sample_order:
        if s not in groups:
            raise ValueError(f"Sample {s} missing from group map {args.group_map}")
    te, fam_cls = load_te_bed(args.te_bed)

    sample_stats: Dict[str, Dict[str, int]] = {}
    pos_samples: Dict[str, Dict[int, Set[str]]] = defaultdict(lambda: defaultdict(set))
    for sample in sample_order:
        rows, stats = iter_canonical_snvs(
            vcf_files[sample], sample, pass_only=(args.filter == "PASS"),
            min_vaf=args.min_vaf, contig_scope=args.contig_scope)
        sample_stats[sample] = stats
        for chrom, pos, _ref, _alt, _csq in rows:
            pos_samples[_norm_chrom(chrom)][pos].add(sample)
        logger.info(f"{sample}: {stats.get('n_canonical', 0)} canonical SNV alleles")

    family_samples: Dict[str, Counter] = defaultdict(Counter)
    dist_samples: Dict[str, Counter] = {label: Counter() for label, _lo, _hi in _DIST_BINS}
    in_te: Counter = Counter()
    n_total: Counter = Counter()
    for chrom, posmap in pos_samples.items():
        if chrom not in te:
            continue
        starts, ends, families, _class_ids, uni_s, uni_e, max_len = te[chrom]
        for pos, samples in posmap.items():
            fams = te_families_at(pos, starts, ends, families, max_len)
            d = nearest_te_distance(pos, uni_s, uni_e)
            for sample in samples:
                n_total[sample] += 1
                if fams:
                    in_te[sample] += 1
                for fam in fams:
                    family_samples[fam][sample] += 1
                for label, lo, hi in _DIST_BINS:
                    if d >= lo and (hi is None or d <= hi):
                        dist_samples[label][sample] += 1
                        break

    stat_cols = ["n_records", "n_filter_fail", "n_contig_scope", "n_non_snv",
                 "n_no_af", "n_vaf_fail"]
    write_tsv(f"{args.output_prefix}_te_sample_stats.tsv",
              ["sample_id", "group", "n_canonical_snv", "n_in_te", "n_out_te"]
              + stat_cols,
              [[s, groups[s], n_total[s], in_te[s], n_total[s] - in_te[s]]
               + [sample_stats[s].get(c, 0) for c in stat_cols]
               for s in sample_order])

    fam_rows = sorted(family_samples.items(), key=lambda kv: -sum(kv[1].values()))
    write_tsv(f"{args.output_prefix}_te_family_counts.tsv",
              ["family"] + sample_order + ["total"],
              [[fam] + [cnt[s] for s in sample_order] + [sum(cnt.values())]
               for fam, cnt in fam_rows])

    write_tsv(f"{args.output_prefix}_te_distance_bins.tsv",
              ["distance_bin"] + sample_order + ["total"],
              [[label] + [dist_samples[label][s] for s in sample_order]
               + [sum(dist_samples[label].values())]
               for label, _lo, _hi in _DIST_BINS])

    _plot_te(args, sample_order, groups, fam_rows, dist_samples, n_total, fam_cls)
    logger.info(f"Wrote TE placement tables and figures with prefix {args.output_prefix}")


def _plot_te(args, sample_order, groups, fam_rows, dist_samples,
             n_total, fam_cls) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    group_order: List[str] = []
    for s in sample_order:
        g = groups[s]
        if g not in group_order:
            group_order.append(g)
    formats = args.formats or ["png"]

    # Panel A: distance distribution per group (fraction of canonical SNVs).
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    width = 0.8 / max(len(group_order), 1)
    xs = range(len(_DIST_BINS))
    for gi, g in enumerate(group_order):
        g_samples = [s for s in sample_order if groups[s] == g]
        fracs = []
        for label, _lo, _hi in _DIST_BINS:
            num = sum(dist_samples[label][s] for s in g_samples)
            den = sum(n_total[s] for s in g_samples) or 1
            fracs.append(num / den)
        offset = (gi - (len(group_order) - 1) / 2) * width
        ax.bar([x + offset for x in xs], fracs, width=width, label=g)
    ax.set_xticks(list(xs))
    ax.set_xticklabels([label for label, _lo, _hi in _DIST_BINS])
    ax.set_xlabel("Distance to nearest TE base")
    ax.set_ylabel("Fraction of canonical somatic SNVs")
    ax.legend(fontsize=8)
    fig.tight_layout()
    for fmt in formats:
        fig.savefig(f"{args.output_prefix}_te_distance_hist.{fmt}", dpi=args.dpi)
    plt.close(fig)

    # Panel B: top-N families x groups heatmap of TE-internal SNV counts.
    top = fam_rows[:args.top_n]
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    mat = [[sum(fam_cnt[s] for s in sample_order if groups[s] == g)
            for g in group_order]
           for _fam, fam_cnt in top]
    im = ax.imshow([[math.log1p(v) for v in row] for row in mat],
                   aspect="auto", cmap="Reds")
    ax.set_xticks(range(len(group_order)))
    ax.set_xticklabels(group_order)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([fam for fam, _cnt in top])
    for i, row in enumerate(mat):
        for j, v in enumerate(row):
            ax.text(j, i, str(v), ha="center", va="center", fontsize=8)
    ax.set_xlabel("Culture condition")
    ax.set_ylabel("TE family")
    ax.set_title("TE-internal somatic SNVs (top %d families)" % len(top))
    fig.colorbar(im, ax=ax, label="log1p(count)")
    fig.tight_layout()
    for fmt in formats:
        fig.savefig(f"{args.output_prefix}_te_family_heatmap.{fmt}", dpi=args.dpi)
    plt.close(fig)

    # Panel C: top-N families total counts, colored by TE class.
    from matplotlib.patches import Patch
    class_colors = {}
    palette = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3",
               "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]
    for fam, _cnt in top:
        cls = fam_cls.get(fam, "Unknown")
        if cls not in class_colors:
            class_colors[cls] = palette[len(class_colors) % len(palette)]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    names = [fam for fam, _cnt in top]
    totals = [sum(cnt.values()) for _fam, cnt in top]
    ax.bar(names, totals,
           color=[class_colors[fam_cls.get(fam, "Unknown")] for fam in names])
    ax.set_xlabel("TE family")
    ax.set_ylabel("TE-internal somatic SNVs")
    ax.set_title("TE-internal somatic SNVs (top %d families)" % len(top))
    ax.legend(handles=[Patch(facecolor=color, label=cls)
                       for cls, color in class_colors.items()],
              fontsize=8, title="TE class")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8)
    fig.tight_layout()
    for fmt in formats:
        fig.savefig(f"{args.output_prefix}_te_family_bar.{fmt}", dpi=args.dpi)
    plt.close(fig)


# --------------------------------------------------------------------------
# program: stability-program gene consequences of canonical somatic SNVs
# --------------------------------------------------------------------------

def load_program_genes(gmt: str, gene_sets: List[str]) -> Dict[str, Set[str]]:
    """Map gene symbol -> selected gene-set names from a GMT file."""
    prog: Dict[str, Set[str]] = defaultdict(set)
    with open(gmt) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in gene_sets:
                for sym in f[2:]:
                    if sym:
                        prog[sym].add(f[0])
    if not prog:
        raise ValueError(f"GMT {gmt} carries none of the configured gene sets {gene_sets}")
    return prog


def _display_class(terms: Iterable[str]) -> str:
    best = len(DISPLAY_CLASSES)
    for term in terms:
        cls = _CSQ_DISPLAY.get(term, "intron/other")
        idx = DISPLAY_CLASSES.index(cls)
        if idx < best:
            best = idx
    return DISPLAY_CLASSES[best]


def cmd_program(args) -> None:
    vcf_files = read_mapping_tsv(args.vcf_map, "experiment_sample_id", "vcf")
    groups = read_mapping_tsv(args.group_map, "experiment_sample_id", "group")
    sample_order = list(vcf_files.keys())
    for s in sample_order:
        if s not in groups:
            raise ValueError(f"Sample {s} missing from group map {args.group_map}")
    gene_sets = args.gene_sets or DEFAULT_GENE_SETS
    prog = load_program_genes(args.gmt, gene_sets)
    logger.info(f"Program gene set: {len(prog)} genes from {len(gene_sets)} gene sets")

    detail_rows: List[List] = []
    cells: Dict[Tuple[str, str], Set[str]] = defaultdict(set)
    sample_stats: Dict[str, Dict[str, int]] = {}
    for sample in sample_order:
        rows, stats = iter_canonical_snvs(
            vcf_files[sample], sample, pass_only=(args.filter == "PASS"),
            min_vaf=args.min_vaf, contig_scope=args.contig_scope)
        sample_stats[sample] = stats
        for chrom, pos, ref, alt, csq_entries in rows:
            matched = [e for e in csq_entries
                       if e and _allele_matches(e[0], alt, ref) and len(e) > 3]
            for entry in matched:
                sym = entry[3]
                if sym not in prog:
                    continue
                terms = entry[1].split("&")
                cells[(sym, sample)].update(terms)
                detail_rows.append([
                    sample, sym, f"{_norm_chrom(chrom)}:{pos} {ref}>{alt}",
                    entry[1], _display_class(terms),
                    ";".join(sorted(prog[sym]))])
        logger.info(f"{sample}: {stats.get('n_canonical', 0)} canonical SNV alleles")

    write_tsv(f"{args.output_prefix}_program_variant.tsv",
              ["sample_id", "gene", "variant", "consequence", "display_class",
               "gene_sets"],
              sorted(detail_rows, key=lambda r: (r[0], r[1], r[2])))

    gene_hits = Counter(sym for sym, _s in cells)
    hit_genes = [g for g, _n in gene_hits.most_common()]
    summary_rows = []
    for sample in sample_order:
        classes = Counter()
        genes_hit = set()
        for (sym, s), terms in cells.items():
            if s != sample:
                continue
            genes_hit.add(sym)
            classes[_display_class(terms)] += 1
        summary_rows.append([
            sample, groups[sample], len(genes_hit),
            sample_stats[sample].get("n_canonical", 0),
        ] + [classes.get(cls, 0) for cls in DISPLAY_CLASSES])
    write_tsv(f"{args.output_prefix}_program_summary.tsv",
              ["sample_id", "group", "program_genes_hit", "n_canonical_snv"]
              + list(DISPLAY_CLASSES),
              summary_rows)

    _plot_program(args, sample_order, groups, hit_genes, cells)
    logger.info(f"Wrote program variant tables and heatmap with prefix {args.output_prefix}")


def _plot_program(args, sample_order, groups, hit_genes, cells) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle

    if not hit_genes:
        logger.warning("No program gene carries a canonical SNV; heatmap skipped")
        return
    colors = {"nonsense": "#B2182B", "splice": "#EF8A62", "missense": "#FDDBC7",
              "synonymous": "#D1E5F0", "UTR": "#67A9CF", "intron/other": "#2166AC"}
    class_idx = {cls: i for i, cls in enumerate(DISPLAY_CLASSES)}
    fig_h = max(3.5, 0.28 * len(hit_genes) + 1.5)
    fig, ax = plt.subplots(figsize=(0.9 * len(sample_order) + 2.5, fig_h))
    for j, sample in enumerate(sample_order):
        for i, gene in enumerate(hit_genes):
            terms = cells.get((gene, sample))
            if not terms:
                continue
            cls = _display_class(terms)
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1,
                                   facecolor=colors[cls], edgecolor="white"))
    ax.set_xlim(-0.5, len(sample_order) - 0.5)
    ax.set_ylim(len(hit_genes) - 0.5, -0.5)
    ax.set_xticks(range(len(sample_order)))
    ax.set_xticklabels(sample_order, rotation=45, ha="right")
    ax.set_yticks(range(len(hit_genes)))
    ax.set_yticklabels(hit_genes)
    ax.set_xlabel("Sample")
    ax.set_ylabel("Stability-program gene")
    ax.legend(handles=[Patch(facecolor=colors[c], label=c) for c in DISPLAY_CLASSES],
              bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    fig.tight_layout()
    for fmt in (args.formats or ["png"]):
        fig.savefig(f"{args.output_prefix}_program_type_heatmap.{fmt}", dpi=args.dpi)
    plt.close(fig)


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Somatic variant genome-context mapping")
    sub = parser.add_subparsers(dest="cmd", required=True)

    def add_common(p):
        p.add_argument("-v", "--vcf-map", required=True,
                       help="TSV with columns: experiment_sample_id, vcf")
        p.add_argument("-g", "--group-map", required=True,
                       help="TSV with columns: experiment_sample_id, group")
        p.add_argument("-o", "--output-prefix", required=True,
                       help="Output prefix")
        p.add_argument("--filter", choices=["PASS", "all"], default="PASS",
                       help="FILTER scope: PASS counts only records passing "
                            "the VCF filters (PASS/'.'); all keeps every "
                            "record (default: PASS)")
        p.add_argument("-m", "--min-vaf", type=float, default=0.05,
                       help="Minimum tumor allele fraction (FORMAT AF or "
                            "AD-derived) for an ALT allele to be counted, "
                            "matching the burden module's canonical somatic "
                            "scope; 0 disables the floor (default: 0.05)")
        p.add_argument("-c", "--contig-scope", choices=["autosome", "all"],
                       default="autosome",
                       help="Contig scope: autosome counts only canonical "
                            "autosomes (burden module's counting universe); "
                            "all keeps every reference contig "
                            "(default: autosome)")
        p.add_argument("-f", "--format", action="append", dest="formats",
                       metavar="FMT",
                       help="Image format (png/pdf/svg/...). Repeatable. "
                            "Default: png.")
        p.add_argument("--dpi", type=int, default=300,
                       help="Image resolution in dots per inch (default: 300)")
        p.add_argument("-l", "--log", default=None,
                       help="Optional log file (in addition to stdout)")

    p_te = sub.add_parser("te", help="TE-family placement of canonical SNVs")
    add_common(p_te)
    p_te.add_argument("-t", "--te-bed", required=True,
                      help="canonical TE BED (header: #chrom start end "
                           "subfamily_id score strand family_id class_id)")
    p_te.add_argument("-n", "--top-n", type=int, default=10,
                      help="Top-N TE families in the heatmap/bar figure "
                           "(default: 10)")

    p_prog = sub.add_parser("program", help="Stability-program gene consequences")
    add_common(p_prog)
    p_prog.add_argument("-G", "--gmt", required=True,
                        help="Gene-set GMT (program gene universe)")
    p_prog.add_argument("-s", "--gene-sets", nargs="*", default=None,
                        metavar="SET",
                        help="Gene-set names inside the GMT (space-separated "
                             "list); omit to use the 12 TransEffect stability "
                             "pathways")

    return parser.parse_args()


def main():
    """Entry point: dispatch to the te/program analyses."""
    args = parse_args()
    if args.log:
        _log_path = Path(args.log)
        _log_path.parent.mkdir(parents=True, exist_ok=True)
        _lg = setup_logger("VariantMap", log_file=str(args.log), stream=sys.stdout)
        logger.handlers = _lg.handlers
    if args.cmd == "te":
        cmd_te(args)
    else:
        cmd_program(args)


if __name__ == "__main__":
    main()
