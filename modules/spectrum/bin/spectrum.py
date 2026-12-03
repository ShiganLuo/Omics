#!/usr/bin/env python
"""Mutation spectrum analysis: trinucleotide-context counts from somatic VCFs.

Loads a reference genome, classifies each SNV into its pyrimidine-strand
trinucleotide context, and writes both per-sample and per-group outputs:

  <prefix>_per_sample.csv    96 contexts x samples, raw counts (SBS96 matrix;
                             the input contract for signature_refit.py and
                             signature_nmf.py)
  <prefix>_sample_stats.csv  per-sample SNV counts and drop accounting
  <prefix>.csv               96 contexts x groups (group-aggregated view)
  <prefix>_stacked_bar.<fmt> group spectra stacked bar plot
  <prefix>_heatmap.<fmt>     group x context heatmap
                             (one file per requested -f/--format, default png)

Filtering policy (drop reasons are counted in the sample-stats table):
  - FILTER scope: only records passing the VCF filters are counted by
    default (``--filter PASS``; ``PASS`` and ``.`` both count as passing).
    Somatic spectrum claims must rest on the same high-confidence callset
    as burden statistics; ``--filter all`` keeps every record when the
    caller's unfiltered output is genuinely wanted.
  - Contig scope: only canonical autosomes are counted by default
    (``--contig-scope autosome``), matching the burden module's counting
    universe; ``--contig-scope all`` restores every reference contig.
  - Allele fraction: ALT alleles whose tumor AF (FORMAT ``AF``, or the
    AD-derived fraction) is below ``--min-vaf`` (default 0.05) are
    dropped, aligning the spectrum callset with the burden module's
    high-confidence somatic scope; ``--min-vaf 0`` disables the floor.
  - non-SNV records (REF or any ALT allele not a single A/C/G/T base),
  - records on contigs absent from the reference FASTA,
  - contexts whose flanks contain non-ACGT bases (N stretches, edges).

Usage:
    python spectrum.py \
        --vcf-map experiment_vcf_map.tsv \
        --group-map experiment_group_map.tsv \
        --ref-fasta genome.fa \
        --output-prefix somatic_spectrum
"""

import argparse
import csv
import gzip
import logging
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, TextIO

# setup_logger copied verbatim from src/common/util/LogUtil.py (module bin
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


logger = setup_logger("Spectrum", stream=sys.stdout)

PlotFormat = str

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

BASE_MUT_ORDER = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def canonical_trinuc_list() -> List[str]:
    """Return the canonical SBS96 channel labels in COSMIC order.

    Channels are grouped by the six pyrimidine-strand substitutions and
    ordered by 5' then 3' flank (A, C, G, T), matching the row order of
    COSMIC signature matrices.
    """
    return [
        f"{up}[{base_mut}]{down}"
        for base_mut in BASE_MUT_ORDER
        for up in "ACGT"
        for down in "ACGT"
    ]


def load_reference_genome(fasta_file: str) -> Dict[str, str]:
    """Load a reference genome into a dict of contig name -> uppercase sequence."""
    from Bio import SeqIO

    logger.info("Loading reference genome...")
    ref_seq = {record.id: str(record.seq).upper() for record in SeqIO.parse(fasta_file, "fasta")}
    logger.info(f"Reference genome loaded: {len(ref_seq)} contigs.")
    return ref_seq


def get_trinucleotide(ref_seq: Dict[str, str], chrom: str, pos: int, ref: str, alt: str) -> Optional[str]:
    """Return the trinucleotide context of a SNV, normalized to the pyrimidine strand.

    The context is formatted as ``<5'base>[<ref>><alt>]<3'base>``; purine
    reference alleles are reverse-complemented so all contexts are reported
    on the pyrimidine (C/T) strand. Returns None when the contig is unknown,
    the position is at a contig edge, or a flank base is not A/C/G/T.
    """
    seq = ref_seq.get(chrom)
    if not seq:
        return None
    pos0 = pos - 1
    if pos0 < 1 or pos0 + 1 >= len(seq):
        return None
    tri = seq[pos0 - 1:pos0 + 2]
    if any(base not in "ACGT" for base in tri):
        return None
    ref_base = ref.upper()
    alt_base = alt.upper()
    if ref_base in ("A", "G"):
        tri = tri.translate(_COMPLEMENT)[::-1]
        ref_base = ref_base.translate(_COMPLEMENT)
        alt_base = alt_base.translate(_COMPLEMENT)
    return f"{tri[0]}[{ref_base}>{alt_base}]{tri[2]}"


# _chrom_universe and _sample_allele_fraction copied verbatim from
# modules/burden/bin/burden.py (module bin scripts are self-contained;
# see modules.md 脚本撰写规范 #0) so the spectrum callset follows the
# same counting universe and allele-fraction semantics as burden.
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


def _vcf_column_names(vcf_file: str) -> List[str]:
    """Return the ``#CHROM`` header column names of a (gzipped) VCF.

    Parameters
    ----------
    vcf_file : str
        VCF path; ``.gz`` files are opened as gzip streams.

    Returns
    -------
    List[str]
        Tab-split column names of the ``#CHROM`` line.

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


def process_vcf(vcf_file: str, ref_seq: Dict[str, str], sample_id: str,
                pass_only: bool = True,
                min_vaf: float = 0.05,
                contig_scope: str = "autosome") -> Dict[str, object]:
    """Count SBS96 contexts of one sample's VCF and account for dropped records.

    Multi-allelic ALT fields (``G,T``) are split and each SNV allele counted
    separately. With ``pass_only``, records whose FILTER is neither ``PASS``
    nor ``.`` are dropped before counting. With ``contig_scope`` =
    ``autosome`` only canonical autosomes are counted; ALT alleles whose
    tumor fraction (FORMAT ``AF`` or AD-derived) is below ``min_vaf`` (or
    not computable) are dropped. Records are further dropped as non-SNV
    (REF/ALT allele is not a single A/C/G/T base), unknown contig,
    or context-unavailable (N flank / edge).

    Returns
    -------
    dict with keys: counts (Counter of context label), n_records,
    n_filter_fail, n_snv_alleles, n_counted, n_non_snv, n_unknown_contig,
    n_no_context, n_contig_scope, n_no_af, n_vaf_fail.
    """
    import pandas as pd

    columns = _vcf_column_names(vcf_file)
    if sample_id not in columns:
        raise ValueError(
            f"Tumor sample column {sample_id!r} not found in {vcf_file}; "
            f"available columns: {columns[9:]}")
    tumor_idx = columns.index(sample_id)
    df = pd.read_csv(vcf_file, sep="\t", comment="#", header=None,
                     names=columns, dtype=str)
    n_records = len(df)
    n_filter_fail = 0
    if pass_only:
        keep = df["FILTER"].isin(("PASS", "."))
        n_filter_fail = int((~keep).sum())
        df = df[keep]
    n_contig_scope = 0
    if contig_scope == "autosome":
        universe = _chrom_universe(include_sex=False)
        keep = df["CHROM"].isin(universe)
        n_contig_scope = int((~keep).sum())
        df = df[keep]
    n_snv_alleles = 0
    n_non_snv = 0
    n_unknown_contig = 0
    n_no_context = 0
    n_no_af = 0
    n_vaf_fail = 0
    counts: Counter = Counter()
    for row in df.itertuples(index=False, name=None):
        chrom, _pos, _id, ref, alt_field = row[0], row[1], row[2], row[3], row[4]
        fmt = row[8] if len(row) > 8 else ""
        tumor = row[tumor_idx] if len(row) > tumor_idx else ""
        ref = str(ref).upper()
        for alt_idx, alt in enumerate(str(alt_field).upper().split(",")):
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                n_non_snv += 1
                continue
            n_snv_alleles += 1
            if min_vaf > 0:
                af = _sample_allele_fraction(str(fmt), str(tumor), alt_idx)
                if af is None:
                    n_no_af += 1
                    continue
                if af < min_vaf:
                    n_vaf_fail += 1
                    continue
            if chrom not in ref_seq:
                n_unknown_contig += 1
                continue
            tri = get_trinucleotide(ref_seq, chrom, int(_pos), ref, alt)
            if tri is None:
                n_no_context += 1
                continue
            counts[tri] += 1
    n_counted = sum(counts.values())
    logger.info(
        f"{sample_id}: {n_records} records -> {n_snv_alleles} SNV alleles, "
        f"{n_counted} counted (dropped: {n_filter_fail} FILTER, "
        f"{n_contig_scope} contig scope, {n_non_snv} non-SNV, "
        f"{n_unknown_contig} unknown contig, {n_no_af} no AF, "
        f"{n_vaf_fail} low AF, {n_no_context} no context)"
    )
    return {
        "counts": counts,
        "n_records": n_records,
        "n_filter_fail": n_filter_fail,
        "n_snv_alleles": n_snv_alleles,
        "n_counted": n_counted,
        "n_non_snv": n_non_snv,
        "n_unknown_contig": n_unknown_contig,
        "n_no_context": n_no_context,
        "n_contig_scope": n_contig_scope,
        "n_no_af": n_no_af,
        "n_vaf_fail": n_vaf_fail,
    }


def build_per_sample_matrix(all_counts: Dict[str, Counter], sample_order: List[str]):
    """Build the canonical 96 x samples count matrix (all 96 rows always present)."""
    import pandas as pd

    tri_list = canonical_trinuc_list()
    mat = pd.DataFrame(0, index=tri_list, columns=sample_order, dtype=int)
    for sample in sample_order:
        for tri, num in all_counts[sample].items():
            mat.loc[tri, sample] = num
    return mat


def build_group_dataframe(per_sample_mat, sample_groups: Dict[str, str], sample_order: List[str]):
    """Aggregate the per-sample matrix into a context-by-group DataFrame."""
    import pandas as pd

    group_order: List[str] = []
    for sample in sample_order:
        group = sample_groups[sample]
        if group not in group_order:
            group_order.append(group)
    tri_df = pd.DataFrame(0, index=per_sample_mat.index, columns=group_order, dtype=int)
    for sample in sample_order:
        tri_df[sample_groups[sample]] += per_sample_mat[sample]
    return tri_df


def plot_stacked_bar(tri_df, out_base: str,
                     image_formats: Optional[List[PlotFormat]] = None,
                     dpi: int = 300) -> None:
    """Render the per-group trinucleotide mutation spectrum as a stacked bar plot.

    Parameters
    ----------
    tri_df : pandas.DataFrame
        Context-by-group counts.
    out_base : str
        Output path without extension.
    image_formats : List[str], optional
        Save formats. Default ``["png"]``.
    """
    if image_formats is None:
        image_formats = ["png"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tri_df.plot(kind="bar", stacked=True, figsize=(20, 6))
    plt.ylabel("Mutation count")
    plt.xlabel("Trinucleotide context")
    plt.xticks(rotation=90)
    plt.tight_layout()
    fig = plt.gcf()
    for fmt in image_formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Saved {out_path}")
    plt.close(fig)


def plot_heatmap(tri_df, out_base: str,
                 image_formats: Optional[List[PlotFormat]] = None,
                 dpi: int = 300) -> None:
    """Render the context-by-group counts as a heatmap.

    Parameters
    ----------
    tri_df : pandas.DataFrame
        Context-by-group counts.
    out_base : str
        Output path without extension.
    image_formats : List[str], optional
        Save formats. Default ``["png"]``.
    """
    if image_formats is None:
        image_formats = ["png"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns

    plt.figure(figsize=(12, 8))
    sns.heatmap(tri_df, cmap="Reds", annot=False)
    plt.ylabel("Trinucleotide context")
    plt.xlabel("Group")
    plt.tight_layout()
    fig = plt.gcf()
    for fmt in image_formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Saved {out_path}")
    plt.close(fig)


def write_sample_stats(stats: Dict[str, Dict[str, object]], sample_groups: Dict[str, str],
                       sample_order: List[str], output_file: str) -> None:
    """Write the per-sample SNV accounting table."""
    fields = [
        "sample_id", "group", "n_records", "n_filter_fail", "n_snv_alleles",
        "n_counted", "n_non_snv", "n_unknown_contig", "n_no_context",
        "n_contig_scope", "n_no_af", "n_vaf_fail",
    ]
    with open(output_file, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(fields)
        for sample in sample_order:
            s = stats[sample]
            writer.writerow([
                sample, sample_groups.get(sample, ""),
                s["n_records"], s["n_filter_fail"], s["n_snv_alleles"],
                s["n_counted"], s["n_non_snv"], s["n_unknown_contig"],
                s["n_no_context"], s["n_contig_scope"], s["n_no_af"],
                s["n_vaf_fail"],
            ])


def mutation_spectrum_analysis(vcf_files: Dict[str, str], sample_groups: Dict[str, str],
                               ref_fasta: str, output_prefix: str,
                               pass_only: bool = True,
                               min_vaf: float = 0.05,
                               contig_scope: str = "autosome",
                               image_formats: Optional[List[PlotFormat]] = None,
                               dpi: int = 300) -> None:
    """Run the full spectrum analysis and write per-sample + per-group outputs.

    Parameters
    ----------
    image_formats : List[str], optional
        Save formats for the two figures. Default ``["png"]``.
    """
    if image_formats is None:
        image_formats = ["png"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}")
    ref_seq = load_reference_genome(ref_fasta)
    sample_order = list(vcf_files.keys())
    all_counts: Dict[str, Counter] = {}
    stats: Dict[str, Dict[str, object]] = {}
    for sample in sample_order:
        logger.info(f"Processing {sample} ...")
        res = process_vcf(vcf_files[sample], ref_seq, sample, pass_only=pass_only,
                          min_vaf=min_vaf, contig_scope=contig_scope)
        all_counts[sample] = res["counts"]
        stats[sample] = res

    per_sample_mat = build_per_sample_matrix(all_counts, sample_order)
    per_sample_mat.to_csv(f"{output_prefix}_per_sample.csv")
    write_sample_stats(stats, sample_groups, sample_order, f"{output_prefix}_sample_stats.csv")

    tri_df = build_group_dataframe(per_sample_mat, sample_groups, sample_order)
    tri_df.to_csv(f"{output_prefix}.csv")
    plot_stacked_bar(tri_df, f"{output_prefix}_stacked_bar", image_formats, dpi=dpi)
    plot_heatmap(tri_df, f"{output_prefix}_heatmap", image_formats, dpi=dpi)
    fig_files = [f"{output_prefix}_stacked_bar.{fmt}" for fmt in image_formats] + \
                [f"{output_prefix}_heatmap.{fmt}" for fmt in image_formats]
    logger.info(
        f"Wrote {output_prefix}_per_sample.csv, {output_prefix}_sample_stats.csv, "
        f"{output_prefix}.csv, " + ", ".join(fig_files)
    )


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


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Mutation spectrum analysis")
    parser.add_argument("-v", "--vcf-map", required=True,
                        help="TSV with columns: experiment_sample_id, vcf")
    parser.add_argument("-g", "--group-map", required=True,
                        help="TSV with columns: experiment_sample_id, group")
    parser.add_argument("-r", "--ref-fasta", required=True,
                        help="Reference FASTA")
    parser.add_argument("-o", "--output-prefix", required=True,
                        help="Output prefix")
    parser.add_argument("--filter", choices=["PASS", "all"], default="PASS",
                        help="FILTER scope: PASS counts only records passing "
                             "the VCF filters (PASS/'.'); all keeps every "
                             "record (default: PASS)")
    parser.add_argument("-m", "--min-vaf", type=float, default=0.05,
                        help="Minimum tumor allele fraction (FORMAT AF or "
                             "AD-derived) for an ALT allele to be counted, "
                             "matching the burden module's canonical somatic "
                             "scope; 0 disables the floor (default: 0.05)")
    parser.add_argument("-c", "--contig-scope", choices=["autosome", "all"],
                        default="autosome",
                        help="Contig scope: autosome counts only canonical "
                             "autosomes (burden module's counting universe); "
                             "all keeps every reference contig "
                             "(default: autosome)")
    parser.add_argument("-f", "--format", action="append", dest="formats", metavar="FMT",
                        help="Image format (png/pdf/svg/...). Repeatable. Default: png.")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Image resolution in dots per inch (default: 300)")
    parser.add_argument("-l", "--log", default=None,
                        help="Optional log file (in addition to stdout)")
    return parser.parse_args()


def main():
    """Entry point: read maps, run the analysis, write outputs."""
    args = parse_args()
    if args.log:
        _log_path = Path(args.log)
        _log_path.parent.mkdir(parents=True, exist_ok=True)
        _lg = setup_logger("Spectrum", log_file=str(_log_path), stream=sys.stdout)
        logger.handlers = _lg.handlers
    vcf_files = read_mapping_tsv(args.vcf_map, "experiment_sample_id", "vcf")
    sample_groups = read_mapping_tsv(args.group_map, "experiment_sample_id", "group")
    missing_groups = [s for s in vcf_files if s not in sample_groups]
    if missing_groups:
        raise ValueError(
            f"Samples missing from the group map: {missing_groups}; "
            f"every sample in {args.vcf_map} needs a row in {args.group_map}."
        )
    mutation_spectrum_analysis(vcf_files, sample_groups, args.ref_fasta,
                               args.output_prefix, pass_only=(args.filter == "PASS"),
                               min_vaf=args.min_vaf,
                               contig_scope=args.contig_scope,
                               image_formats=args.formats if args.formats else ["png"],
                               dpi=args.dpi)


if __name__ == "__main__":
    main()
