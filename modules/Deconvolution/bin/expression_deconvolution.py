#!/usr/bin/env python3
"""Bulk RNA-seq expression deconvolution into cell-state fractions and state profiles.

Given a raw count matrix and a state signature (numeric gene x state TSV, or a
GMT with one marker set per state), the engine (1) normalizes counts to CPM or
TPM, (2) estimates per-sample state fractions by non-negative least squares on
the signature genes with permutation p-values, (3) recovers per-state and
per-group state expression profiles by mixture inversion, and (4) writes
fractions / state-profile / contrast tables plus fraction, state-heatmap and
marker-QC figures.

Self-contained by design: works unchanged under modules/Deconvolution/bin/
(modules.md 脚本撰写规范 #0 — a module bin script imports nothing from
outside its own module directory). setup_logger below is copied verbatim from
src/common/util/LogUtil.py.

Usage:
    python expression_deconvolution.py -c counts.tsv -G proliferation_states_mouse.gmt \\
        -N gene_id2name.tsv -s '{"E14": ["E14-1", "E14-2"], "KSR": ["KSR-1", "KSR-2"]}' \\
        -q tpm -m 1.0 -n 3 -p 100 -x 20260101 -k 25 -o out/ -b deconvolution -f png
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, TextIO, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import nnls

# Copied verbatim from src/common/util/LogUtil.py — module bin scripts are
# self-contained (modules.md 脚本撰写规范 #0), so no src.common import.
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


logger = setup_logger("ExpressionDeconvolution", stream=sys.stdout)

SampleGroups = Dict[str, List[str]]
FALLBACK_STATE_COLORS = ["#d62728", "#1f77b4", "#2ca02c", "#ff7f0e",
                         "#9467bd", "#8c564b", "#e377c2", "#17becf"]


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments.

    Path arguments and analysis-scope values (normalization, filters,
    permutation count, seed) carry no built-in defaults; only presentation
    values (formats, dpi, font size, colors, basename, top-genes) do.

    Parameters
    ----------
    argv : sequence of str or None
        Argument vector; None reads sys.argv[1:].

    Returns
    -------
    argparse.Namespace
        Parsed arguments (paths as pathlib.Path).
    """
    p = argparse.ArgumentParser(
        prog="expression_deconvolution.py",
        description="Bulk RNA-seq expression deconvolution into cell-state "
                    "fractions and per-state expression profiles.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-c", "--counts", type=Path, required=True,
                   help="count matrix TSV: gene id column plus one column per "
                        "sample (featureCounts layout with Chr/Start/End/"
                        "Strand/Length and BAM-path columns is auto-detected)")
    p.add_argument("-g", "--signature", type=Path, default=None,
                   help="numeric signature TSV (gene x states); mutually "
                        "exclusive with --signature-gmt")
    p.add_argument("-G", "--signature-gmt", type=Path, default=None,
                   help="marker-set signature GMT (one set per state); "
                        "mutually exclusive with --signature")
    p.add_argument("-N", "--gene-names", type=Path, default=None,
                   help="TSV mapping gene id -> gene name (first two columns); "
                        "counts are aggregated to gene-name space before fitting")
    p.add_argument("-s", "--sample-groups", required=True, metavar="JSON",
                   help="JSON object group -> sample list (config-native shape); "
                        "key order defines sample/group display order")
    p.add_argument("-e", "--exclude", nargs="*", default=None,
                   help="samples to drop (multi-value or comma-separated); "
                        "omit the flag or pass no values to keep all")
    p.add_argument("-q", "--normalize", required=True, choices=["cpm", "tpm"],
                   help="linear-scale normalization for the mixture model; "
                        "tpm needs a Length column in the counts table")
    p.add_argument("-m", "--min-expression", type=float, required=True,
                   help="minimum normalized expression (CPM/TPM units) a gene "
                        "must reach to enter the analysis")
    p.add_argument("-n", "--min-samples", type=int, required=True,
                   help="how many samples must reach --min-expression")
    p.add_argument("-p", "--permutations", type=int, required=True,
                   help="permutations for fraction p-values (0 skips p-values)")
    p.add_argument("-x", "--seed", type=int, required=True,
                   help="random seed for the permutation null")
    p.add_argument("-k", "--top-genes", type=int, default=25,
                   help="genes per state in the state heatmap")
    p.add_argument("-r", "--min-fit-r2", type=float, default=0.5,
                   help="display-only fit gate: heatmap rows are drawn from "
                        "genes with fit_r2 >= this value when enough qualify")
    p.add_argument("-o", "--out-dir", type=Path, required=True,
                   help="output directory")
    p.add_argument("-b", "--basename", default="deconvolution",
                   help="figure file basename, extension per --formats")
    p.add_argument("-f", "--formats", nargs="+", default=["png"],
                   choices=["png", "pdf", "svg", "eps"],
                   help="figure output formats (multi-value or comma-separated)")
    p.add_argument("-d", "--dpi", type=int, default=300,
                   help="raster dpi for png")
    p.add_argument("-z", "--font-size", type=float, default=15.0,
                   help="base font size in pt for tick/label text")
    p.add_argument("-C", "--group-colors", default=None, metavar="JSON",
                   help="JSON object group -> #RRGGBB overriding the palette")
    p.add_argument("-S", "--state-colors", default=None, metavar="JSON",
                   help="JSON object state -> #RRGGBB overriding the palette")
    p.add_argument("-l", "--log", type=Path, default=None,
                   help="log file path (default: log to stdout)")
    return p.parse_args(argv)


def flatten_tags(raw: Optional[List[str]]) -> List[str]:
    """Flatten multi-value CLI tokens, splitting comma-separated ones.

    Both invocation shapes are accepted: ``-f png pdf`` (what the module rule
    emits) and ``-f png,pdf`` (handy receipts).
    """
    return [s.strip() for tok in (raw or []) for s in str(tok).split(",") if s.strip()]


def parse_group_samples(raw: str) -> SampleGroups:
    """Parse the --sample-groups JSON into an ordered group -> samples map.

    Parameters
    ----------
    raw : str
        JSON object mapping group name to a non-empty list of sample ids.

    Returns
    -------
    dict of str to list of str
        Group order and in-group sample order follow the JSON key/array order.

    Raises
    ------
    SystemExit
        When the JSON is not an object of non-empty string lists.
    """
    try:
        data = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise SystemExit(f"--sample-groups is not valid JSON: {exc}") from exc
    if not isinstance(data, dict) or not data:
        raise SystemExit("--sample-groups must be a non-empty JSON object of "
                         "group -> [samples]")
    groups: SampleGroups = {}
    for group, samples in data.items():
        if not isinstance(samples, list) or not samples:
            raise SystemExit(f"--sample-groups[{group!r}] must be a non-empty list")
        groups[str(group)] = [str(s) for s in samples]
    return groups


def parse_color_map(raw: Optional[str], flag: str) -> Dict[str, str]:
    """Parse a JSON color map; None yields an empty map.

    Parameters
    ----------
    raw : str or None
        JSON object name -> #RRGGBB.
    flag : str
        Flag name used in error messages.

    Returns
    -------
    dict of str to str
        Parsed color overrides.
    """
    if not raw:
        return {}
    try:
        data = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise SystemExit(f"{flag} is not valid JSON: {exc}") from exc
    if not isinstance(data, dict):
        raise SystemExit(f"{flag} must be a JSON object of name -> #RRGGBB")
    return {str(k): str(v) for k, v in data.items()}


def load_gene_names(path: Path) -> Dict[str, str]:
    """Load a gene id -> gene name mapping TSV.

    Parameters
    ----------
    path : pathlib.Path
        TSV whose first two columns are gene id and gene name.

    Returns
    -------
    dict of str to str
        Mapping keyed by gene id, including version-stripped aliases.
    """
    table = pd.read_csv(path, sep="\t", dtype=str)
    if table.shape[1] < 2:
        raise SystemExit(f"--gene-names {path} needs at least two columns "
                         "(gene_id, gene_name)")
    id_col, name_col = table.columns[0], table.columns[1]
    mapping: Dict[str, str] = {}
    for gid, name in zip(table[id_col], table[name_col]):
        if pd.isna(gid) or pd.isna(name):
            continue
        gid, name = str(gid).strip(), str(name).strip()
        if not gid or not name:
            continue
        mapping[gid] = name
        mapping.setdefault(gid.split(".")[0], name)
    if not mapping:
        raise SystemExit(f"--gene-names {path} contains no usable rows")
    return mapping


def resolve_sample_columns(columns: pd.Index, samples: List[str]) -> Dict[str, str]:
    """Match requested sample ids to count-matrix columns.

    A column matches when its basename (optionally stripped of a trailing
    .bam) equals the sample id, or when the full column equals the sample id.

    Parameters
    ----------
    columns : pandas.Index
        Count-matrix columns.
    samples : list of str
        Sample ids in display order.

    Returns
    -------
    dict of str to str
        Sample id -> column name.

    Raises
    ------
    ValueError
        When a sample matches zero or several columns.
    """
    by_base: Dict[str, List[str]] = {}
    for col in columns:
        base = os.path.basename(str(col))
        if base.endswith(".bam"):
            base = base[:-4]
        by_base.setdefault(base, []).append(str(col))
        by_base.setdefault(str(col), []).append(str(col))
    resolved: Dict[str, str] = {}
    for sample in samples:
        cands = sorted(set(by_base.get(sample, [])))
        if len(cands) == 1:
            resolved[sample] = cands[0]
        elif not cands:
            raise ValueError(
                f"sample {sample!r} matches no column of the counts table; "
                f"available column basenames include {sorted(by_base)[:8]} ...")
        else:
            raise ValueError(f"sample {sample!r} matches several columns: {cands}")
    return resolved


def aggregate_gene_space(counts: pd.DataFrame, lengths: Optional[pd.Series],
                         gene_names: Optional[Dict[str, str]],
                         ) -> Tuple[pd.DataFrame, Optional[pd.Series]]:
    """Aggregate raw counts into gene-name space, summing merged rows.

    Parameters
    ----------
    counts : pandas.DataFrame
        Raw counts, genes x samples, indexed by gene id.
    lengths : pandas.Series or None
        Gene lengths (bp) aligned to counts.index.
    gene_names : dict of str to str or None
        Gene id -> gene name mapping; None keeps the id space untouched.

    Returns
    -------
    tuple of (pandas.DataFrame, pandas.Series or None)
        Counts (and lengths) summed per gene name; rows without a mapped
        name keep their gene id.
    """
    if gene_names is None:
        return counts, lengths
    def map_id(gid: str) -> str:
        if gid in gene_names:
            return gene_names[gid]
        base = str(gid).split(".")[0]
        return gene_names.get(base, str(gid))
    index = [map_id(str(gid)) for gid in counts.index]
    counts = counts.copy()
    counts.index = pd.Index(index, name="gene_name")
    counts = counts.groupby(level=0).sum()
    if lengths is not None:
        lengths = lengths.copy()
        lengths.index = pd.Index(index, name="gene_name")
        lengths = lengths.groupby(level=0).sum()
    return counts, lengths


def load_counts(path: Path, samples: List[str], gene_names: Optional[Dict[str, str]],
                ) -> Tuple[pd.DataFrame, Optional[pd.Series]]:
    """Load raw counts for the requested samples from a count matrix TSV.

    Parameters
    ----------
    path : pathlib.Path
        Count matrix; '#' comment lines are skipped.
    samples : list of str
        Sample ids to extract, in display order.
    gene_names : dict of str to str or None
        Optional gene id -> name mapping for aggregation into name space.

    Returns
    -------
    tuple of (pandas.DataFrame, pandas.Series or None)
        Raw counts genes x samples and gene lengths (bp) when the table
        carries a Length column, else None.
    """
    table = pd.read_csv(path, sep="\t", comment="#")
    if table.shape[1] < 2:
        raise SystemExit(f"--counts {path} needs a gene column plus sample columns")
    id_col = "Geneid" if "Geneid" in table.columns else table.columns[0]
    resolved = resolve_sample_columns(table.columns, samples)
    counts = table[[resolved[s] for s in samples]].apply(pd.to_numeric, errors="coerce")
    counts.columns = pd.Index(samples, name="sample")
    counts.index = pd.Index(table[id_col].astype(str), name="gene_id")
    lengths: Optional[pd.Series] = None
    if "Length" in table.columns:
        lengths = pd.to_numeric(table["Length"], errors="coerce")
        lengths.index = counts.index
    if counts.isna().any().any():
        bad = counts.index[counts.isna().any(axis=1)][:5].tolist()
        raise SystemExit(f"--counts {path} has non-numeric count values (e.g. {bad})")
    return aggregate_gene_space(counts, lengths, gene_names)


def compute_expression(counts: pd.DataFrame, lengths: Optional[pd.Series],
                       normalize: str) -> pd.DataFrame:
    """Normalize raw counts to a linear CPM or TPM scale.

    Parameters
    ----------
    counts : pandas.DataFrame
        Raw counts genes x samples.
    lengths : pandas.Series or None
        Gene lengths (bp); required for TPM.
    normalize : str
        'cpm' or 'tpm'.

    Returns
    -------
    pandas.DataFrame
        Normalized expression genes x samples, linear scale.

    Raises
    ------
    SystemExit
        When TPM is requested without a Length column.
    """
    lib = counts.sum(axis=0)
    if (lib <= 0).any():
        empty = lib.index[lib <= 0].tolist()
        raise SystemExit(f"samples with zero library size: {empty}")
    if normalize == "cpm":
        return counts.div(lib, axis=1) * 1e6
    if lengths is None or lengths.isna().all():
        raise SystemExit("--normalize tpm needs a Length column in the counts "
                         "table; use --normalize cpm for tables without one")
    rate = counts.div(lengths.replace(0, np.nan), axis=0) * 1e3
    rate = rate.fillna(0.0)
    return rate.div(rate.sum(axis=0), axis=1) * 1e6


def filter_genes(expr: pd.DataFrame, min_expression: float,
                 min_samples: int) -> pd.DataFrame:
    """Keep genes reaching the expression floor in enough samples.

    Parameters
    ----------
    expr : pandas.DataFrame
        Normalized expression genes x samples.
    min_expression : float
        Expression floor in CPM/TPM units.
    min_samples : int
        Number of samples that must reach the floor.

    Returns
    -------
    pandas.DataFrame
        Filtered expression matrix.
    """
    if min_samples < 1 or min_samples > expr.shape[1]:
        raise SystemExit(f"--min-samples {min_samples} must be within 1..{expr.shape[1]}")
    keep = (expr >= min_expression).sum(axis=1) >= min_samples
    filtered = expr.loc[keep]
    if filtered.shape[0] < 10:
        raise SystemExit(f"only {filtered.shape[0]} genes pass --min-expression "
                         f"{min_expression} in >= {min_samples} samples; lower the floor")
    logger.info(f"expression filter: {filtered.shape[0]}/{expr.shape[0]} genes kept "
                f"(>= {min_expression} in >= {min_samples} samples)")
    return filtered


def load_signature_tsv(path: Path) -> pd.DataFrame:
    """Load a numeric gene x state signature TSV.

    Parameters
    ----------
    path : pathlib.Path
        TSV with a gene column followed by one numeric column per state.

    Returns
    -------
    pandas.DataFrame
        Signature matrix genes x states, non-negative values.
    """
    table = pd.read_csv(path, sep="\t", index_col=0)
    if table.shape[1] < 1:
        raise SystemExit(f"--signature {path} needs a gene column plus state columns")
    sig = table.apply(pd.to_numeric, errors="coerce")
    if sig.isna().any().any():
        raise SystemExit(f"--signature {path} has non-numeric values")
    if (sig.values < 0).any():
        raise SystemExit(f"--signature {path} has negative values; the NNLS "
                         "mixture model needs a non-negative signature")
    sig.index = sig.index.astype(str)
    return sig


def load_signature_gmt(path: Path) -> pd.DataFrame:
    """Load a marker-set signature GMT as a binary gene x state matrix.

    Parameters
    ----------
    path : pathlib.Path
        GMT file: set name, description, then member genes per line.

    Returns
    -------
    pandas.DataFrame
        Binary signature (1 = gene is a marker of the state).
    """
    sets: Dict[str, List[str]] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3 or not parts[0]:
                continue
            sets.setdefault(parts[0].strip(), [])
            sets[parts[0].strip()].extend(g.strip() for g in parts[2:] if g.strip())
    if len(sets) < 2:
        raise SystemExit(f"--signature-gmt {path} must define at least two sets "
                         "(one per state)")
    genes = sorted({g for members in sets.values() for g in members})
    sig = pd.DataFrame(0.0, index=pd.Index(genes, name="gene_name"),
                       columns=list(sets.keys()), dtype=float)
    for state, members in sets.items():
        sig.loc[members, state] = 1.0
    return sig


def align_signature(sig: pd.DataFrame, genes: pd.Index,
                    ) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Align signature rows to the expression matrix genes (case-insensitive).

    Parameters
    ----------
    sig : pandas.DataFrame
        Signature matrix genes x states.
    genes : pandas.Index
        Expression matrix genes after filtering.

    Returns
    -------
    tuple of (pandas.DataFrame, dict of str to int)
        Signature restricted to genes present in the expression matrix, and
        per-state count of signature genes not found.

    Raises
    ------
    ValueError
        When a state retains fewer than three signature genes.
    """
    lookup = {}
    for gene in genes:
        lookup.setdefault(str(gene).lower(), str(gene))
    matched = [lookup.get(str(gene).lower()) for gene in sig.index]
    kept = [i for i, hit in enumerate(matched) if hit is not None]
    sub = sig.iloc[kept].copy()
    sub.index = pd.Index([matched[i] for i in kept], name="gene_name")
    aligned = sub.groupby(level=0).max() if kept else pd.DataFrame(
        columns=sig.columns, dtype=float)
    dropped = {}
    for state in sig.columns:
        present = int((aligned[state] > 0).sum())
        dropped[str(state)] = int((sig[state] > 0).sum()) - present
        if present < 3:
            raise ValueError(
                f"state {state!r} keeps only {present} signature genes in the "
                "expression matrix; check the gene id space (--gene-names) or "
                "the signature gene names")
    logger.info("signature aligned: " + ", ".join(
        f"{state}={int((aligned[state] > 0).sum())} genes (dropped {dropped[state]})"
        for state in aligned.columns))
    return aligned, dropped


def estimate_sample_fractions(expr_sig: pd.DataFrame, sig: pd.DataFrame,
                              ) -> Tuple[pd.DataFrame, pd.Series]:
    """Estimate per-sample state fractions by non-negative least squares.

    Solves min_{x >= 0} || S x - y ||^2 per sample on the signature genes and
    normalizes x to sum to one (relative fractions).

    Parameters
    ----------
    expr_sig : pandas.DataFrame
        Expression of the signature genes genes x samples, linear scale.
    sig : pandas.DataFrame
        Aligned signature genes x states.

    Returns
    -------
    tuple of (pandas.DataFrame, pandas.Series)
        Fractions samples x states (rows sum to 1) and per-sample R^2 of the
        fit over the signature genes.
    """
    s_mat = sig.loc[expr_sig.index].values
    fracs = np.zeros((expr_sig.shape[1], sig.shape[1]))
    r2 = np.zeros(expr_sig.shape[1])
    for j in range(expr_sig.shape[1]):
        y = expr_sig.iloc[:, j].values
        x, _ = nnls(s_mat, y)
        total = x.sum()
        fracs[j] = x / total if total > 0 else np.full(sig.shape[1], 1.0 / sig.shape[1])
        yhat = s_mat @ x
        ss_res = float(((y - yhat) ** 2).sum())
        ss_tot = float(((y - y.mean()) ** 2).sum())
        r2[j] = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    fractions = pd.DataFrame(fracs, index=expr_sig.columns, columns=sig.columns)
    fractions.index.name = "sample"
    return fractions, pd.Series(r2, index=expr_sig.columns, name="r2_signature")


def permutation_pvalues(expr_sig: pd.DataFrame, sig: pd.DataFrame,
                        observed_r2: pd.Series, n_perm: int, seed: int,
                        ) -> pd.Series:
    """Empirical p-values for the per-sample fraction fits.

    Each permutation reassigns every signature row to a random gene of the
    filtered expression matrix (without replacement across rows) and refits;
    p = (1 + #{null R^2 >= observed R^2}) / (1 + n_perm).

    Parameters
    ----------
    expr_sig : pandas.DataFrame
        Expression of the signature genes genes x samples.
    sig : pandas.DataFrame
        Aligned signature genes x states.
    observed_r2 : pandas.Series
        Observed per-sample R^2 over the signature genes.
    n_perm : int
        Number of permutations.
    seed : int
        Random seed.

    Returns
    -------
    pandas.Series
        Per-sample empirical p-values.
    """
    pool = expr_sig.shape[0]
    n_rows = sig.shape[0]
    s_mat = sig.values
    rng = np.random.default_rng(seed)
    null_r2 = np.zeros((n_perm, expr_sig.shape[1]))
    for b in range(n_perm):
        drawn = rng.permutation(pool)[:n_rows]
        y_all = expr_sig.values[drawn, :]
        for j in range(expr_sig.shape[1]):
            y = y_all[:, j]
            x, _ = nnls(s_mat, y)
            yhat = s_mat @ x
            ss_res = float(((y - yhat) ** 2).sum())
            ss_tot = float(((y - y.mean()) ** 2).sum())
            null_r2[b, j] = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    obs = observed_r2.values[None, :]
    pvals = (1.0 + (null_r2 >= obs).sum(axis=0)) / (1.0 + n_perm)
    return pd.Series(pvals, index=observed_r2.index, name="p_value")


def recover_state_profiles(expr: pd.DataFrame, fractions: pd.DataFrame,
                           ) -> Tuple[pd.DataFrame, pd.Series, pd.Series]:
    """Recover per-state expression profiles by mixture inversion.

    For each gene solves min_{e >= 0} || F^T e - y ||^2 where F holds the
    estimated state fractions (states x samples, columns sum to 1), i.e. the
    gene's expression at each pure state pole.

    Parameters
    ----------
    expr : pandas.DataFrame
        Filtered normalized expression genes x samples, linear scale.
    fractions : pandas.DataFrame
        Estimated fractions samples x states.

    Returns
    -------
    tuple of (pandas.DataFrame, pandas.Series, pandas.Series)
        State profiles genes x states, per-gene R^2 across samples, and
        per-sample R^2 across all genes.
    """
    f_mat = fractions.values.T
    y_all = expr.values
    e_all = np.zeros((expr.shape[0], fractions.shape[1]))
    for i in range(expr.shape[0]):
        e_all[i], _ = nnls(f_mat.T, y_all[i])
    fitted = e_all @ f_mat
    ss_res = ((y_all - fitted) ** 2).sum(axis=1)
    y_bar = y_all.mean(axis=1, keepdims=True)
    ss_tot = ((y_all - y_bar) ** 2).sum(axis=1)
    r2 = pd.Series(np.where(ss_tot > 0, 1.0 - ss_res / ss_tot, np.nan),
                   index=expr.index, name="fit_r2")
    ss_res_s = ((y_all - fitted) ** 2).sum(axis=0)
    ss_tot_s = ((y_all - y_all.mean(axis=0, keepdims=True)) ** 2).sum(axis=0)
    sample_r2 = pd.Series(np.where(ss_tot_s > 0, 1.0 - ss_res_s / ss_tot_s, np.nan),
                          index=expr.columns, name="r2_all")
    states = pd.DataFrame(e_all, index=expr.index, columns=fractions.columns)
    return states, r2, sample_r2


def recover_group_profiles(expr: pd.DataFrame, fractions: pd.DataFrame,
                           sample_groups: SampleGroups) -> pd.DataFrame:
    """Recover per-group state profiles from each group's samples alone.

    Parameters
    ----------
    expr : pandas.DataFrame
        Filtered normalized expression genes x samples.
    fractions : pandas.DataFrame
        Estimated fractions samples x states.
    sample_groups : dict of str to list of str
        Group -> samples.

    Returns
    -------
    pandas.DataFrame
        Genes x (group . state) columns, linear scale. With exactly as many
        samples as states the fit is exact (zero residual degrees of freedom).
    """
    columns: Dict[str, np.ndarray] = {}
    for group, samples in sample_groups.items():
        f_mat = fractions.loc[samples].values.T
        e_all = np.zeros((expr.shape[0], fractions.shape[1]))
        y_all = expr[samples].values
        for i in range(expr.shape[0]):
            e_all[i], _ = nnls(f_mat.T, y_all[i])
        for k, state in enumerate(fractions.columns):
            columns[f"{group}.{state}"] = e_all[:, k]
    out = pd.DataFrame(columns, index=expr.index)
    out.index.name = expr.index.name or "gene_name"
    return out


def log2_contrast(states: pd.DataFrame, state1: str, state2: str) -> pd.Series:
    """log2 fold change between two state columns; NA where either is zero.

    Parameters
    ----------
    states : pandas.DataFrame
        Table carrying one column per state.
    state1, state2 : str
        Column names to contrast.

    Returns
    -------
    pandas.Series
        log2(state1 / state2), NaN when either value is zero.
    """
    a, b = states[state1].astype(float), states[state2].astype(float)
    ratio = pd.Series(np.nan, index=states.index, dtype=float)
    valid = (a > 0) & (b > 0)
    ratio[valid] = np.log2(a[valid] / b[valid])
    return ratio


def build_contrast_table(states: pd.DataFrame, r2: pd.Series, expr: pd.DataFrame,
                         state1: str, state2: str) -> pd.DataFrame:
    """Assemble the sorted global state-contrast table.

    Parameters
    ----------
    states : pandas.DataFrame
        State profiles genes x states.
    r2 : pandas.Series
        Per-gene fit R^2.
    expr : pandas.DataFrame
        Filtered normalized expression genes x samples.
    state1, state2 : str
        Contrasted states (numerator, denominator).

    Returns
    -------
    pandas.DataFrame
        Per-gene state values, mean expression, contrast and fit R^2, sorted
        by descending contrast.
    """
    table = pd.DataFrame(index=states.index)
    table.index.name = states.index.name or "gene_name"
    table[state1] = states[state1]
    table[state2] = states[state2]
    table["mean_expr"] = expr.mean(axis=1)
    table[f"log2fc_{state1}_vs_{state2}"] = log2_contrast(states, state1, state2)
    table["fit_r2"] = r2
    return table.sort_values(f"log2fc_{state1}_vs_{state2}", ascending=False,
                             na_position="last")


def write_table(table: pd.DataFrame, path: Path) -> None:
    """Write a TSV, keeping the index as the leading gene column."""
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t")


def scaled_fonts(base: float) -> Dict[str, float]:
    """Scale font roles proportionally from a base size.

    Parameters
    ----------
    base : float
        Base font size in pt (tick/label role).

    Returns
    -------
    dict of str to float
        Font sizes for title/label/tick/small/annot roles.
    """
    return {"title": base * 1.2, "label": base, "tick": base * 0.85,
            "small": base * 0.75, "annot": base * 0.7}


def state_palette(states: Sequence[str], overrides: Dict[str, str]) -> Dict[str, str]:
    """Resolve state colors, overriding the fallback palette.

    Parameters
    ----------
    states : sequence of str
        State names in signature order.
    overrides : dict of str to str
        User-provided name -> color map.

    Returns
    -------
    dict of str to str
        State name -> resolved color.
    """
    return {s: overrides.get(s, FALLBACK_STATE_COLORS[i % len(FALLBACK_STATE_COLORS)])
            for i, s in enumerate(states)}


def marker_genes_per_state(sig: pd.DataFrame) -> Dict[str, List[str]]:
    """Select each state's marker genes from the aligned signature.

    A gene marks the states whose signature value equals the row maximum and
    is positive.

    Parameters
    ----------
    sig : pandas.DataFrame
        Aligned signature genes x states.

    Returns
    -------
    dict of str to list of str
        State name -> marker genes.
    """
    row_max = sig.max(axis=1)
    return {state: sig.index[(sig[state] > 0) & (sig[state] >= row_max)].tolist()
            for state in sig.columns}


def draw_fraction_bars(ax, fractions: pd.DataFrame, sample_groups: SampleGroups,
                       colors: Dict[str, str], fonts: Dict[str, float]) -> None:
    """Draw stacked per-sample state fractions with a group strip below."""
    states = list(fractions.columns)
    samples = [s for group in sample_groups.values() for s in group]
    bottom = np.zeros(len(samples))
    x = np.arange(len(samples), dtype=float)
    for state in states:
        values = fractions.loc[samples, state].values
        ax.bar(x, values, bottom=bottom, color=colors[state], label=state,
               width=0.72, edgecolor="white", linewidth=0.5)
        bottom += values
    ax.set_xticks(x)
    ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=fonts["tick"])
    ax.set_ylabel("estimated fraction", fontsize=fonts["label"])
    ax.set_ylim(0, 1.05)
    ax.set_title("per-sample state fractions", fontsize=fonts["title"])
    ax.legend(fontsize=fonts["small"], frameon=False, loc="upper right")
    pos = 0
    for group, members in sample_groups.items():
        width = len(members)
        ax.axvspan(pos - 0.5, pos + width - 0.5, color="#000000", alpha=0.045,
                   zorder=0)
        ax.text(pos + width / 2 - 0.5, -0.32, group, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=fonts["small"])
        pos += width
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def draw_state_heatmap(ax, group_states: pd.DataFrame, contrast: pd.DataFrame,
                       states: Sequence[str], top_genes: int, min_fit_r2: float,
                       fonts: Dict[str, float]):
    """Draw a row z-scored heatmap of group x state profiles for top genes.

    Rows come from the contrast extremes per state; when at least twice
    top_genes genes pass the min_fit_r2 display gate the selection is
    restricted to them, so unidentifiable pole estimates do not crowd out
    well-fitted genes. Returns the heatmap image handle for the colorbar.
    """
    contrast_col = [c for c in contrast.columns if c.startswith("log2fc_")][0]
    ranked = contrast
    if "fit_r2" in contrast.columns:
        gated = contrast[contrast["fit_r2"] >= min_fit_r2]
        if gated.shape[0] >= 2 * top_genes:
            ranked = gated
    top_up = ranked.index[:top_genes]
    top_down = ranked.index[-top_genes:]
    genes = list(dict.fromkeys(list(top_up) + list(top_down)))
    values = group_states.loc[genes]
    log_values = np.log2(values + 1.0)
    z = log_values.sub(log_values.mean(axis=1), axis=0).div(
        log_values.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    image = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(z.shape[1]))
    ax.set_xticklabels(z.columns, rotation=45, ha="right", fontsize=fonts["tick"])
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=fonts["small"])
    ax.set_title(f"state profiles (row z of log2 expression); top {top_genes} "
                 f"genes per state by {contrast_col}", fontsize=fonts["title"] * 0.85)
    ax.grid(False)
    return image


def draw_marker_qc(ax, expr: pd.DataFrame, sig: pd.DataFrame,
                   sample_groups: SampleGroups, colors: Dict[str, str],
                   fonts: Dict[str, float]) -> None:
    """Draw per-sample mean log2 expression of each state's marker genes."""
    markers = marker_genes_per_state(sig)
    samples = [s for group in sample_groups.values() for s in group]
    x = np.arange(len(samples), dtype=float)
    width = 0.8 / len(markers)
    for i, (state, genes) in enumerate(markers.items()):
        values = np.log2(expr.loc[genes, samples] + 1.0).mean(axis=0).values
        ax.bar(x + (i - (len(markers) - 1) / 2) * width, values, width=width,
               color=colors[state], label=state)
    ax.set_xticks(x)
    ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=fonts["tick"])
    ax.set_ylabel("mean log2(normalized expr + 1)", fontsize=fonts["label"])
    ax.set_title("signature marker expression per sample", fontsize=fonts["title"])
    ax.legend(fontsize=fonts["small"], frameon=False)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def save_figure(fig, out_dir: Path, basename: str,
                formats: Optional[List[str]], dpi: int) -> List[Path]:
    """Save a figure in every requested format.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to save.
    out_dir : pathlib.Path
        Output directory.
    basename : str
        File basename without extension.
    formats : list of str or None
        Output formats; None means ['png'].
    dpi : int
        Raster resolution for bitmap formats.

    Returns
    -------
    list of pathlib.Path
        Written file paths.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    written: List[Path] = []
    for fmt in (formats or ["png"]):
        path = out_dir / f"{basename}.{fmt}"
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        written.append(path)
    return written


def draw_figures(out_dir: Path, basename: str, formats: List[str], dpi: int,
                 font_size: float, expr: pd.DataFrame, sig: pd.DataFrame,
                 sample_groups: SampleGroups, fractions: pd.DataFrame,
                 group_states: pd.DataFrame, contrast: pd.DataFrame,
                 states: Sequence[str], top_genes: int, min_fit_r2: float,
                 group_colors: Dict[str, str],
                 state_colors: Dict[str, str]) -> List[Path]:
    """Render the three module figures and return their file paths.

    Parameters
    ----------
    out_dir : pathlib.Path
        Output directory.
    basename : str, formats : list of str, dpi : int, font_size : float
        Presentation parameters.
    expr : pandas.DataFrame
        Filtered normalized expression genes x samples.
    sig : pandas.DataFrame
        Aligned signature genes x states.
    sample_groups : dict of str to list of str
        Group -> samples.
    fractions : pandas.DataFrame
        Fractions samples x states.
    group_states : pandas.DataFrame
        Per-group state profiles genes x (group . state).
    contrast : pandas.DataFrame
        Global state-contrast table.
    states : sequence of str
        State names in signature order.
    top_genes : int
        Genes per state in the heatmap.
    group_colors, state_colors : dict of str to str
        Color overrides.

    Returns
    -------
    list of pathlib.Path
        Written figure files across all formats.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fonts = scaled_fonts(font_size)
    colors = state_palette(states, state_colors)
    _ = group_colors
    written: List[Path] = []

    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    draw_fraction_bars(ax, fractions, sample_groups, colors, fonts)
    fig.tight_layout()
    written += save_figure(fig, out_dir, f"{basename}_fractions", formats, dpi)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.5, max(4.0, 0.22 * (2 * top_genes) + 1.6)))
    image = draw_state_heatmap(ax, group_states, contrast, states, top_genes,
                               min_fit_r2, fonts)
    fig.colorbar(image, ax=ax, shrink=0.6, label="row z-score")
    fig.tight_layout()
    written += save_figure(fig, out_dir, f"{basename}_state_heatmap", formats, dpi)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    draw_marker_qc(ax, expr, sig, sample_groups, colors, fonts)
    fig.tight_layout()
    written += save_figure(fig, out_dir, f"{basename}_markers", formats, dpi)
    plt.close(fig)
    return written


def run_deconvolution(expr: pd.DataFrame, sig: pd.DataFrame,
                      sample_groups: SampleGroups, n_perm: int, seed: int,
                      ) -> Dict[str, object]:
    """Run the fraction estimation and state-profile recovery stages.

    Parameters
    ----------
    expr : pandas.DataFrame
        Filtered normalized expression genes x samples.
    sig : pandas.DataFrame
        Aligned signature genes x states.
    sample_groups : dict of str to list of str
        Group -> samples.
    n_perm : int
        Permutations for fraction p-values (0 skips).
    seed : int
        Random seed for the permutation null.

    Returns
    -------
    dict of str to object
        fractions, fractions_r2, p_values, states, gene_r2, group_states.
    """
    expr_sig = expr.loc[sig.index]
    fractions, sig_r2 = estimate_sample_fractions(expr_sig, sig)
    p_values = (permutation_pvalues(expr, sig, sig_r2, n_perm, seed)
                if n_perm > 0 else pd.Series(np.nan, index=sig_r2.index, name="p_value"))
    states, gene_r2, sample_r2_all = recover_state_profiles(expr, fractions)
    group_states = recover_group_profiles(expr, fractions, sample_groups)
    cond = np.linalg.cond(fractions.values.T)
    logger.info(f"fraction matrix condition number: {cond:.2f}")
    return {"fractions": fractions, "sig_r2": sig_r2, "p_values": p_values,
            "states": states, "gene_r2": gene_r2, "sample_r2_all": sample_r2_all,
            "group_states": group_states}


def write_outputs(out_dir: Path, results: Dict[str, object],
                  sample_groups: SampleGroups,
                  state1: str, state2: str, contrast: pd.DataFrame) -> None:
    """Write the module tables.

    Parameters
    ----------
    out_dir : pathlib.Path
        Output directory.
    results : dict of str to object
        run_deconvolution results.
    sample_groups : dict of str to list of str
        Group -> samples.
    state1, state2 : str
        States contrasted in the contrast tables (numerator, denominator).
    contrast : pandas.DataFrame
        Global state-contrast table.
    """
    fractions: pd.DataFrame = results["fractions"]
    group_of = {s: group for group, members in sample_groups.items() for s in members}
    frac_table = fractions.copy()
    frac_table.insert(0, "group", [group_of[s] for s in frac_table.index])
    frac_table["r2_signature"] = results["sig_r2"]
    frac_table["r2_all"] = results["sample_r2_all"]
    frac_table["p_value"] = results["p_values"]
    frac_table.index.name = "sample"
    write_table(frac_table, out_dir / "fractions.tsv")

    state_table = results["states"].copy()
    state_table["fit_r2"] = results["gene_r2"]
    write_table(state_table, out_dir / "state_expression.tsv")
    write_table(results["group_states"], out_dir / "state_group_expression.tsv")

    write_table(contrast, out_dir / "state_contrast.tsv")
    group_contrast = pd.DataFrame(index=results["group_states"].index)
    group_contrast.index.name = results["group_states"].index.name
    for group in sample_groups:
        group_contrast[f"log2fc_{state1}_vs_{state2}_{group}"] = log2_contrast(
            results["group_states"], f"{group}.{state1}", f"{group}.{state2}")
    write_table(group_contrast, out_dir / "state_group_contrast.tsv")


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Parse arguments, run the deconvolution, write tables and figures."""
    global logger
    args = parse_args(argv)
    if args.log is not None:
        args.log.parent.mkdir(parents=True, exist_ok=True)
    logger = setup_logger("ExpressionDeconvolution",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if (args.signature is None) == (args.signature_gmt is None):
        raise SystemExit("pass exactly one of --signature / --signature-gmt")
    sample_groups = parse_group_samples(args.sample_groups)
    exclude = set(flatten_tags(args.exclude))
    sample_groups = {g: [s for s in members if s not in exclude]
                     for g, members in sample_groups.items()}
    sample_groups = {g: members for g, members in sample_groups.items() if members}
    gene_names = load_gene_names(args.gene_names) if args.gene_names else None
    counts, lengths = load_counts(args.counts,
                                  [s for members in sample_groups.values() for s in members],
                                  gene_names)
    expr = filter_genes(compute_expression(counts, lengths, args.normalize),
                        args.min_expression, args.min_samples)
    sig_raw = (load_signature_tsv(args.signature) if args.signature
               else load_signature_gmt(args.signature_gmt))
    sig, dropped = align_signature(sig_raw, expr.index)
    results = run_deconvolution(expr, sig, sample_groups, args.permutations, args.seed)
    state1, state2 = list(sig.columns)[0], list(sig.columns)[1]
    contrast = build_contrast_table(results["states"], results["gene_r2"], expr,
                                    state1, state2)
    write_outputs(args.out_dir, results, sample_groups, state1, state2, contrast)
    figures = draw_figures(args.out_dir, args.basename, flatten_tags(args.formats),
                           args.dpi, args.font_size, expr, sig, sample_groups,
                           results["fractions"], results["group_states"],
                           contrast,
                           list(sig.columns), args.top_genes, args.min_fit_r2,
                           parse_color_map(args.group_colors, "--group-colors"),
                           parse_color_map(args.state_colors, "--state-colors"))
    logger.info(f"done: tables in {args.out_dir}, figures: "
                f"{[str(p) for p in figures]}")


if __name__ == "__main__":
    main()
