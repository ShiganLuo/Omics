#!/usr/bin/env python
"""Replication-load / fork-protection / damage-response overview figure.

Builds a two-part figure from raw TEcount gene+TE count matrices:

- Panel A: module-score heatmap (per-gene z of log2-CPM, module mean).
  Modules come from the species' GMT in file order (Reactome + MSigDB
  Hallmark, human/mouse matched, see replication_stress_{human,mouse}.gmt):
  replication-stress response arm ATR activation -> Fanconi/fork
  protection -> translesion synthesis -> HRR/fork restart; damage arm
  DSB response + p53 pathway; proliferation load (E2F targets) as
  confound control. Z-scores are computed within species.
- Panels B/C: TE reads fraction (%) vs ATR-activation z (B) and vs
  p53-pathway z (C).

Inputs are raw artifacts only (TEcount_name matrices + the raw-file row mask
that separates gene rows from TE rows); all derived values are computed here.
Pass --quant tpm to score modules on the precomputed gene TPM tables
(function/{species}/gsva/expression_tpm.tsv) instead of CPM; output then
lands in replication_stress/tpm_version/.

Notes
-----
No dataset identity (sample names, group lists, column layouts, exclusion
lists) is built in; everything dataset-specific arrives on the CLI. To
reproduce the delivered thesis overview figure exactly, pass the groups TSV
whose row order sets the column order and ``-e TLSC2`` (TLSC2 is an
RNA-degradation library artifact, long-gene bias, see thesis figure S1).

Command line
------------
Paths carry no built-in defaults: pass them explicitly (the Omics
ReplicationStress module wires every path from its config). Without the
direct flags the legacy dataset layout resolves from --root:

    -r/--root            dataset root (raw.json, counts/, function/)
    -c/--counts-dir      TEtranscripts dir (<root>/counts/TEtranscripts)
    -g/--geneset-dir     directory holding replication_stress_{mouse,human}.gmt
    -G/--geneset         TAG=PATH GMT for an arbitrary species tag
                         (repeatable; overrides --geneset-dir for TAG)
    --geneset-mouse      explicit replication_stress_mouse.gmt (alias of
                         -G GRCm39=PATH)
    --geneset-human      explicit replication_stress_human.gmt (alias of
                         -G GRCh38=PATH)
    -s/--species         species tags to score; multi-value or
                         comma-separated (default: GRCm39 GRCh38)
    -m/--groups          sample<TAB>group TSV; row order drives column
                         order
    -a/--group-samples   JSON object group -> sample list (config-native
                         shape of sample_params.sample_groups); group key
                         order drives column order. Mutually exclusive
                         with -m/--groups. Without either, groups and
                         column order are derived from <root>/raw.json
                         sample_groups
    -e/--exclude         samples to drop; multi-value or comma-separated;
                         omit the flag (or pass no values) to keep all
    -o/--out-dir         output dir (<root>/function/replication_stress[/tpm_version])
    -b/--basename        figure basename (default replication_stress_overview)
    -f/--formats         figure formats (png pdf svg eps)
    -d/--dpi             raster dpi for png (300)
    -q/--quant           cpm (default, or $RS_QUANT) or tpm
    -H/--heatmap-columns heatmap column unit: per-sample z (samples) or
                         per-group mean z across replicates (groups)
    -O/--ordering        comma-separated group order for the ATR ordering
                         check; omitted = no ordering check
    -C/--group-colors    JSON object mapping group -> color, overriding the
                         built-in palette entries
    -S/--sample-source   JSON object source-label -> sample list; scatter
                         markers + legend distinguish data provenance
                         (label order = marker/legend order)
    -z/--font-size       base font size in pt (tick/label text role = 1.00);
                         all text roles scale proportionally (default 15)
    -R/--column-order    explicit column order: group names in groups mode,
                         sample names in samples mode (multi-value or
                         comma-separated); orders species blocks too, omit
                         = source order
"""
from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.artist import Artist
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger(__name__)

QUANT = os.environ.get("RS_QUANT", "cpm")

GroupsMap = Dict[str, str]
ModuleGenes = Dict[str, List[str]]
RobRow = Dict[str, Any]
SpeciesData = Dict[str, Any]

GENESET_FILES = {"GRCm39": "replication_stress_mouse.gmt", "GRCh38": "replication_stress_human.gmt"}
B_MODULE = "ATR activation (Reactome)"
C_MODULE = "p53 pathway (Hallmark)"
PANEL_MODULES = [B_MODULE, C_MODULE]
PANEL_DESIGN = [
    (B_MODULE, "ATR / replication-stress\nresponse (z)"),
    (C_MODULE, "p53 pathway\n(Hallmark, z)"),
]
SPECIES_DISPLAY = {"GRCm39": "Mus musculus", "GRCh38": "Homo sapiens"}
SPECIES_TAG = {"GRCm39": "mouse", "GRCh38": "human"}
GROUP_COLORS = {
    "mFibroblasts": "#7f7f7f", "hFibroblasts": "#bdbdbd",
    "mFibroblast": "#7f7f7f", "hFibroblast": "#bdbdbd",
    "mESC": "#1f77b4", "hESC": "#1f77b4", "prEpiSC": "#9ecae1",
    "TLSC": "#2ca02c", "ciTotiSC": "#d62728",
    "ci8CLC": "#ff7f0e", "hTBLC": "#d62728",
}
FALLBACK_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd",
                   "#8c564b", "#e377c2", "#17becf", "#bcbd22"]
MARKERS = ["o", "^", "s", "D", "v", "P", "X"]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments.

    Path arguments carry no built-in defaults; ``--root`` only resolves the
    legacy layout for the flags left unset. No dataset identity (samples,
    groups, layouts, exclusions) has a built-in default either.

    Parameters
    ----------
    argv : list of str or None
        Argument vector; ``None`` reads ``sys.argv[1:]``.

    Returns
    -------
    argparse.Namespace
        Parsed arguments (paths as :class:`pathlib.Path`).
    """
    p = argparse.ArgumentParser(
        description="Replication-stress / damage-response module-score overview figure.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-r", "--root", type=Path, default=None,
                   help="dataset root holding raw.json, counts/ and function/ "
                        "(legacy layouts; the direct flags override it)")
    p.add_argument("-c", "--counts-dir", type=Path, default=None,
                   help="TEtranscripts counts dir (default: <root>/counts/TEtranscripts)")
    p.add_argument("-g", "--geneset-dir", type=Path, default=None,
                   help="directory with replication_stress_{mouse,human}.gmt "
                        "(used when no explicit per-species GMT is given)")
    p.add_argument("-G", "--geneset", action="append", default=None, metavar="TAG=PATH",
                   help="GMT file for species tag TAG (repeatable); overrides "
                        "--geneset-dir for that tag")
    p.add_argument("--geneset-mouse", type=Path, default=None,
                   help="explicit replication_stress_mouse.gmt; alias of "
                        "-G GRCm39=PATH")
    p.add_argument("--geneset-human", type=Path, default=None,
                   help="explicit replication_stress_human.gmt; alias of "
                        "-G GRCh38=PATH")
    p.add_argument("-s", "--species", nargs="+", default=["GRCm39", "GRCh38"],
                   help="species tags to score (multi-value or comma-separated)")
    p.add_argument("-m", "--groups", type=Path, default=None, metavar="TSV",
                   help="sample<TAB>group mapping TSV (row order = column order)")
    p.add_argument("-a", "--group-samples", default=None, metavar="JSON",
                   help="JSON object group -> sample list (config-native shape); "
                        "mutually exclusive with --groups")
    p.add_argument("-e", "--exclude", nargs="*", default=None,
                   help="samples to drop (multi-value or comma-separated); "
                        "omit the flag or pass no values to keep all")
    p.add_argument("-o", "--out-dir", type=Path, default=None,
                   help="output dir (default: <root>/function/replication_stress)")
    p.add_argument("-b", "--basename", default="replication_stress_overview",
                   help="figure file basename, extension per --formats")
    p.add_argument("-f", "--formats", nargs="+", default=["png", "pdf"],
                   choices=["png", "pdf", "svg", "eps"], help="figure output formats")
    p.add_argument("-d", "--dpi", type=int, default=300, help="raster dpi for png")
    p.add_argument("-q", "--quant", default=QUANT, choices=["cpm", "tpm"],
                   help="expression quantification used for module scores")
    p.add_argument("-H", "--heatmap-columns", default="samples",
                   choices=["samples", "groups"],
                   help="heatmap column unit: per-sample z or per-group mean z")
    p.add_argument("-O", "--ordering", default=None,
                   help="comma-separated group order for the ATR ordering check; "
                        "omitted = no ordering check")
    p.add_argument("-C", "--group-colors", default=None, metavar="JSON",
                   help="JSON object of group->color overriding the built-in palette")
    p.add_argument("-S", "--sample-source", default=None, metavar="JSON",
                   help="JSON object source-label -> sample list; scatter markers "
                        "and legend then distinguish data provenance instead of "
                        "species (labels become legend entries)")
    p.add_argument("-z", "--font-size", type=float, default=15.0,
                   help="base font size in pt for tick/label text; every text "
                        "role scales proportionally (default 15)")
    p.add_argument("-R", "--column-order", nargs="*", default=None,
                   help="explicit column order (group names in groups mode, sample "
                        "names in samples mode); omit to keep source order")
    return p.parse_args(argv)


def resolve_paths(args: argparse.Namespace) -> Tuple[Path, Path]:
    """Resolve counts dir and output dir from the direct flags or --root layout.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments.

    Returns
    -------
    tuple of (pathlib.Path, pathlib.Path)
        (counts_dir, out_dir); the tpm quantification appends the
        ``tpm_version`` subdir when --out-dir was not given explicitly.

    Raises
    ------
    SystemExit
        When a required path cannot be resolved without --root.
    """
    counts_dir = args.counts_dir
    if counts_dir is None:
        if args.root is None:
            raise SystemExit("--counts-dir is required when --root is not given")
        counts_dir = args.root / "counts" / "TEtranscripts"
    out_dir = args.out_dir
    if out_dir is None:
        if args.root is None:
            raise SystemExit("--out-dir is required when --root is not given")
        out_dir = args.root / "function" / "replication_stress"
    if args.quant == "tpm" and args.out_dir is None:
        out_dir = out_dir / "tpm_version"
    return counts_dir, out_dir


def flatten_tags(raw: list[str] | None) -> list[str]:
    """Flatten multi-value CLI tokens, splitting comma-separated ones.

    Both invocation shapes are accepted for convenience: ``-s GRCm39 GRCh38``
    (what the module rule emits) and ``-s GRCm39,GRCh38`` (legacy receipts).
    """
    return [s.strip() for tok in (raw or []) for s in str(tok).split(",") if s.strip()]


def parse_exclusions(raw: list[str] | None) -> Set[str]:
    """Parse --exclude values; unset or empty keeps every sample."""
    return set(flatten_tags(raw))


def parse_species(raw: list[str]) -> list[str]:
    """Parse --species values into a non-empty ordered tag list."""
    species_list = flatten_tags(raw)
    if not species_list:
        raise ValueError("--species resolved to an empty list")
    return species_list


def parse_ordering(raw: str | None) -> list[str] | None:
    """Parse the --ordering CSV; ``None`` disables the ordering check."""
    if not raw:
        return None
    return [g.strip() for g in raw.split(",") if g.strip()]


def parse_geneset_overrides(raw: list[str] | None,
                            args: argparse.Namespace) -> Dict[str, Path]:
    """Build the species tag -> GMT map from --geneset/--geneset-{mouse,human}.

    The --geneset-mouse/--geneset-human flags are convenience aliases of
    ``-G GRCm39=PATH`` / ``-G GRCh38=PATH`` and win on conflict.
    """
    overrides: Dict[str, Path] = {}
    for item in raw or []:
        tag, sep, path = item.partition("=")
        if not sep or not tag or not path:
            raise SystemExit(f"--geneset expects TAG=PATH, got: {item!r}")
        overrides[tag] = Path(path)
    if args.geneset_mouse is not None:
        overrides["GRCm39"] = args.geneset_mouse
    if args.geneset_human is not None:
        overrides["GRCh38"] = args.geneset_human
    return overrides


def parse_group_colors(raw: str | None) -> Dict[str, str]:
    """Parse the --group-colors JSON object of group -> color."""
    if not raw:
        return {}
    try:
        colors = json.loads(raw)
    except json.JSONDecodeError as e:
        raise SystemExit(f"--group-colors must be a JSON object of group->color: {e}")
    if not isinstance(colors, dict):
        raise SystemExit("--group-colors must be a JSON object of group->color")
    return {str(k): str(v) for k, v in colors.items()}


def load_counts(species: str, counts_dir: Path) -> pd.DataFrame:
    """Load the gene-symbol TEcount matrix with TE rows kept as-is.

    Parameters
    ----------
    species : str
        Species tag matching a subdirectory of ``counts_dir`` (e.g. GRCm39).
    counts_dir : pathlib.Path
        Directory holding ``{species}/{species}_TEcount_name.tsv`` (gene-symbol
        rows) and the raw ``{species}/{species}_TEcount.tsv`` used as the row
        mask that separates gene rows from TE rows.

    Returns
    -------
    pandas.DataFrame
        Raw counts, index = gene symbol or TE id (``name:family:class``),
        columns = samples.
    """
    name_path = counts_dir / species / f"{species}_TEcount_name.tsv"
    raw_path = counts_dir / species / f"{species}_TEcount.tsv"
    df = pd.read_csv(name_path, sep="\t", index_col=0)
    mask = pd.read_csv(raw_path, sep="\t", usecols=[0]).iloc[:, 0].astype(str)
    if len(mask) != len(df):
        raise ValueError(f"row-count mismatch: {name_path} vs {raw_path}")
    df.index = [
        raw_id if ":" in raw_id else sym
        for raw_id, sym in zip(mask, df.index.astype(str))
    ]
    log.info(f"{species}: {df.shape[0]} rows x {df.shape[1]} samples")
    return df


def load_groups_tsv(path: Path) -> GroupsMap:
    """Read a ``sample<TAB>group`` mapping TSV, preserving file order.

    Parameters
    ----------
    path : pathlib.Path
        Two-column TSV; blank lines, ``#`` comments and a leading
        ``sample<TAB>group`` header row are skipped.

    Returns
    -------
    dict of str to str
        Sample -> group, in file order (file order drives heatmap column
        order when --heatmap-columns groups is used).
    """
    groups: GroupsMap = {}
    lines = [ln for ln in path.read_text().splitlines()
             if ln.strip() and not ln.startswith("#")]
    if lines:
        head = [f.strip().lower() for f in lines[0].split("\t")[:2]]
        if len(head) == 2 and head[0] == "sample" and head[1] in {"group", "groups"}:
            lines = lines[1:]
    for line in lines:
        parts = line.split("\t")
        if len(parts) < 2 or not parts[0].strip() or not parts[1].strip():
            raise ValueError(f"{path}: malformed line (need sample<TAB>group): {line!r}")
        groups[parts[0].strip()] = parts[1].strip()
    if not groups:
        raise ValueError(f"{path}: no sample->group rows parsed")
    return groups


def parse_group_samples(raw: str | None) -> Dict[str, List[str]] | None:
    """Parse the --group-samples JSON object of group -> sample list."""
    if not raw:
        return None
    try:
        grouped = json.loads(raw)
    except json.JSONDecodeError as e:
        raise SystemExit(f"--group-samples must be a JSON object of group->sample list: {e}")
    if not isinstance(grouped, dict):
        raise SystemExit("--group-samples must be a JSON object of group->sample list")
    return {str(g): ([lst] if isinstance(lst, str) else [str(s) for s in lst])
            for g, lst in grouped.items()}


def groups_from_mapping(grouped: Dict[str, list[str]],
                        samples: list[str]) -> Tuple[pd.Series, list[str]]:
    """Build sample -> group and column order from a group -> sample-list mapping.

    Group order follows the mapping's key order and within-group order
    follows each sample list. Samples absent from the mapping keep their
    matrix column order and fall back to their name with trailing digits
    stripped as group.

    Parameters
    ----------
    grouped : dict of str to list of str
        Group -> sample list (e.g. sample_params.sample_groups).
    samples : list of str
        Count-matrix sample columns.

    Returns
    -------
    tuple of (pandas.Series, list of str)
        Sample -> group series and the column order.
    """
    sample_set = set(samples)
    groups: GroupsMap = {}
    order: list[str] = []
    for grp, lst in grouped.items():
        for s in lst:
            if s in sample_set and s not in groups:
                groups[s] = grp
                order.append(s)
    for s in samples:
        if s not in groups:
            groups[s] = str(s).rstrip("0123456789")
            order.append(s)
    return pd.Series(groups), order


def groups_from_raw_json(root: Path, samples: list[str]) -> Tuple[pd.Series, list[str]]:
    """Derive sample -> group and column order from <root>/raw.json sample_groups.

    Delegates to :func:`groups_from_mapping` with the raw.json mapping.

    Parameters
    ----------
    root : pathlib.Path
        Dataset root holding ``raw.json``.
    samples : list of str
        Count-matrix sample columns.

    Returns
    -------
    tuple of (pandas.Series, list of str)
        Sample -> group series and the column order.
    """
    raw = json.loads((root / "raw.json").read_text())
    grouped: Dict[str, list[str]] = {
        g: [str(s) for s in lst]
        for g, lst in raw["sample_params"]["sample_groups"].items()
    }
    return groups_from_mapping(grouped, samples)


def resolve_sample_groups(species: str, samples: list[str],
                          groups_map: GroupsMap | None,
                          grouped: Dict[str, List[str]] | None,
                          root: Path | None) -> Tuple[pd.Series, list[str]]:
    """Resolve sample -> group and column order from the groups TSV, the
    --group-samples mapping, or raw.json (first source that is present).

    Parameters
    ----------
    species : str
        Reporting tag for error messages.
    samples : list of str
        Count-matrix sample columns.
    groups_map : dict of str to str or None
        Mapping parsed from the --groups TSV.
    grouped : dict of str to list of str or None
        Group -> sample list from --group-samples (empty dict = absent).
    root : pathlib.Path or None
        Dataset root for the raw.json fallback.

    Returns
    -------
    tuple of (pandas.Series, list of str)
        Sample -> group series restricted to, and ordered by, the column
        order (groups TSV row order, mapping key order, or raw.json order).

    Raises
    ------
    ValueError
        When an explicit group source misses a matrix sample.
    """
    if groups_map is not None:
        missing = [s for s in samples if s not in groups_map]
        if missing:
            raise ValueError(f"{species}: samples missing from groups TSV: {missing}")
        extra = [s for s in groups_map if s not in set(samples)]
        if extra:
            log.warning(f"{species}: groups TSV rows absent from counts matrix ignored: {extra}")
        cols = [s for s in groups_map if s in set(samples)]
        return pd.Series({s: groups_map[s] for s in cols}), cols
    if grouped:
        placed = {s for lst in grouped.values() for s in lst}
        missing = [s for s in samples if s not in placed]
        if missing:
            raise ValueError(f"{species}: samples missing from --group-samples: {missing}")
        extra = sorted(placed - set(samples))
        if extra:
            log.warning(f"{species}: --group-samples entries absent from counts matrix ignored: {extra}")
        return groups_from_mapping(grouped, samples)
    if root is None:
        raise ValueError(f"{species}: no group source; pass --group-samples JSON, "
                         "--groups TSV, or --root")
    return groups_from_raw_json(root, samples)


def resolve_geneset_path(species: str, geneset_dir: Path | None,
                         overrides: Dict[str, Path]) -> Path:
    """Pick the GMT file for one species: explicit override, then dir convention.

    Parameters
    ----------
    species : str
        Species tag (e.g. GRCm39).
    geneset_dir : pathlib.Path or None
        Directory holding the conventional ``GENESET_FILES`` names.
    overrides : dict of str to pathlib.Path
        Explicit tag -> GMT map from --geneset/--geneset-{mouse,human}.

    Returns
    -------
    pathlib.Path
        GMT file to read.

    Raises
    ------
    ValueError
        When no source resolves for this species tag.
    """
    if species in overrides:
        return overrides[species]
    if geneset_dir is not None and species in GENESET_FILES:
        return geneset_dir / GENESET_FILES[species]
    raise ValueError(f"{species}: no geneset source; pass --geneset {species}=<gmt>, "
                     "--geneset-mouse/--geneset-human, or --geneset-dir with "
                     + "/".join(GENESET_FILES.values()))


def load_modules(species: str, path: Path) -> ModuleGenes:
    """Read module gene lists from a GMT file, preserving file order.

    Parameters
    ----------
    species : str
        Reporting tag for error messages.
    path : pathlib.Path
        GMT file: ``name<TAB>description<TAB>gene...`` per line.

    Returns
    -------
    dict of str to list of str
        Module name -> member gene symbols, in file order.

    Raises
    ------
    ValueError
        When the file is empty or a panel module (B/C) is missing.
    """
    modules: ModuleGenes = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        name, _desc, *genes = line.split("\t")
        modules[name] = genes
    if not modules:
        raise ValueError(f"no modules parsed from {path}")
    missing = [m for m in PANEL_MODULES if m not in modules]
    if missing:
        raise ValueError(f"{species}: panel modules missing from {path.name}: {missing} "
                         f"(panels need {PANEL_MODULES})")
    log.info(f"{species}: {len(modules)} modules from {path.name}")
    return modules


def gene_z(counts: pd.DataFrame, expr: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per-gene z-scores of log2 expression, within one species.

    Parameters
    ----------
    counts : pandas.DataFrame
        Raw counts, genes x samples. Used directly when ``expr`` is None
        (log2 CPM+1 computed here).
    expr : pandas.DataFrame, optional
        Precomputed gene-level expression table (genes x samples, e.g. TPM);
        log2(x+1) is applied here. Rows with ':' (TE ids) are dropped.

    Returns
    -------
    pandas.DataFrame
        Samples x genes z-scores.
    """
    if expr is None:
        cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
        logexpr = np.log2(cpm + 1)
    else:
        logexpr = np.log2(expr.astype(float) + 1)
    return logexpr.T.apply(lambda s: (s - s.mean()) / s.std(ddof=0), axis=0)


def load_tpm(species: str, samples: list[str], root: Path | None) -> pd.DataFrame:
    """Load the precomputed gene-level TPM table, restricted to ``samples``.

    Parameters
    ----------
    species : str
        Species tag matching the ``function/`` subdirectory.
    samples : list of str
        Sample names to keep (columns).
    root : pathlib.Path or None
        Dataset root holding ``function/{species}/gsva/expression_tpm.tsv``.

    Returns
    -------
    pandas.DataFrame
        Genes x samples TPM matrix.
    """
    if root is None:
        raise ValueError("--root is required for --quant tpm "
                         "(TPM tables are read from <root>/function)")
    path = root / "function" / species / "gsva" / "expression_tpm.tsv"
    tpm = pd.read_csv(path, sep="\t", index_col=0)
    missing = [s for s in samples if s not in tpm.columns]
    if missing:
        raise ValueError(f"{species}: samples missing from {path.name}: {missing}")
    return tpm[samples]


def resolve_genes(columns: pd.Index, genes: list[str]) -> list[str]:
    """Map requested symbols to matrix rows (case-insensitive, genes only)."""
    lookup: Dict[str, str] = {}
    for sym in columns:
        sym = str(sym)
        if ":" not in sym:
            lookup.setdefault(sym.upper(), sym)
    return [lookup[g.upper()] for g in genes if g.upper() in lookup]


def module_scores(counts: pd.DataFrame, species: str, modules: ModuleGenes,
                  expr: pd.DataFrame | None = None) -> pd.DataFrame:
    """Mean per-gene z-score (log2 expression, within-species) per module.

    Parameters
    ----------
    counts : pandas.DataFrame
        Raw counts for one species.
    species : str
        Species tag for logging.
    modules : dict of str to list of str
        Module name -> gene symbols (from :func:`load_modules`).
    expr : pandas.DataFrame, optional
        Precomputed expression table (see :func:`gene_z`).

    Returns
    -------
    pandas.DataFrame
        Modules x samples mean z-scores.

    Raises
    ------
    ValueError
        When too few module genes resolve in the matrix.
    """
    z = gene_z(counts, expr)
    rows = {}
    for module, genes in modules.items():
        present = resolve_genes(z.columns, genes)
        if len(present) < max(3, 0.6 * len(genes)):
            raise ValueError(f"{species} {module}: only {len(present)}/{len(genes)} genes found")
        rows[module] = z[present].mean(axis=1)
        log.info(f"{species} {module}: {len(present)}/{len(genes)} genes")
    return pd.DataFrame(rows).T


def te_reads_fraction(counts: pd.DataFrame) -> pd.Series:
    """Per-sample fraction of counted reads overlapping TEs (percent)."""
    is_te = counts.index.astype(str).str.contains(":")
    return counts.loc[is_te].sum() / counts.sum() * 100.0


def robustness(counts: pd.DataFrame, te_frac: pd.Series, groups: pd.Series,
               species: str, module: str, genes: list[str],
               ordering: list[str] | None = None, n_half: int = 50,
               expr: pd.DataFrame | None = None) -> RobRow:
    """Leave-one-out and random half-split stability of the TE%-module link.

    Parameters
    ----------
    counts : pandas.DataFrame
        Raw counts for one species.
    te_frac : pandas.Series
        TE reads fraction per sample.
    groups : pandas.Series
        Sample -> group.
    species, module : str
        Reporting tags.
    genes : list of str
        Module member symbols.
    ordering : list of str or None
        Groups expected to increase in this order; ``None`` skips the check.
    n_half : int
        Number of random half-split resamples (two halves each).
    expr : pandas.DataFrame, optional
        Precomputed expression table (see :func:`gene_z`).

    Returns
    -------
    dict
        Spearman r range over leave-one-out and half-splits, sign flips, and
        group-ordering violation counts.
    """
    z = gene_z(counts, expr)
    present = resolve_genes(z.columns, genes)
    if len(present) < 3:
        raise ValueError(f"{species} {module}: only {len(present)} genes resolved")

    def spear(gs: list[str]) -> float:
        return float(te_frac.corr(z[gs].mean(axis=1), method="spearman"))

    r_base = spear(present)
    loo = [spear([g for g in present if g != drop]) for drop in present]
    rng = np.random.default_rng(0)
    halves: list[float] = []
    resamples = [[g for g in present if g != drop] for drop in present]
    for _ in range(n_half):
        perm = list(rng.permutation(present))
        half_a, half_b = perm[: len(perm) // 2], perm[len(perm) // 2:]
        halves += [spear(half_a), spear(half_b)]
        resamples += [half_a, half_b]
    halves_arr = np.asarray(halves)

    def ordering_ok(gs: list[str]) -> bool:
        means = z[gs].mean(axis=1).groupby(groups).mean()
        vals = np.array([means.get(g, np.nan) for g in ordering], dtype=float)
        return bool(np.all(np.diff(vals) > 0))

    viol = "NA"
    if ordering is not None:
        n_bad = sum(0 if ordering_ok(gs) else 1 for gs in resamples)
        viol = f"{n_bad}/{len(resamples)}"
    row: RobRow = {
        "species": species, "module": module, "n_genes": len(present),
        "r_base": round(r_base, 3),
        "r_loo_min": round(min(loo), 3), "r_loo_max": round(max(loo), 3),
        "r_half_p2.5": round(float(np.percentile(halves_arr, 2.5)), 3),
        "r_half_p97.5": round(float(np.percentile(halves_arr, 97.5)), 3),
        "loo_sign_flips": sum(1 for r in loo if np.sign(r) != np.sign(r_base)),
        "ordering_violations": viol,
    }
    log.info(f"{species} {module}: r={row['r_base']} "
             f"loo[{row['r_loo_min']},{row['r_loo_max']}] "
             f"half[{row['r_half_p2.5']},{row['r_half_p97.5']}] "
             f"sign_flips={row['loo_sign_flips']} order_viol={viol}")
    return row


def order_columns(cols: list[str], grp: pd.Series, column_order: list[str],
                  heatmap_unit: str) -> list[str]:
    """Reorder sample columns to an explicit column order.

    In groups mode ``column_order`` lists group names (columns become
    group-major, within-group order preserved); in samples mode it lists
    sample names. The listed set must equal the present set exactly.

    Parameters
    ----------
    cols : list of str
        Current sample column order.
    grp : pandas.Series
        Sample -> group for ``cols``.
    column_order : list of str
        Desired order; empty keeps ``cols``.
    heatmap_unit : str
        ``samples`` or ``groups``.

    Returns
    -------
    list of str
        Reordered sample columns.

    Raises
    ------
    ValueError
        When the listed labels and the present labels differ.
    """
    if not column_order:
        return cols
    if len(set(column_order)) != len(column_order):
        raise ValueError(f"--column-order contains duplicates: {column_order}")
    if heatmap_unit == "groups":
        labels = list(dict.fromkeys(grp.tolist()))
    else:
        labels = list(cols)
    unlisted = [x for x in labels if x not in column_order]
    if unlisted:
        raise ValueError(f"--column-order does not list {unlisted} "
                         f"(every present column must be listed)")
    keep = [x for x in column_order if x in set(labels)]
    if heatmap_unit == "groups":
        return [s for lab in keep for s in cols if grp[s] == lab]
    return keep


def prepare_species(species: str, counts_dir: Path, exclude: Set[str],
                    groups_map: GroupsMap | None,
                    grouped: Dict[str, List[str]] | None,
                    root: Path | None,
                    geneset_dir: Path | None, geneset_overrides: Dict[str, Path],
                    quant: str, heatmap_unit: str,
                    column_order: list[str] | None = None) -> SpeciesData:
    """Load and analyze one species: counts, modules, scores, TE%, heatmap matrix.

    Parameters
    ----------
    species : str
        Species tag (counts-dir subdirectory name).
    counts_dir : pathlib.Path
        TEtranscripts counts dir (see :func:`load_counts`).
    exclude : set of str
        Samples dropped from the analysis.
    groups_map : dict of str to str or None
        Explicit sample -> group mapping (see :func:`resolve_sample_groups`).
    grouped : dict of str to list of str or None
        Group -> sample list source (see :func:`resolve_sample_groups`).
    root : pathlib.Path or None
        Dataset root (raw.json fallback, TPM tables).
    geneset_dir : pathlib.Path or None
        Directory with the conventional GMT names.
    geneset_overrides : dict of str to pathlib.Path
        Explicit tag -> GMT map.
    quant : str
        ``cpm`` or ``tpm``.
    heatmap_unit : str
        ``samples`` or ``groups`` (heatmap column unit).
    column_order : list of str or None
        Explicit column order (see :func:`order_columns`).

    Returns
    -------
    dict
        Keys ``counts``, ``mods``, ``expr``, ``scores``, ``hm``,
        ``hm_groups``, ``te_frac``, ``group`` (all restricted to the final
        column order).
    """
    counts = load_counts(species, counts_dir)
    counts = counts.loc[:, [c for c in counts.columns if c not in exclude]]
    if counts.shape[1] == 0:
        raise ValueError(f"{species}: no samples left after --exclude")
    mods = load_modules(species, resolve_geneset_path(species, geneset_dir, geneset_overrides))
    expr = load_tpm(species, list(counts.columns), root) if quant == "tpm" else None
    scores = module_scores(counts, species, mods, expr)
    te_frac = te_reads_fraction(counts)
    grp, cols = resolve_sample_groups(species, list(counts.columns), groups_map,
                                      grouped, root)
    cols = order_columns(cols, grp, column_order or [], heatmap_unit)
    scores = scores[cols]
    te_frac = te_frac[cols]
    grp = grp[cols]
    if heatmap_unit == "groups":
        group_order = list(dict.fromkeys(grp.tolist()))
        hm = scores.T.groupby(grp).mean().T.reindex(columns=group_order)
        hm_groups = group_order
    else:
        hm = scores
        hm_groups = grp.tolist()
    for g in grp.unique():
        vals = te_frac[grp[grp == g].index]
        log.info(f"{species} {g}: TE reads% = {vals.min():.2f}-{vals.max():.2f}")
    return {"counts": counts, "mods": mods, "expr": expr, "scores": scores,
            "hm": hm, "hm_groups": hm_groups, "te_frac": te_frac, "group": grp}


def write_robustness_table(rows: list[RobRow], out_dir: Path) -> None:
    """Write robustness.tsv (one row per species x panel module)."""
    pd.DataFrame(rows).to_csv(out_dir / "robustness.tsv", sep="\t", index=False)


def write_sample_score_table(data: Dict[str, SpeciesData], out_dir: Path) -> None:
    """Write module_scores.tsv: per-sample module z, TE reads %, group."""
    out_tbl = []
    for species, d in data.items():
        t = d["scores"].T.join(d["te_frac"].rename("te_reads_pct")).join(d["group"].rename("group"))
        t.insert(0, "species", species)
        out_tbl.append(t.reset_index(names="sample"))
    pd.concat(out_tbl, ignore_index=True).to_csv(out_dir / "module_scores.tsv",
                                                 sep="\t", index=False)


def write_group_tables(data: Dict[str, SpeciesData], out_dir: Path) -> None:
    """Write the three group-level tables (heatmap_columns=groups mode only).

    Called only in the per-group heatmap mode, so the samples-mode output set
    keeps exactly two tables.
    """
    mean_rows, wide_rows, te_rows = [], [], []
    for species, d in data.items():
        scores, grp_s = d["scores"], d["group"]
        group_cols = list(d["hm"].columns)
        wide = scores.T.groupby(grp_s).mean().T.reindex(columns=group_cols)
        wide = wide.reset_index(names="module")
        wide.insert(0, "species", species)
        wide_rows.append(wide)
        for module in scores.index:
            for g in group_cols:
                vals = scores.loc[module, grp_s[grp_s == g].index]
                mean_rows.append({
                    "species": species, "module": module, "group": g,
                    "n_samples": int(vals.size),
                    "z_mean": round(float(vals.mean()), 4),
                    "z_sd": round(float(vals.std(ddof=1)), 4),
                })
        for s in d["te_frac"].index:
            te_rows.append({"level": "sample", "name": s, "group": grp_s[s],
                            "n": 1,
                            "te_reads_pct": round(float(d["te_frac"][s]), 4),
                            "te_reads_pct_sd": "NA"})
        for g in group_cols:
            vals = d["te_frac"][grp_s == g]
            te_rows.append({"level": "group", "name": g, "group": g,
                            "n": int(vals.size),
                            "te_reads_pct": round(float(vals.mean()), 4),
                            "te_reads_pct_sd": round(float(vals.std(ddof=1)), 4)})
    pd.concat(wide_rows, ignore_index=True).to_csv(
        out_dir / "module_scores_group_mean.tsv", sep="\t", index=False)
    pd.DataFrame(mean_rows).to_csv(out_dir / "module_scores_by_group.tsv",
                                   sep="\t", index=False)
    pd.DataFrame(te_rows).to_csv(out_dir / "te_reads_fraction.tsv",
                                 sep="\t", index=False)


def resolve_sources(sample_source: Dict[str, list[str]] | None,
                    plotted: list[str]) -> Tuple[Dict[str, str], list[str]]:
    """Map every plotted sample to exactly one source label.

    Parameters
    ----------
    sample_source : dict of str to list of str or None
        Source label -> sample list (JSON ``--sample-source`` shape); the
        label order drives the marker cycle and legend order. ``None`` or
        empty disables provenance marking.
    plotted : list of str
        Samples actually drawn (after exclusions).

    Returns
    -------
    tuple
        (sample -> label, label order).

    Raises
    ------
    ValueError
        When the labels do not partition ``plotted`` exactly.
    """
    if not sample_source:
        return {}, []
    order = list(sample_source)
    seen: Dict[str, str] = {}
    duplicated: list[str] = []
    unknown: list[str] = []
    plotted_set = set(plotted)
    for label, samples in sample_source.items():
        for s in samples:
            if s in seen:
                duplicated.append(s)
            seen[s] = label
            if s not in plotted_set:
                unknown.append(s)
    uncovered = [s for s in plotted if s not in seen]
    if duplicated or unknown or uncovered:
        raise ValueError(f"--sample-source mismatch (duplicated: {duplicated}, "
                         f"not plotted: {unknown}, uncovered: {uncovered})")
    return seen, order


def resolve_palette(species_list: list[str], data: Dict[str, SpeciesData],
                    overrides: Dict[str, str]) -> Dict[str, str]:
    """Merge palette entries and assign fallback colors to unknown groups.

    Built-in entries come first, --group-colors overrides them; groups still
    without a palette entry take FALLBACK_COLORS in first-appearance order so
    scatter and strip colours stay consistent.
    """
    colors = {**GROUP_COLORS, **overrides}
    fallback_i = 0
    for g in [g for sp in species_list for g in data[sp]["hm_groups"]]:
        if g not in colors:
            colors[g] = FALLBACK_COLORS[fallback_i % len(FALLBACK_COLORS)]
            fallback_i += 1
    return colors


FONT_ROLES = {
    "ticks": 1.00,       # tick labels, heatmap row labels, group strip labels
    "small": 0.87,       # legend text
    "axis": 1.13,        # scatter axis labels, colorbar label
    "hm_ylabel": 1.20,   # heatmap ylabel
    "text": 1.00,        # r annotations, species headers
}


def scaled_fonts(base: float) -> Dict[str, float]:
    """Scale every text role proportionally from one base font size.

    Parameters
    ----------
    base : float
        Font size in pt for the ``ticks`` role (1.00); all other roles keep
        their relative hierarchy from :data:`FONT_ROLES`.

    Returns
    -------
    dict of str to float
        Resolved font size per role.
    """
    return {role: round(ratio * base, 1) for role, ratio in FONT_ROLES.items()}


def create_layout(n_cols: int) -> Tuple[Figure, Axes, Axes, Axes, Axes]:
    """Create the overview figure axes for a heatmap of ``n_cols`` columns.

    Compact layout when the heatmap has few columns (group means, small
    sample sets); the legacy multi-species panel keeps its exact geometry.

    Returns
    -------
    tuple
        (fig, ax_hm, ax_strip, ax_b, ax_c).
    """
    fig_w, hm_ratio = (10.5, 1.2) if n_cols <= 8 else (13.5, 2.6)
    fig = plt.figure(figsize=(fig_w, 8.5))
    gs = fig.add_gridspec(2, 3, width_ratios=[hm_ratio, 0.9, 1.0], wspace=0.18, hspace=0.32)
    gs_left = gs[:, 0].subgridspec(2, 1, height_ratios=[14, 0.7], hspace=0.0)
    ax_hm = fig.add_subplot(gs_left[0])
    ax_strip = fig.add_subplot(gs_left[1])
    pos = ax_hm.get_position()
    ax_cb = fig.add_axes([pos.x1 + 0.006, pos.y0, 0.012, pos.height])
    ax_b = fig.add_subplot(gs[0, 2])
    ax_c = fig.add_subplot(gs[1, 2])
    return fig, ax_hm, ax_strip, ax_b, ax_c


def draw_heatmap(fig: Figure, ax_hm: Axes, ax_cb: Axes,
                 data: Dict[str, SpeciesData], species_list: list[str],
                 fonts: Dict[str, float]) -> None:
    """Draw the module-score heatmap, per-species separators and colorbar."""
    hm = pd.concat([data[s]["hm"] for s in species_list], axis=1)
    vmax = 2.0
    im = ax_hm.imshow(np.clip(hm.values, -vmax, vmax), aspect="auto",
                      cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax_hm.set_yticks(range(hm.shape[0]))
    ax_hm.set_yticklabels(hm.index, fontsize=fonts["ticks"])
    ax_hm.set_xticks([])
    ax_hm.set_ylabel("module score (z)", fontsize=fonts["hm_ylabel"])
    for spine in ax_hm.spines.values():
        spine.set_visible(False)
    total_cols = hm.shape[1]
    start = 0
    for species in species_list:
        n_sp = data[species]["hm"].shape[1]
        if start + n_sp < total_cols:
            ax_hm.axvline(start + n_sp - 0.5, color="black", lw=1.2)
        center = (start + n_sp / 2) / total_cols
        ax_hm.text(center, 1.03, SPECIES_DISPLAY.get(species, species),
                   transform=ax_hm.transAxes, ha="center", va="bottom",
                   fontsize=fonts["text"], fontweight="bold", clip_on=False)
        start += n_sp
    cb = fig.colorbar(im, cax=ax_cb)
    cb.set_label("module score (z, per-species)", fontsize=fonts["axis"])
    cb.ax.tick_params(labelsize=fonts["ticks"])


def draw_group_strip(ax_strip: Axes, groups_all: list[str],
                     colors: Dict[str, str], fonts: Dict[str, float]) -> None:
    """Draw the group color strip under the heatmap with group-name labels."""
    ax_strip.set_ylim(0, 1)
    ax_strip.set_yticks([])
    ax_strip.set_xticks([])
    for spine in ax_strip.spines.values():
        spine.set_visible(False)
    for x, g in enumerate(groups_all):
        ax_strip.add_patch(Rectangle((x - 0.5, 0.15), 1.0, 0.7,
                                     facecolor=colors.get(g, "#cccccc"), edgecolor="none"))
    start = 0
    for x in range(1, len(groups_all) + 1):
        if x == len(groups_all) or groups_all[x] != groups_all[start]:
            ax_strip.text((start + x - 1) / 2, -0.12, groups_all[start],
                          ha="right", va="top", rotation=45,
                          fontsize=fonts["ticks"], clip_on=False)
            start = x
    ax_strip.set_xlim(-0.5, len(groups_all) - 0.5)


def place_r_text(ax: Axes, text_str: str, fonts: Dict[str, float]) -> None:
    """Put the Spearman-r annotation in the first corner free of points.

    The legacy bottom-right anchor is tried first, so datasets whose data
    leave that corner empty (the original figure) render unchanged. Marker
    data coordinates come straight from the collections. The text box is
    mapped back into data space through transAxes + the current view limits:
    ax.transData can still be mid-layout while the figure is being
    assembled, so it is not trusted here.
    """
    anchors = [(0.97, 0.05, "right", "bottom"),
               (0.03, 0.05, "left", "bottom"),
               (0.97, 0.95, "right", "top"),
               (0.03, 0.95, "left", "top")]
    renderer = ax.figure.canvas.get_renderer()  # type: ignore[reportAttributeAccessIssue]
    markers: list[tuple[float, float]] = []
    for c in ax.collections:
        off = c.get_offsets()
        if off is np.ma.masked:
            continue
        arr = np.asarray(off, float)
        if arr.size == 0:
            continue
        markers += [(float(a), float(b)) for a, b in arr]
    inv_axes = ax.transAxes.inverted()
    xlim, ylim = ax.get_xlim(), ax.get_ylim()
    mx = 8.0 / max(float(ax.bbox.width), 1.0) * (xlim[1] - xlim[0])
    my = 8.0 / max(float(ax.bbox.height), 1.0) * (ylim[1] - ylim[0])

    def hits(bb) -> bool:
        (fx0, fy0), (fx1, fy1) = inv_axes.transform([(bb.x0, bb.y0),
                                                      (bb.x1, bb.y1)])
        dx0, dx1 = xlim[0] + fx0 * (xlim[1] - xlim[0]), xlim[0] + fx1 * (xlim[1] - xlim[0])
        dy0, dy1 = ylim[0] + fy0 * (ylim[1] - ylim[0]), ylim[0] + fy1 * (ylim[1] - ylim[0])
        return any(dx0 - mx <= px <= dx1 + mx and dy0 - my <= py <= dy1 + my
                   for px, py in markers)

    for x, y, ha, va in anchors:
        t = ax.text(x, y, text_str, transform=ax.transAxes, ha=ha, va=va,
                    fontsize=fonts["text"], color="#333333")
        bb = t.get_window_extent(renderer)
        if not hits(bb):
            log.info(f"r annotation anchored at ({x}, {y})")
            return
        t.remove()
    log.warning("r annotation: every corner has data points; using legacy anchor")
    ax.text(0.97, 0.05, text_str, transform=ax.transAxes, ha="right",
            va="bottom", fontsize=fonts["text"], color="#333333",
            bbox=dict(facecolor="white", alpha=0.7, edgecolor="none", pad=1.5))


def draw_scatter_panel(ax: Axes, module: str, ylabel: str,
                       data: Dict[str, SpeciesData], species_list: list[str],
                       colors: Dict[str, str], fonts: Dict[str, float],
                       source_of: Dict[str, str] | None = None,
                       source_order: list[str] | None = None) -> None:
    """Draw one TE%-vs-module-z scatter panel with per-species Spearman r.

    Points are colored per group (palette colors), one marker per species
    (MARKERS in --species order), white-edged; the r annotation is placed by
    :func:`place_r_text` and a y=0 guide line is drawn.
    """
    r_text = []
    for i, species in enumerate(species_list):
        d = data[species]
        for g, idx in d["group"].groupby(d["group"]).groups.items():
            if source_of is None:
                parts = [(list(idx), MARKERS[i % len(MARKERS)])]
            else:
                by_src: Dict[str, list[str]] = {}
                for s in idx:
                    by_src.setdefault(source_of[s], []).append(s)
                order = source_order or list(dict.fromkeys(source_of.values()))
                parts = [(ss, MARKERS[order.index(k) % len(MARKERS)])
                         for k, ss in by_src.items()]
            for samples, marker in parts:
                ax.scatter(d["te_frac"].loc[samples], d["scores"].loc[module, samples],
                           c=colors.get(g, "#cccccc"), marker=marker,
                           s=34, edgecolors="white", linewidths=0.5, label=g,
                           zorder=3)
        r = d["te_frac"].corr(d["scores"].loc[module], method="spearman")
        tag = SPECIES_TAG.get(species, species)
        r_text.append(f"{tag} r={r:.2f}")
        log.info(f"{species} TE% vs {module}: Spearman r = {r:.2f}")
    place_r_text(ax, "\n".join(r_text), fonts)
    ax.axhline(0, color="#999999", lw=0.8, ls="--", zorder=1)
    ax.set_xlabel("TE reads fraction (%)", fontsize=fonts["axis"])
    ax.set_ylabel(ylabel, fontsize=fonts["axis"])
    ax.tick_params(labelsize=fonts["ticks"])


def legend_handles(species_list: list[str], data: Dict[str, SpeciesData],
                   colors: Dict[str, str],
                   source_order: list[str] | None = None) -> list[Artist]:
    """Build legend handles: one color block per group, one marker per species.

    Groups appear in first-appearance order; species marker handles are added
    only for multi-species figures and are labeled with SPECIES_TAG (falling
    back to the species tag itself).
    """
    present_groups = list(dict.fromkeys(
        g for sp in species_list for g in data[sp]["group"].tolist()))
    handles: list[Artist] = [Patch(facecolor=colors[g], edgecolor="white", label=g)
                             for g in present_groups]
    if source_order:
        handles += [Line2D([], [], marker=MARKERS[i % len(MARKERS)],
                           color="#333333", ls="", label=lab)
                    for i, lab in enumerate(source_order)]
    elif len(species_list) > 1:
        handles += [Line2D([], [], marker=MARKERS[i % len(MARKERS)],
                           color="#333333", ls="", label=SPECIES_TAG.get(sp, sp))
                    for i, sp in enumerate(species_list)]
    return handles


def draw_debug_geometry(fig: Figure, ax_hm: Axes) -> None:
    """With RS_DEBUG set, log the heatmap bbox and artists overlapping its edge."""
    if not os.environ.get("RS_DEBUG"):
        return
    fig.canvas.draw()
    bb_hm = ax_hm.get_window_extent()
    log.info(f"AX_HM x{bb_hm.x0:.0f}-{bb_hm.x1:.0f} y{bb_hm.y0:.0f}-{bb_hm.y1:.0f}")
    for a in fig.findobj():
        try:
            bb = a.get_window_extent()
        except Exception:
            continue
        if bb.y0 < bb_hm.y0 + 20 and bb.y1 > bb_hm.y0 - 20 and bb.width > 0:
            log.info(f"NEAR {type(a).__name__} x{bb.x0:.0f}-{bb.x1:.0f} y{bb.y0:.0f}-{bb.y1:.0f} "
                     f"vis={a.get_visible()} parent={getattr(a, 'axes', None)}")


def save_figure(fig: Figure, out_dir: Path, basename: str,
                formats: list[str], dpi: int) -> None:
    """Save the figure in every requested format (dpi applies to png only)."""
    for fmt in formats:
        path = out_dir / f"{basename}.{fmt}"
        if fmt == "png":
            fig.savefig(path, dpi=dpi, bbox_inches="tight")
        else:
            fig.savefig(path, bbox_inches="tight")
        log.info(f"written: {path}")


def main(argv: list[str] | None = None) -> None:
    """Parse arguments, run the per-species analysis, write tables, draw figure."""
    args = parse_args(argv)
    counts_dir, out_dir = resolve_paths(args)
    exclude = parse_exclusions(args.exclude)
    species_list = parse_species(args.species)
    if args.groups is not None and args.group_samples is not None:
        raise SystemExit("--groups and --group-samples are mutually exclusive")
    groups_map = load_groups_tsv(args.groups) if args.groups is not None else None
    grouped = parse_group_samples(args.group_samples)
    if groups_map is None and not grouped and args.root is None:
        raise SystemExit("a group source is required when --root is not given: "
                         "pass --group-samples JSON or --groups TSV")
    ordering = parse_ordering(args.ordering)
    column_order = flatten_tags(args.column_order)
    fonts = scaled_fonts(args.font_size)
    sample_source = json.loads(args.sample_source) if args.sample_source else None
    geneset_overrides = parse_geneset_overrides(args.geneset, args)
    group_colors = parse_group_colors(args.group_colors)
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info(f"counts={counts_dir} geneset={args.geneset_dir} "
             f"quant={args.quant} heatmap={args.heatmap_columns} out={out_dir}")

    data: Dict[str, SpeciesData] = {}
    rob_rows: list[RobRow] = []
    for species in species_list:
        d = prepare_species(species, counts_dir, exclude, groups_map, grouped,
                            args.root, args.geneset_dir, geneset_overrides,
                            args.quant, args.heatmap_columns, column_order)
        data[species] = d
        for module in PANEL_MODULES:
            rob_rows.append(robustness(d["counts"], d["te_frac"], d["group"],
                                       species, module, d["mods"][module],
                                       ordering if module == B_MODULE else None,
                                       expr=d["expr"]))
    if column_order:
        present = [x for sp in species_list for x in data[sp]["hm_groups"]]
        absent = [x for x in column_order if x not in set(present)]
        if absent:
            raise ValueError(f"--column-order lists {absent} but no species provides them")
    write_robustness_table(rob_rows, out_dir)
    write_sample_score_table(data, out_dir)
    if args.heatmap_columns == "groups":
        write_group_tables(data, out_dir)

    figure_species = species_list
    if column_order:
        first_pos = {sp: min(column_order.index(x) for x in data[sp]["hm_groups"])
                     for sp in species_list}
        figure_species = sorted(species_list, key=lambda sp: first_pos[sp])
    source_of, source_order = resolve_sources(
        sample_source,
        [s for sp in figure_species for s in data[sp]["scores"].columns])
    colors = resolve_palette(figure_species, data, group_colors)
    groups_all = [g for sp in figure_species for g in data[sp]["hm_groups"]]
    fig, ax_hm, ax_strip, ax_b, ax_c = create_layout(len(groups_all))
    draw_heatmap(fig, ax_hm, fig.axes[2], data, figure_species, fonts)
    draw_group_strip(ax_strip, groups_all, colors, fonts)
    for ax, (module, ylabel) in zip((ax_b, ax_c), PANEL_DESIGN):
        draw_scatter_panel(ax, module, ylabel, data, figure_species, colors, fonts,
                           source_of or None, source_order)
    ax_b.legend(handles=legend_handles(figure_species, data, colors, source_order),
                fontsize=fonts["small"],
                ncol=1, frameon=False, loc="upper left", bbox_to_anchor=(1.22, 1.02))
    draw_debug_geometry(fig, ax_hm)
    save_figure(fig, out_dir, args.basename, args.formats, args.dpi)
    log.info(f"done: outputs in {out_dir}")


if __name__ == "__main__":
    main()
