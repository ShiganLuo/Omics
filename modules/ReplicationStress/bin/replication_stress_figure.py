#!/usr/bin/env python
"""Replication-load / fork-protection / damage-response overview figure.

Builds a two-part figure from raw TEcount gene+TE count matrices:

- Panel A: module-score heatmap (per-gene z of log2-CPM, module mean).
  Modules are authoritative gene sets only (Reactome + MSigDB Hallmark,
  human/mouse matched, see replication_stress_{human,mouse}.gmt):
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
TLSC2 is excluded (RNA-degradation library artifact, long-gene bias), see
thesis figure S1.

Command line
------------
Paths carry no built-in defaults: pass them explicitly (the Omics
ReplicationStress module wires every path from its config). Without the
direct flags the legacy dataset layout resolves from --root:

    -r/--root            dataset root (raw.json, counts/, function/)
    -c/--counts-dir      TEtranscripts dir (<root>/counts/TEtranscripts)
    -g/--geneset-dir     directory holding replication_stress_{mouse,human}.gmt
    --geneset-mouse      explicit replication_stress_mouse.gmt (overrides
                         --geneset-dir for GRCm39)
    --geneset-human      explicit replication_stress_human.gmt (overrides
                         --geneset-dir for GRCh38)
    -s/--species         comma-separated species tags (default: both layouts)
    -m/--groups          sample<TAB>group TSV; default resolves raw.json
    -e/--exclude         comma-separated samples to drop; '' keeps all
    -o/--out-dir         output dir (<root>/function/replication_stress[/tpm_version])
    -b/--basename        figure basename (default replication_stress_overview)
    -f/--formats         figure formats (png pdf svg eps)
    -d/--dpi             raster dpi for png (300)
    -q/--quant           cpm (default, or $RS_QUANT) or tpm
    -H/--heatmap-columns heatmap column unit: per-sample z (legacy) or
                         per-group mean z across replicates
    -O/--ordering        comma-separated group order for the ATR ordering
                         check; default = built-in ordering for known species,
                         no ordering check otherwise
"""
from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.text
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger(__name__)

# No built-in dataset paths: every path arrives on the CLI (the Omics
# ReplicationStress module passes its config values).
QUANT = os.environ.get("RS_QUANT", "cpm")
EXCLUDE = {
    "TLSC2",
    "hFibroblasts1", "hFibroblasts2", "hFibroblasts3",
    "mFibroblasts1", "mFibroblasts2",
}

GENESET_FILES = {"GRCm39": "replication_stress_mouse.gmt", "GRCh38": "replication_stress_human.gmt"}
MODULE_ORDER = [
    "ATR activation (Reactome)",
    "Fork protection / Fanconi anemia (Reactome)",
    "Translesion synthesis (Reactome)",
    "Fork restart / HRR (Reactome)",
    "DNA double strand break response (Reactome)",
    "p53 pathway (Hallmark)",
    "Proliferation load (E2F/G2M, Hallmark)",
]
B_MODULE = "ATR activation (Reactome)"
C_MODULE = "p53 pathway (Hallmark)"
PANEL_MODULES = [B_MODULE, C_MODULE]
ORDERINGS = {"GRCm39": ["mFibroblasts", "mESC", "ciTotiSC"],
             "GRCh38": ["hFibroblasts", "hESC", "hTBLC"]}

GROUP_COLORS = {
    "mFibroblasts": "#7f7f7f", "hFibroblasts": "#bdbdbd",
    "mESC": "#1f77b4", "hESC": "#1f77b4", "prEpiSC": "#9ecae1",
    "TLSC": "#2ca02c", "ciTotiSC": "#d62728",
    "ci8CLC": "#ff7f0e", "hTBLC": "#d62728",
}
SPECIES_LAYOUT = {
    "GRCm39": {
        "order": ["mFibroblasts", "mESC", "TLSC", "ciTotiSC"],
        "blocks": ["mFibroblasts1", "mFibroblasts2", "mFibroblasts3", "mFibroblasts4",
                   "mFibroblasts5", "mESC", "mESC1", "mESC2", "TLSC1"]
                 + [f"ciTotiSC{i}-{j}" for i in range(1, 5) for j in (1, 2)],
    },
    "GRCh38": {
        "order": ["hFibroblasts", "hESC", "prEpiSC", "ci8CLC", "hTBLC"],
        "blocks": [f"hFibroblasts{i}" for i in range(1, 8)]
                  + ["WIBR3_E8_hESC1", "WIBR3_E8_hESC2", "WIBR3_E8_hESC3",
                     "prEpiSC_r1", "prEpiSC_r2"]
                  + [f"ci8CLC_r{i}" for i in range(1, 5)]
                  + [f"WIBR3_E8_hTBLC{i}" for i in range(1, 6)],
    },
}
SPECIES_DISPLAY = {"GRCm39": "Mus musculus", "GRCh38": "Homo sapiens"}
SPECIES_TAG = {"GRCm39": "mouse", "GRCh38": "human"}
# Groups without a dedicated palette entry get these in first-appearance order.
FALLBACK_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd",
                   "#8c564b", "#e377c2", "#17becf", "#bcbd22"]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments; defaults reproduce the legacy hardcoded layout.

    Path arguments carry no built-in defaults; ``--root`` only resolves the
    legacy layout for the flags left unset.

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
                        "(used when --geneset-mouse/--geneset-human are absent)")
    p.add_argument("--geneset-mouse", type=Path, default=None,
                   help="explicit replication_stress_mouse.gmt; overrides "
                        "--geneset-dir for GRCm39")
    p.add_argument("--geneset-human", type=Path, default=None,
                   help="explicit replication_stress_human.gmt; overrides "
                        "--geneset-dir for GRCh38")
    p.add_argument("-s", "--species", default=",".join(SPECIES_LAYOUT),
                   help="comma-separated species tags to score")
    p.add_argument("-m", "--groups", type=Path, default=None, metavar="TSV",
                   help="sample<TAB>group mapping TSV; default: parse <root>/raw.json")
    p.add_argument("-e", "--exclude", default=None,
                   help="comma-separated samples to drop; '' keeps all "
                        "(default: legacy exclude list)")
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
                        "default: built-in ordering for known species, no check otherwise")
    return p.parse_args(argv)


def load_counts(species: str, counts_dir: Path) -> pd.DataFrame:
    """Load the gene-symbol TEcount matrix with TE rows kept as-is.

    Parameters
    ----------
    species : str
        ``GRCm39`` or ``GRCh38``.
    counts_dir : pathlib.Path
        Directory holding ``{species}_TEcount_name.tsv`` (gene-symbol rows)
        and the raw ``{species}_TEcount.tsv`` used as the row mask that
        separates gene rows from TE rows.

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


def sample_groups(root: Path) -> dict[str, str]:
    """Resolve sample -> group from raw.json, fibroblasts via name prefix."""
    raw = json.loads((root / "raw.json").read_text())
    groups: dict[str, str] = {}
    for grp, samples in raw["sample_params"]["sample_groups"].items():
        for s in samples:
            groups[s] = grp
    return groups


def load_groups_tsv(path: Path) -> dict[str, str]:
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
    groups: dict[str, str] = {}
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


def te_reads_fraction(counts: pd.DataFrame) -> pd.Series:
    """Per-sample fraction of counted reads overlapping TEs (percent)."""
    is_te = counts.index.astype(str).str.contains(":")
    return counts.loc[is_te].sum() / counts.sum() * 100.0


def load_modules(species: str, geneset_dir: Path | None,
                 geneset_path: Path | None = None) -> dict[str, list[str]]:
    """Read module gene lists from the species' geneset GMT file.

    Parameters
    ----------
    species : str
        ``GRCm39`` or ``GRCh38``.
    geneset_dir : pathlib.Path or None
        Directory holding ``replication_stress_{mouse,human}.gmt``; used
        when ``geneset_path`` is not given.
    geneset_path : pathlib.Path, optional
        Explicit GMT file, overriding ``geneset_dir`` for this species
        (module wiring passes the configured per-species file here).

    Returns
    -------
    dict of str to list of str
        Module name -> member gene symbols, in file order.
    """
    if geneset_path is None:
        if geneset_dir is None:
            raise ValueError(f"{species}: no geneset source; pass --geneset-dir "
                             "or --geneset-mouse/--geneset-human")
        path = geneset_dir / GENESET_FILES[species]
    else:
        path = geneset_path
    modules: dict[str, list[str]] = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        name, _desc, *genes = line.split("\t")
        modules[name] = genes
    if not modules:
        raise ValueError(f"no modules parsed from {path}")
    missing = [m for m in MODULE_ORDER if m not in modules]
    if missing:
        raise ValueError(f"{species}: modules missing from GMT files: {missing}")
    log.info(f"{species}: {len(MODULE_ORDER)} modules from {path.name}")
    return {m: modules[m] for m in MODULE_ORDER}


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


def load_tpm(species: str, samples: list[str], root: Path) -> pd.DataFrame:
    """Load the precomputed gene-level TPM table, restricted to ``samples``.

    Parameters
    ----------
    species : str
        ``GRCm39`` or ``GRCh38``.
    samples : list[str]
        Sample names to keep (columns).
    root : pathlib.Path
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
    lookup: dict[str, str] = {}
    for sym in columns:
        sym = str(sym)
        if ":" not in sym:
            lookup.setdefault(sym.upper(), sym)
    return [lookup[g.upper()] for g in genes if g.upper() in lookup]


def module_scores(counts: pd.DataFrame, species: str, modules: dict[str, list[str]],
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

    Returns
    -------
    pandas.DataFrame
        Modules x samples mean z-scores.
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


def robustness(counts: pd.DataFrame, te_frac: pd.Series, groups: pd.Series,
               species: str, module: str, genes: list[str],
               ordering: list[str] | None = None, n_half: int = 50,
               expr: pd.DataFrame | None = None) -> dict:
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
    row = {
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


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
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
    exclude = EXCLUDE if args.exclude is None else {s for s in args.exclude.split(",") if s}
    species_list = [s.strip() for s in args.species.split(",") if s.strip()]
    if not species_list:
        raise ValueError("--species resolved to an empty list")
    groups_map = load_groups_tsv(args.groups) if args.groups is not None else None
    if groups_map is None and args.root is None:
        raise SystemExit("--groups TSV is required when --root is not given "
                         "(the legacy layout reads <root>/raw.json)")
    legacy_groups = sample_groups(args.root) if groups_map is None else {}
    geneset_overrides = {sp: p for sp, p in
                         {"GRCm39": args.geneset_mouse,
                          "GRCh38": args.geneset_human}.items()
                         if p is not None}
    group_unit = args.heatmap_columns
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info(f"counts={counts_dir} geneset={args.geneset_dir} "
             f"quant={args.quant} heatmap={group_unit} out={out_dir}")

    data = {}
    rob_rows = []
    for species in species_list:
        counts = load_counts(species, counts_dir)
        counts = counts.loc[:, [c for c in counts.columns if c not in exclude]]
        if counts.shape[1] == 0:
            raise ValueError(f"{species}: no samples left after --exclude")
        mods = load_modules(species, args.geneset_dir, geneset_overrides.get(species))
        expr = load_tpm(species, list(counts.columns), args.root) if args.quant == "tpm" else None
        scores = module_scores(counts, species, mods, expr)
        te_frac = te_reads_fraction(counts)
        if groups_map is not None:
            missing = [c for c in counts.columns if c not in groups_map]
            if missing:
                raise ValueError(f"{species}: samples missing from groups TSV: {missing}")
            extra = [s for s in groups_map if s not in set(counts.columns)]
            if extra:
                log.warning(f"{species}: groups TSV rows absent from counts matrix ignored: {extra}")
            cols = [s for s in groups_map if s in set(counts.columns)]
            grp = pd.Series({s: groups_map[s] for s in cols})
        else:
            if species not in SPECIES_LAYOUT:
                raise ValueError(f"{species}: no built-in layout; pass --groups TSV")
            grp = pd.Series({s: legacy_groups.get(s, s.rstrip("0123456789"))
                             for s in counts.columns})
            cols = [c for c in SPECIES_LAYOUT[species]["blocks"] if c in counts.columns]
            missing = set(counts.columns) - set(cols)
            if missing:
                raise ValueError(f"{species}: samples not placed in layout: {sorted(missing)}")
        scores = scores[cols]
        te_frac = te_frac[cols]
        grp = grp[cols]
        if group_unit == "groups":
            group_order = list(dict.fromkeys(grp.tolist()))
            hm = scores.T.groupby(grp).mean().T.reindex(columns=group_order)
            hm_groups = group_order
        else:
            hm = scores
            hm_groups = grp.tolist()
        data[species] = {"scores": scores, "hm": hm, "hm_groups": hm_groups,
                         "te_frac": te_frac, "group": grp}
        for g in grp.unique():
            vals = te_frac[grp[grp == g].index]
            log.info(f"{species} {g}: TE reads% = {vals.min():.2f}-{vals.max():.2f}")
        for module in PANEL_MODULES:
            if module != B_MODULE:
                ordering = None
            elif args.ordering:
                ordering = [g.strip() for g in args.ordering.split(",") if g.strip()]
            elif groups_map is None:
                ordering = ORDERINGS[species]
            else:
                ordering = None
            rob_rows.append(robustness(counts, te_frac, grp, species, module,
                                       mods[module], ordering, expr=expr))
    pd.DataFrame(rob_rows).to_csv(out_dir / "robustness.tsv", sep="\t", index=False)

    out_tbl = []
    for species, d in data.items():
        t = d["scores"].T.join(d["te_frac"].rename("te_reads_pct")).join(d["group"].rename("group"))
        t.insert(0, "species", species)
        out_tbl.append(t.reset_index(names="sample"))
    pd.concat(out_tbl, ignore_index=True).to_csv(out_dir / "module_scores.tsv",
                                                 sep="\t", index=False)

    # Group-level metrics only for the per-group heatmap mode, so the legacy
    # output set stays byte-identical.
    if group_unit == "groups":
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

    # Group palette: legacy entries first, unknown groups in first-appearance
    # order so scatter and strip colours stay consistent.
    colors = dict(GROUP_COLORS)
    fallback_i = 0
    for g in [g for sp in species_list for g in data[sp]["hm_groups"]]:
        if g not in colors:
            colors[g] = FALLBACK_COLORS[fallback_i % len(FALLBACK_COLORS)]
            fallback_i += 1

    hm = pd.concat([data[s]["hm"] for s in species_list], axis=1)
    # Compact layout when the heatmap has few columns (group means, small
    # sample sets); the legacy multi-species panel keeps its exact geometry.
    compact = hm.shape[1] <= 8
    fig_w, hm_ratio = (10.5, 1.2) if compact else (13.5, 2.6)
    fig = plt.figure(figsize=(fig_w, 8.0))
    gs = fig.add_gridspec(2, 3, width_ratios=[hm_ratio, 0.5, 1.0], wspace=0.05, hspace=0.32)
    gs_left = gs[:, 0].subgridspec(2, 1, height_ratios=[14, 0.7], hspace=0.0)
    ax_hm = fig.add_subplot(gs_left[0])
    ax_strip = fig.add_subplot(gs_left[1])
    pos = ax_hm.get_position()
    ax_cb = fig.add_axes([pos.x1 + 0.006, pos.y0, 0.012, pos.height])
    ax_b = fig.add_subplot(gs[0, 2])
    ax_c = fig.add_subplot(gs[1, 2])

    vmax = 2.0
    im = ax_hm.imshow(np.clip(hm.values, -vmax, vmax), aspect="auto",
                      cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax_hm.set_yticks(range(hm.shape[0]))
    ax_hm.set_yticklabels(hm.index, fontsize=9)
    ax_hm.set_xticks([])
    ax_strip.set_xticks([])
    ax_hm.set_ylabel("module score (z)", fontsize=10)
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
                   fontsize=10, fontweight="bold", clip_on=False)
        start += n_sp
    cb = fig.colorbar(im, cax=ax_cb)
    cb.set_label("module score (z, per-species)", fontsize=9)

    ax_strip.set_ylim(0, 1)
    ax_strip.set_yticks([])
    ax_strip.set_xticks([])
    for spine in ax_strip.spines.values():
        spine.set_visible(False)
    groups_all = [g for sp in species_list for g in data[sp]["hm_groups"]]
    for x, g in enumerate(groups_all):
        ax_strip.add_patch(Rectangle((x - 0.5, 0.15), 1.0, 0.7,
                                     facecolor=colors.get(g, "#cccccc"), edgecolor="none"))
    start = 0
    for x in range(1, len(groups_all) + 1):
        if x == len(groups_all) or groups_all[x] != groups_all[start]:
            ax_strip.text((start + x - 1) / 2, -0.12, groups_all[start],
                          ha="center", va="top", fontsize=6.5, clip_on=False)
            start = x
    ax_strip.set_xlim(-0.5, hm.shape[1] - 0.5)

    # ---- Panels B/C: TE reads fraction vs module z.
    def place_r_text(ax, text_str: str) -> None:
        """Put the Spearman-r annotation in the first corner free of points.

        The legacy bottom-right anchor is tried first, so datasets whose data
        leave that corner empty (the original figure) render unchanged.
        """
        anchors = [(0.97, 0.05, "right", "bottom"),
                   (0.03, 0.05, "left", "bottom"),
                   (0.97, 0.95, "right", "top"),
                   (0.03, 0.95, "left", "top")]
        renderer = ax.figure.canvas.get_renderer()
        # Marker data coordinates come straight from the collections. The
        # text box is mapped back into data space through transAxes + the
        # current view limits: ax.transData can still be mid-layout while the
        # figure is being assembled, so it is not trusted here.
        markers: list[tuple[float, float]] = []
        for c in ax.collections:
            off = c.get_offsets()
            if off is np.ma.masked or len(off) == 0:
                continue
            markers += [(float(a), float(b)) for a, b in np.asarray(off, float)]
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
                        fontsize=8, color="#333333")
            bb = t.get_window_extent(renderer)
            if not hits(bb):
                log.info(f"r annotation anchored at ({x}, {y})")
                return
            t.remove()
        log.warning("r annotation: every corner has data points; using legacy anchor")
        ax.text(0.97, 0.05, text_str, transform=ax.transAxes, ha="right",
                va="bottom", fontsize=8, color="#333333",
                bbox=dict(facecolor="white", alpha=0.7, edgecolor="none", pad=1.5))

    def scatter(ax, module: str, ylabel: str) -> None:
        r_text = []
        for species in species_list:
            d = data[species]
            marker = "o" if species == "GRCm39" else "^"
            for g, idx in d["group"].groupby(d["group"]).groups.items():
                ax.scatter(d["te_frac"].loc[idx], d["scores"].loc[module, idx],
                           c=colors.get(g, "#cccccc"), marker=marker,
                           s=34, edgecolors="white", linewidths=0.5, label=g, zorder=3)
            r = d["te_frac"].corr(d["scores"].loc[module], method="spearman")
            tag = SPECIES_TAG.get(species, species)
            r_text.append(f"{tag} r={r:.2f}")
            log.info(f"{species} TE% vs {module}: Spearman r = {r:.2f}")
        place_r_text(ax, "\n".join(r_text))
        ax.axhline(0, color="#999999", lw=0.8, ls="--", zorder=1)
        ax.set_xlabel("TE reads fraction (%)", fontsize=9)
        ax.set_ylabel(ylabel, fontsize=9)
        ax.tick_params(labelsize=8)

    scatter(ax_b, B_MODULE, "ATR / replication-stress response (z)")
    scatter(ax_c, C_MODULE, "p53 pathway (Hallmark, z)")
    ax_b.set_title("Replication-stress response tracks TE load", fontsize=10)
    ax_c.set_title("DNA damage response vs TE load", fontsize=10)

    if args.groups is None:
        handles = [Patch(facecolor=GROUP_COLORS[g], edgecolor="white", label=g)
                   for g in ["mFibroblasts", "hFibroblasts", "mESC", "hESC", "prEpiSC",
                             "TLSC", "ci8CLC", "ciTotiSC", "hTBLC"]]
        handles += [plt.Line2D([], [], marker="o", color="#333333", ls="", label="mouse"),
                    plt.Line2D([], [], marker="^", color="#333333", ls="", label="human")]
    else:
        present_groups = list(dict.fromkeys(
            g for sp in species_list for g in data[sp]["group"].tolist()))
        handles = [Patch(facecolor=colors[g], edgecolor="white", label=g)
                   for g in present_groups]
        if len(species_list) > 1:
            handles += [plt.Line2D([], [], marker="o", color="#333333", ls="", label="mouse"),
                        plt.Line2D([], [], marker="^", color="#333333", ls="", label="human")]
    ax_b.legend(handles=handles, fontsize=7, ncol=1, frameon=False,
                loc="upper left", bbox_to_anchor=(1.22, 1.02))

    if os.environ.get("RS_DEBUG"):
        fig.canvas.draw()
        bb_hm = ax_hm.get_window_extent()
        print(f"AX_HM x{bb_hm.x0:.0f}-{bb_hm.x1:.0f} y{bb_hm.y0:.0f}-{bb_hm.y1:.0f}")
        for a in fig.findobj():
            try:
                bb = a.get_window_extent()
            except Exception:
                continue
            if bb.y0 < bb_hm.y0 + 20 and bb.y1 > bb_hm.y0 - 20 and bb.width > 0:
                print(f"NEAR {type(a).__name__} x{bb.x0:.0f}-{bb.x1:.0f} y{bb.y0:.0f}-{bb.y1:.0f} "
                      f"vis={a.get_visible()} parent={getattr(a, 'axes', None)}")
    for fmt in args.formats:
        path = out_dir / f"{args.basename}.{fmt}"
        if fmt == "png":
            fig.savefig(path, dpi=args.dpi, bbox_inches="tight")
        else:
            fig.savefig(path, bbox_inches="tight")
        log.info(f"written: {path}")


if __name__ == "__main__":
    main()
