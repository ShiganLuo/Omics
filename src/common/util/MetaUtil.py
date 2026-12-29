"""Metadata parsing and design-model utilities for the Omics workflow.

Design JSON accepts exactly one shape, v2 (the legacy per-tissue flat shape is
deprecated and rejected at parse time):
    {groups, comparisons: {<tissue>: {<comparison name>: entry}}, overlap?, tests?}
``groups`` is a flat global registry (all samples of a group share one tissue);
the tissue lives on the nested keys of ``comparisons``. ``overlap`` is the only
added field (sibling of ``comparisons``): analysis name -> list of derived
contrast strings.
"""

import os
import shutil
import json
import re
import logging
import pandas as pd
from pathlib import Path
from collections import defaultdict
from typing import Any, List, Tuple, Dict, Optional, Set, Union, NamedTuple
import argparse
import math
try:
    from type import FastqMode, Layout, SampleInfo, DesignPair, CompareGroupPair, CellrangerInput
    from SmkUtil import resolve_genome
except Exception:
    from .type import FastqMode, Layout, SampleInfo, DesignPair, CompareGroupPair, CellrangerInput
    from .SmkUtil import resolve_genome
import logging
logger = logging.getLogger(__name__)

DESIGN_PATTERN = re.compile(r"^(ctr|ctrl|exp)_(.+)$")
REP_PATTERN = re.compile(r"^rep\d+$", re.IGNORECASE)

DESIGN_V2_KEYS = ("groups", "comparisons", "overlap", "tests")


class DesignShape(NamedTuple):
    """Result of normalize_design (always design v2)."""

    scopes: Dict[str, Any]
    overlap: Dict[str, Any]
    groups: Dict[str, Any]


def _unwrap_design(design: Any) -> Any:
    """Strip the single-key wrapper {"design": {...}} (sample-file shape)."""
    if not isinstance(design, dict) or "design" not in design:
        return design
    inner = design.get("design")
    if isinstance(inner, dict) and not [k for k in design
                                        if k != "design"
                                        and not str(k).startswith("_")]:
        return inner
    return design


def load_json_no_dup_keys(path: str) -> Any:
    """Load a JSON file, rejecting duplicate keys inside any object.

    json.load silently keeps the last duplicate, so a repeated design key
    (comparison name, group name, tissue key, analysis name) would drop the
    first entry before validation ever sees it.

    Raises:
        ValueError: a key repeats inside one object (message names the key
            and that object's keys).
    """
    def _no_dup_pairs(pairs):
        """Build a dict from (key, value) pairs, raising on a duplicate key."""
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(
                    f"duplicate key {k!r} in one JSON object (object keys: "
                    f"{[p[0] for p in pairs]}) — the parser keeps only the "
                    "last occurrence; merge or rename the key")
            out[k] = v
        return out

    with open(path, encoding="utf-8") as fh:
        return json.load(fh, object_pairs_hook=_no_dup_pairs)


def design_is_v2(design: Any) -> bool:
    """Shape check: v2 has top-level groups/overlap/tests, or comparisons nested per tissue.

    The legacy per-tissue flat shape returns False and is rejected by
    normalize_design.
    """
    design = _unwrap_design(design)
    if not isinstance(design, dict):
        return False
    if any(k in design for k in ("groups", "overlap", "tests")):
        return True
    cmps = design.get("comparisons")
    if isinstance(cmps, dict) and cmps:
        return all(isinstance(v, dict)
                   and all(isinstance(e, dict) for e in v.values())
                   for v in cmps.values())
    return False


def normalize_design(design: Any) -> DesignShape:
    """Normalize a design (v2 is the only legal shape) to per-tissue scopes.

    Only groups actually referenced by a tissue's comparisons are carried into
    that scope (group samples share the tissue; tissue = the nested key of
    ``comparisons``, enforced by the caller's existing scope validation).
    Global groups not referenced by any comparison get separate group-level
    validation from the caller. The legacy per-tissue flat shape
    {<tissue>: {groups, comparisons}} raises ValueError.

    Returns
    -------
    DesignShape
        ``scopes`` = {tissue: {groups, comparisons, tests}}, plus the
        top-level ``overlap`` and ``groups`` registry.
    """
    design = _unwrap_design(design)
    if design is None:
        design = {}
    if not isinstance(design, dict):
        raise ValueError("design: entry must be an object")
    if not design:
        return DesignShape({}, {}, {})
    if not design_is_v2(design):
        raise ValueError(
            f"design: shape must be {list(DESIGN_V2_KEYS)} — groups flat at top "
            "level, comparisons nested per tissue "
            "{<tissue>: {<comparison name>: entry}}, optional top-level overlap")

    unknown = [k for k in design if k not in DESIGN_V2_KEYS
               and not str(k).startswith("_")]
    if unknown:
        raise ValueError(
            f"design: unknown top-level key(s) {sorted(unknown)} — design accepts "
            f"only {list(DESIGN_V2_KEYS)} (`_` prefix keys are comment slots); "
            "put tissues in the nested keys of comparisons instead of flat scopes")
    groups = design.get("groups") or {}
    if not isinstance(groups, dict):
        raise ValueError("design.groups: must be an object {group name: [sample_id, ...]}")
    comparisons = design.get("comparisons") or {}
    if not isinstance(comparisons, dict):
        raise ValueError(
            'design.comparisons: must be an object {<tissue>: {<comparison name>: entry}}')
    overlap = design.get("overlap") or {}
    if not isinstance(overlap, dict):
        raise ValueError(
            "design.overlap: must be an object {analysis name: [derived contrast string, ...]}")
    tests = design.get("tests")
    scopes: Dict[str, Any] = {}
    for tissue, block in comparisons.items():
        if str(tissue).startswith("_"):
            continue
        if not isinstance(block, dict):
            raise ValueError(f"design.comparisons.{tissue}: entry must be an object")
        entries = {k: v for k, v in block.items()
                   if not str(k).startswith("_")}
        if not entries:
            raise ValueError(
                f"design.comparisons.{tissue}: no comparison entry — "
                "each tissue key must register at least one comparison")
        used: List[str] = []
        for entry in entries.values():
            if not isinstance(entry, dict):
                continue
            names = entry.get("groups")
            if isinstance(names, (list, tuple)):
                for n in names:
                    if isinstance(n, str) and n and n not in used:
                        used.append(n)
        scopes[str(tissue)] = {
            "groups": {n: groups[n] for n in used if n in groups},
            "comparisons": entries,
            "tests": tests,
        }
    return DesignShape(scopes, overlap, groups)


def column_design_to_v2(blocks: Dict[str, Any]) -> Dict[str, Any]:
    """Convert per-tissue blocks from meta design columns to the design v2 shape.

    Group names are unique globally: a group name with different samples in
    different tissues gets a tissue prefix (same name and content shares one
    global group), while comparisons keep the per-tissue nested keys.

    Parameters
    ----------
    blocks : dict
        {<tissue>: {groups: {group name: [sample keys]},
        comparisons: {comparison name: entry}}}.

    Returns
    -------
    dict
        Design v2 dict with top-level groups and nested comparisons.
    """
    groups: Dict[str, List[str]] = {}
    rename: Dict[Tuple[str, str], str] = {}
    for tissue, block in blocks.items():
        for gname, samples in (block.get("groups") or {}).items():
            if gname not in groups:
                groups[gname] = list(samples)
                rename[(tissue, gname)] = gname
            elif groups[gname] == list(samples):
                rename[(tissue, gname)] = gname
            else:
                base = f"{tissue}_{gname}"
                cand, n = base, 2
                while cand in groups and groups[cand] != list(samples):
                    cand, n = f"{base}{n}", n + 1
                if cand not in groups:
                    groups[cand] = list(samples)
                rename[(tissue, gname)] = cand
                logger.warning(
                    f"design column: group '{gname}' differs across tissues; "
                    f"registered as '{cand}' in the global groups registry")
    comparisons: Dict[str, Any] = {}
    for tissue, block in blocks.items():
        entries = {}
        for cname, entry in (block.get("comparisons") or {}).items():
            if str(cname).startswith("_") or not isinstance(entry, dict):
                continue
            names = entry.get("groups") or []
            converted = dict(entry)
            converted["groups"] = [rename.get((tissue, n), n) for n in names]
            if entry.get("ref"):
                converted["ref"] = rename.get((tissue, entry["ref"]),
                                              entry["ref"])
            entries[cname] = converted
        if entries:
            comparisons[str(tissue)] = entries
    return {"groups": groups, "comparisons": comparisons}


def expand_comparison_pairs(names, ref=None, coding=None):
    """Expand a comparison into pairwise contrasts, matching the rule layer.

    Parameters
    ----------
    names : sequence of str
        Group names in order.
    ref : str, optional
        Reference group for ``vs_ref`` coding (defaults to the first group).
    coding : str, optional
        One of consecutive / vs_ref / all_pairs / helmert (default
        consecutive).

    Returns
    -------
    list of tuple
        (derived name, reference group, test group, reference group list,
        test group list); derived name = ref_group_vs_test_group, and for
        helmert the reference side is the synthetic group prev_mean.
    """
    coding = coding or "consecutive"
    if coding == "consecutive":
        return [(f"{names[i]}_vs_{names[i + 1]}", names[i], names[i + 1],
                 [names[i]], [names[i + 1]]) for i in range(len(names) - 1)]
    if coding == "vs_ref":
        r = ref or names[0]
        return [(f"{r}_vs_{n}", r, n, [r], [n]) for n in names if n != r]
    if coding == "all_pairs":
        return [(f"{names[i]}_vs_{names[j]}", names[i], names[j],
                 [names[i]], [names[j]])
                for i in range(len(names)) for j in range(i + 1, len(names))]
    if coding == "helmert":
        return [(f"prev_mean_vs_{names[k]}", "prev_mean", names[k],
                 list(names[:k]), [names[k]]) for k in range(1, len(names))]
    raise ValueError(f"unknown coding {coding!r} — valid: "
                     "['consecutive', 'vs_ref', 'all_pairs', 'helmert']")


def design_derived_entries(design: Any) -> Dict[str, Dict[str, Any]]:
    """Derive all contrast entries of a design (v2).

    Parameters
    ----------
    design : dict
        Design JSON (v2) or its wrapped form.

    Returns
    -------
    dict
        {<comparison name>.<ref_vs_test>: source entry} where the source
        entry is {tissue, comparison, coding, groups, ref, control, test};
        used by the validation script to print the derived comparison list
        and the overlap expansion (member -> source entry).
    """
    shape = normalize_design(design)
    out: Dict[str, Dict[str, Any]] = {}
    for tissue, block in shape.scopes.items():
        for cname, entry in (block.get("comparisons") or {}).items():
            if str(cname).startswith("_") or not isinstance(entry, dict):
                continue
            names = entry.get("groups")
            if not isinstance(names, (list, tuple)) or len(names) < 2:
                continue
            coding = entry.get("coding") or "consecutive"
            ref = entry.get("ref") or None
            for dname, ctrl, test, _cn, _tn in expand_comparison_pairs(
                    names, ref, coding):
                key = f"{cname}.{dname}"
                rec = {
                    "tissue": str(tissue), "comparison": str(cname),
                    "coding": coding, "groups": list(names), "ref": ref,
                    "control": ctrl, "test": test,
                }
                prev = out.get(key)
                if prev is not None and prev != rec:
                    raise ValueError(
                        f"derived contrast '{key}' is produced by two "
                        f"different entries ({prev['tissue']}/"
                        f"{prev['comparison']} vs {rec['tissue']}/"
                        f"{rec['comparison']}) — a derived contrast string "
                        "must map to exactly one entry (overlap members "
                        "resolve through it); rename one comparison")
                out[key] = rec
    return out


class MetadataUtils:
    """
    Utilities for variant-analysis metadata parsing and FASTQ preparation.

    note:
    Each data_id corresponds to a single FASTQ file,
    while the relationship between sample_id and data_id can be either one-to-one or one-to-many.

    Features:
    - Supports meta with explicit fastq paths or only sample_id + design.
    - Validates fastq existence.
    - Determines SE/PE.
    - Handles sample_id + data_id read merging.
    - Establishes standardized symlinks in work directory.
    """

    def __init__(
        self,
        outdir: str,
        meta: Optional[str] = None,
        fastq_dir: Optional[str] = None,
        fastq_required_cols: set = {"sample_id", "fastq_1", "fastq_2"},
        pacbio_required_cols: set = {"sample_id", "bam", "pbi"},
        bam_required_cols: set = {"sample_id", "bam", "bai"},
        data_id_col: str = "data_id",
        design_col: str = "design",
        group_col: str = "group",
        workflow: Optional[str] = None,
        design: Optional[Dict[str, Any]] = None,
    ):
        """
        Function: Initialize MetadataUtils.
        Parameters:
            - outdir: Output directory for processed FASTQ and logs.
            - meta: Path to metadata file (CSV/TSV) containing sample information and optionally FASTQ paths.
            - fastq_dir: Directory containing FASTQ files (if not specified in meta).
            - required_cols: Set of required columns in the metadata file. Default includes 'sample_id', 'fastq_1', 'fastq_2'.
            - pacbio_required_cols: Set of required columns for PacBio files. Default includes 'sample_id', 'bam', 'pbi'.
            - bam_required_cols: Set of required columns for BAM files. Default includes 'sample_id', 'bam'.
            - data_id_col: Column name in metadata that represents unique FASTQ identifiers (default: 'data_id').
            - design_col: meta design column (ctr_/exp_TAG pairwise shorthand
              entry, normalized to the design form then derived; also stores
              SampleInfo.design:MERIP/CLIP ip/input role labels and is the
              fallback for the group column).
            - group_col: Column name in metadata that represents sample groups (default: 'group').
            - design: experimental comparison design model (the design JSON
              loaded by run.py --design, same shape as sample_params.design).
              When set, group_pairs / designPairs are derived via
              build_design_model_pairs().
        Note:
            - fq_pattern: Glob pattern to identify FASTQ files in fastq_dir (default: '*fq.gz').

        """
        if not meta and not fastq_dir:
            raise ValueError("Either meta or fastq_dir must be provided.")
        self.outdir = outdir
        self.meta = Path(meta) if meta else None
        self.fastq_dir = Path(fastq_dir) if fastq_dir else None
        self.fastq_required_cols = fastq_required_cols
        self.pacbio_required_cols = pacbio_required_cols
        self.bam_required_cols = bam_required_cols
        self.data_id_col = data_id_col
        self.design_col = design_col
        self.design = design
        self.design_overlap: Dict[str, Any] = {}
        self.column_design: Dict[str, Any] = {}
        self.group_col = group_col
        self.workflow = workflow
        self.samples_dict = defaultdict(SampleInfo)
        self.cellranger_input_dict: Dict[str, CellrangerInput] = {}
        self.raw_fq_dir = os.path.join(self.outdir, "common", "1_raw_data")
        self.raw_bam_dir = os.path.join(self.outdir, "common", "2_raw_bam")
        self._data_type_raw_dirs: set = set()


    def load_meta(self, meta:Union[Path,str]) -> pd.DataFrame:
        """Load metadata from a TSV or CSV file.

        Auto-detects the delimiter by comparing the counts of tabs and commas
        in the first 2048 bytes of the file.

        Args:
            meta: Path to the metadata file (TSV or CSV).

        Returns:
            pd.DataFrame: Parsed metadata table.
        """
        with open(meta, "r", encoding="utf-8") as f:
            head = f.read(2048)

        sep = "\t" if head.count("\t") >= head.count(",") else ","
        df = pd.read_csv(meta, sep=sep)

        base = os.path.dirname(os.path.abspath(str(meta)))
        for col in df.columns:
            df[col] = df[col].map(
                lambda v: os.path.join(base, str(v))
                if isinstance(v, str) and "/" in v and not os.path.isabs(v) else v)

        return df

    def build_design_pairs(
            self
        ) -> Tuple[List[DesignPair], List[CompareGroupPair]]:
        """
        Determine ctr/exp pairs based on the design stored in self.samples_dict.

        Design format:  ctr_TAG  or  ctrl_TAG  for control,  exp_TAG  for experiment.
        Tags are underscore-delimited token sets.  A control matches an experiment
        when their token sets intersect (i.e. they share at least one token).

        Examples (all produce a pair):
            ctrl_WT       + exp_WT          -> match (token "WT" shared)
            ctrl_WT_KO    + exp_WT          -> match (token "WT" shared)
            ctrl_WT_KO    + exp_KO          -> match (token "KO" shared)
            ctrl_WT_KO    + exp_WT_KO       -> match ("WT" and "KO" shared)

        No match:
            ctrl_WT       + exp_ABC         -> no common token
            ctrl_ABC      + exp_WT          -> no common token

        If multiple control samples share the same tag, only the first is used
        (a warning is logged).

        return a list of DesignPair objects and a list of CompareGroupPair objects
        """
        group_dict: Dict[Tuple[str, str], Dict[str, List[Tuple[str, SampleInfo]]]] = defaultdict(lambda: defaultdict(list))
        design_col = self.design_col
        for sample_key, info in self.samples_dict.items():
            design_val = getattr(info, design_col, "")
            if design_val is None:
                logger.info(f"{sample_key} design value is None, skipping it")
                continue
            if isinstance(design_val, bytes):
                design_val = design_val.decode("utf-8")

            if isinstance(design_val, float) and math.isnan(design_val):
                logger.info(f"{sample_key} design value is None, skipping it")
                continue
            design_val = str(design_val).strip()
            m  = DESIGN_PATTERN.match(design_val)
            if not m:
                logger.warning(f"Invalid design format for {sample_key}: {design_val}")
                continue
            role, contrast = m.groups()
            role = "ctr" if role in ("ctr", "ctrl") else "exp"
            dt = (getattr(info, "data_type", None) or "").strip().upper()
            group_dict[(dt, contrast)][role].append((sample_key, info))
        ctr_contrast_tokens = {key: set(key[1].split("_")) for key, roles in group_dict.items() if "ctr" in roles}
        exp_contrast_tokens = {key: set(key[1].split("_")) for key, roles in group_dict.items() if "exp" in roles}
        logger.debug(f"group_dict: {group_dict}")
        sample_pairs = []
        group_pairs = []
        seen = set()
        for exp_key, exp_token_set in exp_contrast_tokens.items():
            exp_dt, exp_contrast = exp_key
            matched_ctr_keys: List[Tuple[str, str]] = []
            for ctr_key, ctr_token_set in ctr_contrast_tokens.items():
                if ctr_key[0] != exp_dt:
                    continue
                shared_tokens = exp_token_set & ctr_token_set
                if shared_tokens:
                    non_rep_shared = {t for t in shared_tokens if not REP_PATTERN.match(t)}
                    if not non_rep_shared:
                        logger.warning(
                            f"Suspicious match: exp '{exp_contrast}' and ctr '{ctr_key[1]}' "
                            f"share only rep-like tokens {shared_tokens}. "
                            "Consider providing a 'group' column or adjusting design format."
                        )
                    matched_ctr_keys.append(ctr_key)
            if not matched_ctr_keys:
                logger.warning(f"No matching control found for exp group '{exp_contrast}'")
                continue
            for ctr_key in matched_ctr_keys:
                ctr_contrast = ctr_key[1]
                ctr_samples = group_dict[ctr_key]["ctr"]
                for exp_sample_key, exp_sample_info in group_dict[exp_key]["exp"]:
                    pair_key = (ctr_samples[0][0], exp_sample_key)
                    if pair_key in seen:
                        continue
                    seen.add(pair_key)
                    designPair = DesignPair(
                        organism=exp_sample_info.organism,
                        ctr_sample_id=ctr_samples[0][0],
                        exp_sample_id=exp_sample_key,
                        exp_group=exp_sample_info.group
                    )
                    sample_pairs.append(designPair)

                ctr_samples = group_dict[ctr_key]["ctr"]
                exp_samples = group_dict[exp_key]["exp"]
                ctr_group_name = ctr_samples[0][1].group if ctr_samples else f"{ctr_contrast}_ctr"
                exp_group_name = exp_samples[0][1].group if exp_samples else f"{exp_contrast}_exp"

                compare_group_pair = CompareGroupPair(
                    organism=exp_samples[0][1].organism if exp_samples else "UNKNOWN",
                    ctr_group_token=ctr_contrast,
                    exp_group_token=exp_contrast,
                    ctr_group_name=ctr_group_name,
                    exp_group_name=exp_group_name,
                    ctr_sample_ids=[k for k, _ in ctr_samples],
                    exp_sample_ids=[k for k, _ in exp_samples]
                )
                group_pairs.append(compare_group_pair)

        if exp_contrast_tokens and not group_pairs:
            logger.warning(
                "Design column has experimental samples but no group_pairs were generated. "
                "Check that control samples (ctr_/ctrl_) exist with matching tokens."
            )
        for gp in group_pairs:
            if gp.ctr_group_name == gp.exp_group_name:
                logger.warning(
                    f"Control and experimental group have the same name: '{gp.ctr_group_name}'. "
                    "group_pairs will collapse into a single key."
                )

        logger.debug(f"group_pairs: {group_pairs}")
        logger.debug(f"sample_pairs: {sample_pairs}")
        return sample_pairs, group_pairs

    def build_design_from_column(self) -> Dict[str, Any]:
        """Normalize the meta design column (ctr_/exp_TAG) into the design model.

        Shorthand semantics match build_design_pairs: tokens are paired inside
        each data_type/tissue partition by intersection. Comparisons and group
        names are separate: ``groups`` is the group registry registered from
        the group column (falling back to the grouped design value, then
        <tag>_ctr/_exp); same name with different samples gets a numeric
        suffix in claim order (mESC1, mESC2, ...). The ctr_/exp_ labels only
        drive pairing; they derive the comparisons (ref_group_vs_test_group,
        pairwise entries, test group resolved through the group registry).
        Blocks are built per tissue first, then normalized by
        column_design_to_v2 to the design v2 shape {groups: {group name:
        [sample keys, ...]}, comparisons: {<tissue>: {comparison name:
        {groups: [ref group, test group], ref: ref group}}}} (a tissue prefix
        disambiguates group names that collide across tissues); finally
        build_design_model_pairs derives group_pairs / designPairs (one
        sample pair = test-group sample <-> first ref-group sample).

        Returns
        -------
        dict
            Design v2 dict.
        """
        buckets: Dict[Tuple[str, str, str], List[Tuple[str, SampleInfo]]] = defaultdict(list)
        tags: Dict[str, Tuple[str, str, str]] = {}
        for sample_key, info in self.samples_dict.items():
            design_val = getattr(info, self.design_col, "")
            if design_val is None:
                continue
            if isinstance(design_val, bytes):
                design_val = design_val.decode("utf-8")
            if isinstance(design_val, float) and math.isnan(design_val):
                continue
            design_val = str(design_val).strip()
            role = contrast = None
            m = DESIGN_PATTERN.match(design_val)
            if m:
                role, contrast = m.groups()
                role = "ctr" if role in ("ctr", "ctrl") else "exp"
            elif design_val:
                logger.warning(f"Invalid design format for {sample_key}: {design_val}")
            grp = (getattr(info, "group", None) or "").strip()
            if not grp:
                if contrast is not None:
                    grp = f"{contrast}_{'ctr' if role == 'ctr' else 'exp'}"
                else:
                    grp = design_val
            if not grp:
                continue
            dt = (getattr(info, "data_type", None) or "").strip().upper()
            tissue = str(getattr(info, "tissue", None) or "UNKNOWN")
            key_str = str(sample_key)
            buckets[(tissue, dt, grp)].append((key_str, info))
            if contrast is not None:
                tags[key_str] = (dt, role, contrast)

        registry: Dict[str, Dict[str, List[str]]] = defaultdict(dict)
        names: Dict[Tuple[str, str, str], str] = {}
        claimants: Dict[Tuple[str, str], List[Tuple[str, str, str]]] = defaultdict(list)
        for key in sorted(buckets):
            claimants[(key[0], key[2])].append(key)
        taken: Dict[str, Set[str]] = defaultdict(set)
        for (tissue, base), keys in sorted(claimants.items()):
            if len(keys) == 1:
                taken[tissue].add(base)
                names[keys[0]] = base
        for (tissue, base), keys in sorted(claimants.items()):
            if len(keys) == 1:
                continue
            n = 0
            for key in keys:
                n += 1
                while f"{base}{n}" in taken[tissue]:
                    n += 1
                taken[tissue].add(f"{base}{n}")
                names[key] = f"{base}{n}"
        name_of: Dict[str, str] = {}
        tissue_of: Dict[str, str] = {}
        for key in sorted(buckets):
            tissue = key[0]
            registry[tissue][names[key]] = [k for k, _ in buckets[key]]
            for k, _ in buckets[key]:
                name_of[k] = names[key]
                tissue_of[k] = tissue

        out: Dict[str, Any] = {t: {"groups": reg, "comparisons": {}}
                               for t, reg in registry.items()}
        seen_contrasts: Dict[Tuple[str, str], Tuple[str, str]] = {}
        exp_by_tag: Dict[Tuple[str, str, str], List[str]] = defaultdict(list)
        ctr_by_tag: Dict[Tuple[str, str, str], List[str]] = defaultdict(list)
        for key, (dt, role, contrast) in tags.items():
            bucket = exp_by_tag if role == "exp" else ctr_by_tag
            bucket[(tissue_of[key], dt, contrast)].append(key)
        for ekey in sorted(exp_by_tag):
            tissue, dt, exp_tag = ekey
            exp_tokens = set(exp_tag.split("_"))
            for ckey in sorted(k for k in ctr_by_tag if k[0] == tissue and k[1] == dt):
                ctr_tag = ckey[2]
                shared = exp_tokens & set(ctr_tag.split("_"))
                if not shared:
                    continue
                if not {t for t in shared if not REP_PATTERN.match(t)}:
                    logger.warning(
                        f"Suspicious match: exp '{exp_tag}' and ctr '{ctr_tag}' "
                        f"share only rep-like tokens {shared}. "
                        "Consider providing a 'group' column or adjusting design format.")
                ctr_samples = ctr_by_tag[ckey]
                ctr_name = name_of[ctr_samples[0]]
                for exp_name in dict.fromkeys(name_of[k] for k in exp_by_tag[ekey]):
                    cname = f"{ctr_name}_vs_{exp_name}"
                    entry = {"groups": [ctr_name, exp_name], "ref": ctr_name}
                    scope = out[tissue]
                    prev = seen_contrasts.get((tissue, cname))
                    if prev is not None:
                        if prev == (ctr_tag, exp_tag) or scope["comparisons"].get(cname) == entry:
                            continue
                        logger.warning(
                            f"design column: duplicate contrast '{cname}' from tags "
                            f"{prev} and {(ctr_tag, exp_tag)}; merging into one comparison.")
                        continue
                    seen_contrasts[(tissue, cname)] = (ctr_tag, exp_tag)
                    scope["comparisons"][cname] = entry

        if any(v[1] in ("ctr", "exp") for v in tags.values()) and not any(
                b["comparisons"] for b in out.values()):
            logger.warning(
                "Design column has ctr_/exp_ values but no comparison was derived. "
                "Check that control samples (ctr_/ctrl_) exist with matching tags.")
        out = column_design_to_v2(out)
        self.column_design = out
        return out

    def build_design_model_pairs(
            self,
            design: Dict[str, Any],
        ) -> Tuple[List[DesignPair], List[CompareGroupPair]]:
        """Derive group_pairs and designPairs from a design model.

        Expansion matches the rule layer's pairwise view in
        common.smk::comparison_design() (four codings; derived name =
        ref_group_vs_test_group, helmert's reference side is prev_mean):

            consecutive  adjacent pairs (the earlier group is the reference)
            vs_ref       every other group vs ref (default: first in groups)
            all_pairs    all pairs, the earlier group is the reference
            helmert      group k vs the pooled samples of the previous k-1

        designPairs (per-sample pairs) are derived from pairwise entries only:
        test sample <-> first control sample of that contrast (same semantics
        as the old build_design_pairs); multi-group series derive no
        per-sample pairs.

        Validation (semantic errors raise, as strict as the rule layer):
        scope key = the sample's tissue attribute (default UNKNOWN); group
        samples must be non-empty, duplicate-free and resolvable (sample key
        or unique sample name; a name reused across data_types needs the
        <sample_id>|<data_type> key), and share one data_type; within a
        comparison the groups must be sample-disjoint, ref in groups, coding
        valid; duplicate derived names must resolve to identical content
        (several entries sharing one contrast derive it once), otherwise they
        raise.

        Shape (design v2, the only legal one): {groups (flat, global),
        comparisons: {<tissue>: {<comparison name>: entry}}, overlap?, tests?}
        - the scope key comes from the nested keys of comparisons (= the
        samples' tissue attribute); unreferenced global groups still get
        group-level validation; the legacy per-tissue flat shape is rejected.
        The top-level overlap block is passed through verbatim (analysis name
        -> derived contrast list, i.e. the module overlap_analyses shape) with
        every member checked to be a derived `<comparison name>.<ref_vs_test>`
        of this design; on failure all legal derived names are printed. The
        result is also stored on self.design_overlap.

        Parameters
        ----------
        design : dict
            Design model (sample_params.design shape).

        Returns
        -------
        tuple of list
            (designPairs, group_pairs).
        """
        shape = normalize_design(design)
        design = shape.scopes

        def _gpath(scope) -> str:
            """Error-path prefix for the flat global group registry."""
            return "design.groups"

        def _cpath(scope, cname) -> str:
            """Error-path prefix for one comparison entry."""
            return f"design.comparisons.{scope}.{cname}"
        keys_by_name: Dict[str, List[str]] = defaultdict(list)
        for key, info in self.samples_dict.items():
            keys_by_name[str(key)].append(key)
            display = str(getattr(info, "sample_id", "") or "").strip()
            if display and display != str(key):
                keys_by_name[display].append(key)

        def _tissue_of(key) -> str:
            """Tissue of a sample key (UNKNOWN when unset)."""
            return str(getattr(self.samples_dict[key], "tissue", None) or "UNKNOWN")

        def _resolve_one(name: str, where: str) -> str:
            """Resolve a sample name to its unique sample key, or raise."""
            matched = keys_by_name.get(str(name)) or []
            if not matched:
                raise ValueError(
                    f"{where}: sample '{name}' is not a sample in the meta "
                    f"(known: {sorted(set(keys_by_name))})")
            if len(matched) > 1:
                raise ValueError(
                    f"{where}: sample '{name}' spans several data_types "
                    f"({matched}); use the unique key '<sample_id>|<data_type>'")
            return matched[0]

        codings = ("consecutive", "vs_ref", "all_pairs", "helmert")
        sample_pairs: List[DesignPair] = []
        group_pairs: List[CompareGroupPair] = []
        seen_pairs: Set[Tuple[str, str]] = set()
        derived_names: Dict[str, Tuple[str, str, Tuple[str, ...],
                                       Tuple[str, ...]]] = {}
        legal_keys: Set[str] = set()

        def _check_group(gname, samples, where, scope=None):
            """Validate one group: non-empty, resolvable, duplicate-free, one data_type and one tissue.

            When ``scope`` is given, the tissue must equal the scope key (under
            v2 the scope is the nested key of comparisons).

            Returns
            -------
            tuple of (list of str, str)
                Resolved sample keys and their tissue.
            """
            if not isinstance(samples, (list, tuple)) or not samples:
                raise ValueError(f"{where}: needs a non-empty sample list")
            keys: List[str] = []
            dts: Set[str] = set()
            for s in samples:
                if not isinstance(s, str) or not s:
                    raise ValueError(f"{where}: every sample must be a non-empty str")
                key = _resolve_one(s, where)
                if key in keys:
                    raise ValueError(
                        f"{where}: duplicate sample in group: {list(samples)}")
                keys.append(key)
                dts.add(str(getattr(self.samples_dict[key], "data_type", None)
                            or "").strip().upper())
            dts.discard("")
            if len(dts) > 1:
                raise ValueError(
                    f"{where}: samples span several data_types {sorted(dts)}; "
                    "one group belongs to one data_type")
            tissues = {_tissue_of(k) for k in keys}
            if len(tissues) > 1:
                raise ValueError(
                    f"{where}: samples span several tissues {sorted(tissues)}; "
                    "samples within one entry must share a tissue")
            (tissue,) = tissues
            if scope is not None and tissue != str(scope):
                raise ValueError(
                    f"{where}: samples belong to tissue '{tissue}', not the "
                    f"scope key '{scope}' (scope = the samples' tissue attribute, "
                    "UNKNOWN when unset; no tissue column means a single scope)")
            return keys, tissue

        referenced = {g for b in design.values()
                      for g in (b.get("groups") or {})}
        for gname, samples in shape.groups.items():
            if str(gname).startswith("_") or gname in referenced:
                continue
            _check_group(gname, samples, f"design.groups.{gname}")

        for scope, block in design.items():
            if str(scope).startswith("_"):
                continue
            if not isinstance(block, dict):
                raise ValueError(f"design.{scope}: entry must be an object")
            registry = block.get("groups") or {}
            comparisons = block.get("comparisons") or {}
            if not registry:
                raise ValueError(
                    f"design.{scope}.groups is empty — register at least 2 groups")

            resolved: Dict[str, List[str]] = {}
            for gname, samples in registry.items():
                resolved[gname], _ = _check_group(
                    gname, samples, f"{_gpath(scope)}.{gname}", scope)

            def _resolve(names):
                """Resolve a list of group names to their pooled sample keys."""
                out: List[str] = []
                for n in names:
                    out.extend(resolved[n])
                return out

            for cname, entry in comparisons.items():
                if str(cname).startswith("_"):
                    continue
                where = _cpath(scope, cname)
                if not isinstance(entry, dict):
                    raise ValueError(f"{where}: entry must be an object")
                names = entry.get("groups") or []
                if not isinstance(names, (list, tuple)) or len(names) < 2:
                    raise ValueError(
                        f"{where}: 'groups' needs an ordered list of >= 2 group names")
                if any(not isinstance(n, str) or not n for n in names):
                    raise ValueError(
                        f"{where}: every group name must be a non-empty str")
                if len(set(names)) != len(names):
                    raise ValueError(f"{where}: duplicate group name in {list(names)}")
                unknown = [n for n in names if n not in resolved]
                if unknown:
                    raise ValueError(
                        f"{where}: groups not registered in {_gpath(scope)}: "
                        f"{unknown}")
                ref = entry.get("ref") or None
                if ref is not None and ref not in names:
                    raise ValueError(
                        f"{where}: ref '{ref}' is not one of {list(names)}")
                coding = entry.get("coding") or "consecutive"
                if coding not in codings:
                    raise ValueError(
                        f"{where}: unknown coding {coding!r} — valid: {list(codings)}")

                seen: Dict[str, str] = {}
                for n in names:
                    for s in resolved[n]:
                        if s in seen:
                            raise ValueError(
                                f"{where}: sample '{s}' claimed by both "
                                f"'{seen[s]}' and '{n}'")
                        seen[s] = n

                pairs = expand_comparison_pairs(names, ref, coding)

                for dname, ctrl, test, ctrl_names, test_names in pairs:
                    legal_keys.add(f"{cname}.{dname}")
                    ctr_keys = _resolve(ctrl_names)
                    exp_keys = _resolve(test_names)
                    prev = derived_names.get(dname)
                    if prev is not None:
                        prev_scope, prev_cname, prev_ctr, prev_exp = prev
                        if (prev_ctr, prev_exp) != (tuple(ctr_keys),
                                                    tuple(exp_keys)):
                            raise ValueError(
                                f"{where}: derived contrast '{dname}' collides "
                                f"with {_cpath(prev_scope, prev_cname)}: same "
                                "name, different samples "
                                "(group names reused across scopes?) — "
                                "rename the group")
                        continue
                    derived_names[dname] = (str(scope), cname,
                                            tuple(ctr_keys), tuple(exp_keys))
                    organism = self.samples_dict[exp_keys[0]].organism or "UNKNOWN"
                    group_pairs.append(CompareGroupPair(
                        organism=organism,
                        ctr_group_token=ctrl,
                        exp_group_token=test,
                        ctr_group_name=ctrl,
                        exp_group_name=test,
                        ctr_sample_ids=ctr_keys,
                        exp_sample_ids=exp_keys,
                    ))
                    if len(names) == 2:
                        for exp_key in exp_keys:
                            pair_key = (ctr_keys[0], exp_key)
                            if pair_key in seen_pairs:
                                continue
                            seen_pairs.add(pair_key)
                            sample_pairs.append(DesignPair(
                                organism=organism,
                                ctr_sample_id=ctr_keys[0],
                                exp_sample_id=exp_key,
                                exp_group=self.samples_dict[exp_key].group,
                            ))

        self.design_overlap = self._check_overlap(shape.overlap, legal_keys)
        logger.debug(f"design-derived group_pairs: {group_pairs}")
        logger.debug(f"design-derived designPairs: {sample_pairs}")
        return sample_pairs, group_pairs

    @staticmethod
    def _check_overlap(overlap: Dict[str, Any], legal_keys: Set[str]) -> Dict[str, Any]:
        """Validate the top-level overlap block and pass it through verbatim.

        Each member must resolve to a `<comparison name>.<ref_vs_test>` derived
        by this design; failures are reported fail-fast with all legal derived
        names.

        Returns
        -------
        dict
            {analysis name: [derived contrast string, ...]}.
        """
        overlap = overlap or {}
        legal = sorted(legal_keys)
        checked: Dict[str, Any] = {}
        for aname, members in overlap.items():
            if str(aname).startswith("_"):
                continue
            where = f"design.overlap.{aname}"
            if not isinstance(members, (list, tuple)) or not members:
                raise ValueError(
                    f"{where}: needs a non-empty list of derived contrast "
                    "strings `<comparison name>.<ref_vs_test>`")
            bad: List[Any] = []
            for m in members:
                if not isinstance(m, str) or m not in legal_keys:
                    bad.append(m)
            if bad:
                raise ValueError(
                    f"{where}: member(s) {bad} are not derived contrasts of "
                    f"this design — legal derived contrasts ({len(legal)}): "
                    f"{legal}")
            checked[str(aname)] = list(members)
        return checked

    def _row_workflow(self, df_sample: pd.DataFrame, col: str = "workflow") -> Optional[str]:
        """Workflow name for resolve_genome's workflow-aware species mapping:
        the row's workflow cell wins; the instance-level default (the run's
        workflow, passed by the caller) is the fallback."""
        if col in df_sample.columns:
            w = df_sample[col].values[0]
            if w is not None and not (isinstance(w, float) and math.isnan(w)) and str(w).strip():
                return str(w).strip()
        return self.workflow

    @staticmethod
    def _parse_assay(assay_raw: Any) -> Optional[str]:
        """Resolve one sample's sequencing assay type from a raw meta cell.

        Returns the stripped string (e.g. "WGS", "Exome", "Panel"), or None
        when the cell is absent/empty/NaN.
        """
        if assay_raw is None or (isinstance(assay_raw, float) and math.isnan(assay_raw)):
            return None
        s = str(assay_raw).strip()
        return s or None

    @staticmethod
    def _parse_strain(strain_raw: Any) -> Optional[str]:
        """Resolve one sample's mouse strain name from a raw meta cell.

        Returns the stripped string (e.g. "129P2_OlaHsd"), or None when the
        cell is absent/empty/NaN. Shared by every prepare_*_meta path so the
        ``strain`` column survives regardless of the input modality.
        """
        if strain_raw is None or (isinstance(strain_raw, float) and math.isnan(strain_raw)):
            return None
        s = str(strain_raw).strip()
        return s or None

    @staticmethod
    def _parse_data_type(data_type_raw: Any) -> Optional[str]:
        """Resolve one sample's data type (DNA/RNA) from a raw meta cell.

        Case-insensitive; returns the normalized upper-case token ("DNA" or
        "RNA"), or None when the cell is absent/empty/NaN. Unknown tokens
        raise immediately so typos do not silently fall back to the shared
        staging dir.
        """
        if data_type_raw is None or (isinstance(data_type_raw, float) and math.isnan(data_type_raw)):
            return None
        s = str(data_type_raw).strip().upper()
        if not s:
            return None
        if s not in ("DNA", "RNA"):
            raise ValueError(f"Unknown data_type '{data_type_raw}'; expected DNA or RNA")
        return s

    def _raw_fq_dir_for(self, data_type: Optional[str]) -> str:
        """Raw staging root for one sample's data_type.

        DNA/RNA rows route to {outdir}/{DNA|RNA}/common/1_raw_data (the
        multi-chain workflows' layout, e.g. DR); rows without a data_type
        keep the shared {outdir}/common/1_raw_data so single-chain workflows
        are unaffected. Used roots are remembered for _collect_raw_files.
        """
        if data_type in ("DNA", "RNA"):
            raw_dir = os.path.join(self.outdir, data_type, "common", "1_raw_data")
            self._data_type_raw_dirs.add(raw_dir)
            return raw_dir
        return self.raw_fq_dir

    def _collect_raw_files(self) -> List[str]:
        """Collect resolved input file paths from the raw staging dirs.

        Scans the shared raw_fq_dir plus every per-data_type staging root
        (e.g. {outdir}/DNA/common/1_raw_data) that received links, and returns
        resolved paths for container bind-mounting.
        """
        result: List[str] = []
        for raw_fq_dir in [self.raw_fq_dir, *sorted(self._data_type_raw_dirs)]:
            raw_fq_dir = os.fspath(raw_fq_dir)
            if not os.path.isdir(raw_fq_dir):
                continue
            for sample_id in sorted(os.listdir(raw_fq_dir)):
                sample_dir = os.path.join(raw_fq_dir, sample_id)
                if not os.path.isdir(sample_dir):
                    continue

                for filename in sorted(os.listdir(sample_dir)):
                    filepath = os.path.join(sample_dir, filename)
                    if os.path.isfile(filepath):
                        result.append(os.path.realpath(filepath))
        return result


    @staticmethod
    def _parse_design(
            design_raw: Any = None,
            group_raw: Any = None,
        ) -> Tuple[str, Optional[str]]:
        """Resolve one sample's design string and group from raw meta cells.

        Args:
            design_raw: Raw design cell value (e.g. ``"ctr_WT"``, ``"exp_KO"``).
                Missing/NaN values resolve to ``""``.
            group_raw: Raw group cell value. When absent, empty, or NaN, the
                group falls back to the design tag (the text after the
                ctr_/ctrl_/exp_ prefix, underscores replaced by spaces) when
                the design matches DESIGN_PATTERN.

        Returns:
            Tuple of (design, group): the cleaned design string and the group
            name, or ``None`` when no group can be determined.
        """
        design = ""
        if design_raw is not None and not pd.isna(design_raw):
            if isinstance(design_raw, bytes):
                design_raw = design_raw.decode("utf-8")
            design = str(design_raw)
        group: Optional[str] = None
        if group_raw is not None and not pd.isna(group_raw):
            group_str = str(group_raw).strip()
            if group_str:
                group = group_str
        if group is None:
            m = DESIGN_PATTERN.match(design.strip())
            if m:
                group = m.group(2).replace("_", " ")
        return design, group

    def prepare_fastq_meta(
            self,
            df: pd.DataFrame,
            sample_id_col:str = 'sample_id',
            data_id_col:str = 'data_id',
            design_col:str = 'design',
            fastq_r1_col:str = 'fastq_1',
            fastq_r2_col:str = "fastq_2",
            assay_col:str = "assay",
            data_type_col:str = "data_type",
            organism_col:str = "organism",
            workflow_col:str = "workflow",
            group_col:str = "group",
            contaminated_organism_col:str = "contaminated_organism"
            ) -> None:
        """Prepare FASTQ metadata from a dataframe with explicit file paths.

        Handles the sample_id ↔ data_id relationship:
          - One-to-one: symlink the FASTQ to raw_fq_dir/{sample_id}/{sample_id}_{1,2}.fq.gz
          - One-to-many: cat-merge multiple data_id FASTQs into a single file per read

        data_type routing: rows carrying a data_type cell (DNA/RNA) stage into
        {outdir}/{DNA|RNA}/common/1_raw_data instead of the shared raw_fq_dir.

        Populates samples_dict with sample_id, layout (PE/SE), fastq_1, fastq_2,
        design, organism, workflow, data_type, and group.

        Args:
            df: Metadata dataframe with at least sample_id, fastq_1, fastq_2 columns.
            sample_id_col: Column name for sample identifier.
            data_id_col: Column name for per-FASTQ identifier. Defaults to sample_id if absent.
            design_col: Column name for experimental design (e.g. ctr_age, exp_age).
            fastq_r1_col: Column name for R1 FASTQ path.
            fastq_r2_col: Column name for R2 FASTQ path.
            organism_col: Column name for organism.
            workflow_col: Column name for workflow identifier.
            group_col: Column name for sample group.
        """

        if data_id_col not in df.columns:
            df[data_id_col] = df[sample_id_col]

        if not self.fastq_required_cols.issubset(df.columns):
            raise ValueError(f"Metadata must contain columns: {self.fastq_required_cols}")

        _name_dts: Dict[str, set] = {}
        if data_type_col in df.columns:
            df = df.copy()
            df["__data_type_norm"] = [
                self._parse_data_type(v) or "" for v in df[data_type_col].values
            ]
            for _sid, _dt in zip(df[sample_id_col].values, df["__data_type_norm"].values):
                _name_dts.setdefault(str(_sid).strip(), set()).add(_dt)
            df_group = df.groupby([sample_id_col, "__data_type_norm"])
        else:
            df_group = df.groupby(sample_id_col)

        for group_key, df_sample in df_group:
            if isinstance(group_key, tuple):
                sample_id = str(group_key[0]).strip()
                group_dt = group_key[1]
            else:
                sample_id = str(group_key).strip()
                group_dt = ""
            if ' ' in sample_id or '\t' in sample_id:
                raise ValueError(f"sample_id '{sample_id}' contains whitespace, please remove it from meta file")
            sample_key = (f"{sample_id}|{group_dt}"
                          if len(_name_dts.get(sample_id, {group_dt})) > 1 else sample_id)
            data_ids = df_sample[data_id_col].values
            if len(data_ids) < 1:
                raise ValueError(f"something wrong: {sample_id} have no {data_id_col} meta")

            self.samples_dict[sample_key].sample_id = sample_id
            design_value, group_value = self._parse_design(
                df_sample[design_col].values[0] if design_col in df_sample.columns else None,
                df_sample[group_col].values[0] if group_col in df_sample.columns else None,
            )
            self.samples_dict[sample_key].design = design_value
            self.samples_dict[sample_key].group = group_value
            self.samples_dict[sample_key].assay = self._parse_assay(
                df_sample[assay_col].values[0] if assay_col in df_sample.columns else None)
            self.samples_dict[sample_key].strain = self._parse_strain(df_sample["strain"].values[0] if "strain" in df_sample.columns else None)
            data_type_value = self._parse_data_type(
                df_sample[data_type_col].values[0] if data_type_col in df_sample.columns else None)
            self.samples_dict[sample_key].data_type = data_type_value
            raw_fq_dir = self._raw_fq_dir_for(data_type_value)
            host_organism_value = "UNKNOWN"
            try:
                host_organism_value = str(df_sample[organism_col].values[0]) if organism_col in df_sample.columns else "UNKNOWN"
                contaminated_organism_raw = df_sample[contaminated_organism_col].values[0] if contaminated_organism_col in df_sample.columns else None
                self.samples_dict[sample_key].organism = resolve_genome(
                    host_organism_value, workflow=self._row_workflow(df_sample, workflow_col))
                if contaminated_organism_raw is not None and not pd.isna(contaminated_organism_raw) and str(contaminated_organism_raw).strip():
                    self.samples_dict[sample_key].contaminated_organism = resolve_genome(
                        str(contaminated_organism_raw), workflow=self._row_workflow(df_sample, workflow_col))
                else:
                    self.samples_dict[sample_key].contaminated_organism = None
            except ValueError as e:
                logger.error(f"Failed to resolve genome for organism '{host_organism_value}' in sample '{sample_id}': {e}")
                self.samples_dict[sample_key].organism = "UNKNOWN"
                self.samples_dict[sample_key].contaminated_organism = None
            workflow_value = str(df_sample[workflow_col].values[0]) if workflow_col in df_sample.columns else None
            self.samples_dict[sample_key].workflow = workflow_value
            if len(data_ids) == 1:
                logger.info(f"Detect the relationship between {sample_id} and {data_ids[0]} is one-to-one")
                origin_r1 = str(df_sample[fastq_r1_col].values[0]) if fastq_r1_col in df_sample.columns else None
                origin_r2 = str(df_sample[fastq_r2_col].values[0]) if fastq_r2_col in df_sample.columns else None
                origin_r1 = origin_r1 if origin_r1 and os.path.exists(origin_r1) else None
                origin_r2 = origin_r2 if origin_r2 and os.path.exists(origin_r2) else None

                if origin_r1 and origin_r2:
                    logger.info(f"Detect {data_ids[0]} is Paired END")
                    self.samples_dict[sample_key].layout = Layout.PE
                    rename_r1 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}_1.fq.gz")
                    rename_r2 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}_2.fq.gz")
                    self._link_file(origin_r1,rename_r1)
                    self._link_file(origin_r2,rename_r2)
                    self.samples_dict[sample_key].fastq_1 = rename_r1
                    self.samples_dict[sample_key].fastq_2 = rename_r2
                elif origin_r1:
                    logger.info(f"Detect {data_ids[0]} is Single End")
                    self.samples_dict[sample_key].layout = Layout.SE
                    rename_r1 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}.single.fq.gz")
                    self._link_file(origin_r1,rename_r1)
                    self.samples_dict[sample_key].fastq_1 = rename_r1
                else:
                    logger.warning(f"{sample_id} have no fastqs, skip it")
                    continue
            elif len(data_ids) > 1:
                logger.info(f"Detect the relationship between {sample_id} and {data_ids[0]} is one-to-many")
                origin_r1_list = sorted([r for r in df_sample[fastq_r1_col].values if pd.notna(r)])
                origin_r2_list = sorted([r for r in df_sample[fastq_r2_col].values if pd.notna(r)]) if fastq_r2_col in df_sample.columns else []

                origin_r1_list_path = [r1 for r1 in origin_r1_list]
                origin_r2_list_path = [r2 for r2 in origin_r2_list]

                if len(origin_r1_list_path) > 0 and len(origin_r2_list_path) > 0:
                    logger.info(f"Detect the fastq of {sample_id} is Paired END")
                    self.samples_dict[sample_key].layout = Layout.PE
                    merge_rename_r1 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}_1.fq.gz")
                    merge_rename_r2 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}_2.fq.gz")
                    self._merge_files(origin_r1_list_path, merge_rename_r1)
                    self._merge_files(origin_r2_list_path, merge_rename_r2)
                    self.samples_dict[sample_key].fastq_1 = merge_rename_r1
                    self.samples_dict[sample_key].fastq_2 = merge_rename_r2
                elif len(origin_r1_list_path) > 0:
                    logger.info(f"Detect the fastq of {sample_id} is Single END")
                    self.samples_dict[sample_key].layout = Layout.SE
                    merge_rename_r1 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}.single.fq.gz")
                    self._merge_files(origin_r1_list_path, merge_rename_r1)
                    self.samples_dict[sample_key].fastq_1 = merge_rename_r1
                else:
                    logger.warning(f"{sample_id} have no fastqs, skip it")
                    continue
            else:
                logger.warning(f"{sample_id} have no fastqs, skip it")
                continue

    def prepare_bam_meta(
        self, df: pd.DataFrame,
        sample_id_col: str = 'sample_id',
        bam_col: str = 'bam',
        pbi_col: str = 'pbi',
        bai_col: str = 'bai',
        design_col: str = 'design',
        assay_col: str = "assay",
        group_col: str = 'group'
    ) -> None:
        """Prepare BAM metadata: symlink BAM files per sample. may be used for PacBio CCS data or other BAM-based workflows.
        Args:
            df: Metadata dataframe with sample_id, bam, pbi columns.
            sample_id_col: Column name for sample identifier.
            bam_col: Column name for BAM file path.
            pbi_col: Column name for PBI index file path.

            bai_col: Column name for BAI index file path.
            design_col: Column name for experimental design (e.g. ctrl_WT, exp_KO).
            group_col: Column name for sample group.

        Raises:
            ValueError: If required columns (sample_id, bam, pbi) are missing.
        """
        if self.pacbio_required_cols.issubset(df.columns):
            for sample_id, df_sample in df.groupby(sample_id_col):
                sample_id = str(sample_id).strip()
                if ' ' in sample_id or '\t' in sample_id:
                    raise ValueError(f"sample_id '{sample_id}' contains whitespace, please remove it from meta file")
                bam_path = str(df_sample[bam_col].values[0]) if bam_col in df_sample.columns else None
                pbi_path = str(df_sample[pbi_col].values[0]) if pbi_col in df_sample.columns else None
                organism = str(df_sample.get('organism', pd.Series(["UNKNOWN"])).values[0])
                tissue = str(df_sample.get('tissue', pd.Series(["UNKNOWN"])).values[0])
                self.samples_dict[sample_id].tissue = tissue
                design_value, group_value = self._parse_design(
                    df_sample[design_col].values[0] if design_col in df_sample.columns else None,
                    df_sample[group_col].values[0] if group_col in df_sample.columns else None,
                )
                self.samples_dict[sample_id].design = design_value
                self.samples_dict[sample_id].group = group_value
                self.samples_dict[sample_id].assay = self._parse_assay(
                    df_sample[assay_col].values[0] if assay_col in df_sample.columns else None)
                self.samples_dict[sample_id].strain = self._parse_strain(df_sample["strain"].values[0] if "strain" in df_sample.columns else None)
                try:
                    self.samples_dict[sample_id].organism = resolve_genome(organism, workflow=self._row_workflow(df_sample))
                except ValueError as e:
                    logger.error(f"Failed to resolve genome for organism '{organism}' in sample '{sample_id}': {e}")
                    self.samples_dict[sample_id].organism = "UNKNOWN"
                if not bam_path or not os.path.exists(bam_path) or not pbi_path or not os.path.exists(pbi_path):
                    logger.warning(f"{sample_id} is missing BAM path or PBI path, skipping.")
                    continue
                else:
                    logger.debug(f"Preparing PacBio metadata for sample {sample_id}: BAM={bam_path}, PBI={pbi_path}")

                    target_bam = os.path.join(self.raw_fq_dir, sample_id, f"{sample_id}.bam")
                    target_pbi = os.path.join(self.raw_fq_dir, sample_id, f"{sample_id}.bam.pbi")

                    self._link_file(bam_path, target_bam)
                    self._link_file(pbi_path, target_pbi)

                    self.samples_dict[sample_id].sample_id = sample_id
                    self.samples_dict[sample_id].pacbio_bam = target_bam
                    self.samples_dict[sample_id].pacbio_pbi = target_pbi
                    self.samples_dict[sample_id].layout = Layout.SE
        elif self.bam_required_cols.issubset(df.columns):
            for sample_id, df_sample in df.groupby(sample_id_col):
                sample_id = str(sample_id).strip()
                if ' ' in sample_id or '\t' in sample_id:
                    raise ValueError(f"sample_id '{sample_id}' contains whitespace, please remove it from meta file")
                bam_path = str(df_sample[bam_col].values[0]) if bam_col in df_sample.columns else None
                bai_path = str(df_sample[bai_col].values[0]) if bai_col in df_sample.columns else None
                organism = str(df_sample.get('organism', pd.Series(["UNKNOWN"])).values[0])
                tissue = str(df_sample.get('tissue', pd.Series(["UNKNOWN"])).values[0])
                cellranger_dir = str(df_sample.get('cellranger_dir', pd.Series([None])).values[0])
                self.samples_dict[sample_id].tissue = tissue
                self.samples_dict[sample_id].cellranger_dir = cellranger_dir
                design_value, group_value = self._parse_design(
                    df_sample[design_col].values[0] if design_col in df_sample.columns else None,
                    df_sample[group_col].values[0] if group_col in df_sample.columns else None,
                )
                self.samples_dict[sample_id].design = design_value
                self.samples_dict[sample_id].group = group_value
                self.samples_dict[sample_id].assay = self._parse_assay(
                    df_sample[assay_col].values[0] if assay_col in df_sample.columns else None)
                self.samples_dict[sample_id].strain = self._parse_strain(df_sample["strain"].values[0] if "strain" in df_sample.columns else None)
                try:
                    self.samples_dict[sample_id].organism = resolve_genome(organism, workflow=self._row_workflow(df_sample))
                except ValueError as e:
                    logger.error(f"Failed to resolve genome for organism '{organism}' in sample '{sample_id}': {e}")
                    self.samples_dict[sample_id].organism = "UNKNOWN"
                if cellranger_dir and os.path.exists(cellranger_dir):
                    logger.debug(f"Sample {sample_id} has a cellranger_dir specified: {cellranger_dir}. skipping BAM/BAI validation for this sample.")
                    self.samples_dict[sample_id].sample_id = sample_id
                    self.samples_dict[sample_id].layout = Layout.SE
                    target_dir = os.path.join(self.raw_bam_dir, sample_id)
                    self._link_file(cellranger_dir, target_dir)
                    continue
                if not bam_path or not os.path.exists(bam_path) or not bai_path or not os.path.exists(bai_path):
                    logger.warning(f"{sample_id} is missing BAM path or BAI path, skipping.")
                    continue
                logger.debug(f"Preparing BAM metadata for sample {sample_id}: BAM={bam_path}")
                self.samples_dict[sample_id].sample_id = sample_id
                self.samples_dict[sample_id].layout = Layout.SE
                target_bam = os.path.join(self.raw_bam_dir, sample_id, f"{sample_id}.bam")
                target_bai = os.path.join(self.raw_bam_dir, sample_id, f"{sample_id}.bam.bai")
                self._link_file(bam_path, target_bam)
                self._link_file(bai_path, target_bai)
                self.samples_dict[sample_id].bam = target_bam
                self.samples_dict[sample_id].bai = target_bai
        else:
            raise ValueError(f"Metadata must contain either columns: {self.pacbio_required_cols} or {self.bam_required_cols}")

    def prepare_ms_meta(
            self,
            df: pd.DataFrame,
            sample_id_col: str = 'sample_id',
            ms_file_col: str = 'ms_file',
            design_col: str = 'design',
            assay_col: str = "assay",
            group_col: str = 'group',
        ) -> None:
        """Prepare Mass Spectrometry metadata: symlink MS files per sample.

        Supports .raw, .mzML, .mgf and other MS file formats.

        Args:
            df: Metadata dataframe with sample_id and ms_file columns.
            sample_id_col: Column name for sample identifier.
            ms_file_col: Column name for MS file path.
            design_col: Column name for experimental design (e.g. ctrl_WT, exp_KO).
            group_col: Column name for sample group.

        Raises:
            ValueError: If ms_file_col is missing from df.
        """
        if ms_file_col not in df.columns:
            raise ValueError(f"Metadata must contain column: {ms_file_col}")
        for sample_id, df_sample in df.groupby(sample_id_col):
            sample_id = str(sample_id).strip()
            if ' ' in sample_id or '\t' in sample_id:
                raise ValueError(f"sample_id '{sample_id}' contains whitespace, please remove it from meta file")
            host_organism_value = str(df_sample.get('organism', pd.Series(["UNKNOWN"])).values[0])
            try:
                organism = resolve_genome(host_organism_value, workflow=self._row_workflow(df_sample))
            except ValueError as e:
                logger.error(f"Failed to resolve genome for organism '{host_organism_value}' in sample '{sample_id}': {e}")
                organism = "UNKNOWN"
            self.samples_dict[sample_id].organism = organism
            design_value, group_value = self._parse_design(
                df_sample[design_col].values[0] if design_col in df_sample.columns else None,
                df_sample[group_col].values[0] if group_col in df_sample.columns else None,
            )
            self.samples_dict[sample_id].design = design_value
            self.samples_dict[sample_id].group = group_value
            self.samples_dict[sample_id].assay = self._parse_assay(
                df_sample[assay_col].values[0] if assay_col in df_sample.columns else None)
            self.samples_dict[sample_id].strain = self._parse_strain(df_sample["strain"].values[0] if "strain" in df_sample.columns else None)
            ms_file_path = str(df_sample[ms_file_col].values[0]) if ms_file_col in df_sample.columns else None

            if not ms_file_path or not os.path.exists(ms_file_path):
                logger.warning(f"{sample_id} is missing MS file path or file does not exist, skipping.")
                continue
            suffix = os.path.splitext(ms_file_path)[1]
            target_ms_file = os.path.join(self.raw_fq_dir, sample_id, f"{sample_id}{suffix}")

            self._link_file(ms_file_path, target_ms_file)

            self.samples_dict[sample_id].sample_id = sample_id
            self.samples_dict[sample_id].ms_file = target_ms_file
            logger.info(f"Prepared MS metadata for sample {sample_id}")

    def prepare_scRNAseq_meta(
        self,
        df: pd.DataFrame,
        sample_id_col: str = 'sample_id',
        fastq_dir_col: str = 'fastq_dir',
        sample_prefix_col: str = 'sample_prefix',
        fq_pattern: str = r"_R?([12])_\d+\.f(ast)?q\.gz$",
    ):
        """Prepare scRNA-seq metadata: scan fastq_dir, merge multi-lane R1/R2.

        For each sample:
          1. Find all FASTQ files matching sample_prefix + fq_pattern in fastq_dir
          2. Single-lane: symlink to raw_fq_dir/{sample_id}/{sample_id}_{1,2}.fq.gz
          3. Multi-lane: cat-merge all R1 into one file, all R2 into one file
          4. Populate samples_dict with merged paths, layout=PE, cellranger fastq_dir

        Output structure:
          raw_fq_dir/{sample_id}/{sample_id}_1.fq.gz  (merged R1)
          raw_fq_dir/{sample_id}/{sample_id}_2.fq.gz  (merged R2)

        Args:
            fq_pattern: regex to match FASTQ filenames and capture read number (1 or 2).
                        Default matches Illumina naming: _R1_001.fastq.gz, _R2_002.fastq.gz
        """
        required = {sample_id_col, fastq_dir_col, sample_prefix_col}
        if not required.issubset(df.columns):
            raise ValueError(f"Metadata must contain columns: {required}")

        for _, row in df.iterrows():
            sample_id = str(row[sample_id_col]).strip()
            if ' ' in sample_id or '\t' in sample_id:
                raise ValueError(f"sample_id '{sample_id}' contains whitespace, please remove it from meta file")
            fastq_dir = Path(row[fastq_dir_col])
            sample_prefix = str(row[sample_prefix_col])
            try:
                _wf = row.get("workflow")
                _wf = str(_wf).strip() if _wf is not None and not pd.isna(_wf) and str(_wf).strip() else self.workflow
                organism = resolve_genome(str(row.get("organism", "UNKNOWN")), workflow=_wf)
            except ValueError as e:
                logger.error(f"Failed to resolve genome for organism '{str(row.get('organism', 'UNKNOWN'))}' in sample '{sample_id}': {e}")
                organism = "UNKNOWN"
            self.samples_dict[sample_id].organism = organism
            if not fastq_dir.exists():
                logger.warning(f"FASTQ directory for {sample_id} does not exist: {fastq_dir}")
                continue

            reads = {"1": [], "2": []}
            for fq_file in sorted(fastq_dir.iterdir()):
                if not fq_file.is_file():
                    continue
                if not fq_file.name.startswith(sample_prefix):
                    continue
                m = re.search(fq_pattern, fq_file.name)
                if m:
                    read_num = m.group(1)
                    reads[read_num].append(fq_file)

            r1_files = reads["1"]
            r2_files = reads["2"]

            if not r1_files:
                logger.warning(f"No R1 FASTQ found for {sample_id} (prefix={sample_prefix}) in {fastq_dir}")
                continue

            sample_dir = os.path.join(self.raw_fq_dir, sample_id)
            target_r1 = os.path.join(sample_dir, f"{sample_id}_1.fq.gz")
            target_r2 = os.path.join(sample_dir, f"{sample_id}_2.fq.gz")

            if len(r1_files) == 1:
                logger.debug(f"[{sample_id}] Linking R1: {r1_files[0].name}")
                self._link_file(r1_files[0], target_r1)
            else:
                logger.debug(f"[{sample_id}] Merging {len(r1_files)} R1 files")
                self._merge_files(r1_files, target_r1)

            if r2_files:
                if len(r2_files) == 1:
                    logger.debug(f"[{sample_id}] Linking R2: {r2_files[0].name}")
                    self._link_file(r2_files[0], target_r2)
                else:
                    logger.info(f"[{sample_id}] Merging {len(r2_files)} R2 files")
                    self._merge_files(r2_files, target_r2)
                self.samples_dict[sample_id].layout = Layout.PE
            else:
                logger.debug(f"[{sample_id}] Single-end (no R2 found)")
                self.samples_dict[sample_id].layout = Layout.SE

            self.samples_dict[sample_id].sample_id = sample_id
            self.samples_dict[sample_id].fastq_1 = target_r1
            if r2_files:
                self.samples_dict[sample_id].fastq_2 = target_r2
            self.samples_dict[sample_id].fastq_dir = str(fastq_dir)
            self.samples_dict[sample_id].sample_prefix = sample_prefix

            for col in ("organism", "tissue"):
                if col in df.columns:
                    setattr(self.samples_dict[sample_id], col, row[col])
            self.samples_dict[sample_id].design, self.samples_dict[sample_id].group = self._parse_design(
                row.get(self.design_col), row.get("group"))
            self.samples_dict[sample_id].assay = self._parse_assay(row.get("assay"))
            self.samples_dict[sample_id].strain = self._parse_strain(row.get("strain"))

            self.cellranger_input_dict[sample_id] = CellrangerInput(
                fastq_dir=str(fastq_dir),
                sample_prefix=sample_prefix,
            )

            logger.info(f"[{sample_id}] R1={len(r1_files)} file(s), R2={len(r2_files)} file(s), "
                        f"layout={self.samples_dict[sample_id].layout}")

    def prepare_fastq_dir(
        self,
        fq_dir: Path,
        fq_pattern: str = r"\.f(ast)?q.gz$"
    ) -> None:
        """Auto-detect FASTQ files in a directory, merge multi-lane, populate samples_dict.

        Scans fq_dir recursively for FASTQ files matching fq_pattern.
        Groups files by sample_id (extracted from filename) and read number
        (R1/R2 detected via _R1/_R2 or _1/_2 suffixes).

        Output naming:
          - PE: raw_fq_dir/{sample_id}/{sample_id}_1.fq.gz, {sample_id}_2.fq.gz
          - SE: raw_fq_dir/{sample_id}/{sample_id}.single.fq.gz

        Multi-lane files for the same sample are cat-merged automatically.

        Args:
            fq_dir: Directory containing FASTQ files (searched recursively).
            fq_pattern: Regex pattern to identify FASTQ files (default: *.fastq.gz / *.fq.gz).
        """
        temp_files = defaultdict(lambda: {"fastq_1": [], "fastq_2": []})

        logger.info(f"Scanning directory: {fq_dir} with pattern: {fq_pattern}")

        for fq_file in fq_dir.rglob("*"):
            fq_name = fq_file.name
            if not re.search(fq_pattern, fq_name):
                logger.debug(f"Skipping non-FASTQ file: {fq_name}")
                continue

            m = re.match(r"(.+?)(?:_R?([12]))[^/]*\.f(ast)?q(?:\.gz)?$", fq_name)
            if m:
                sample_id, read_num = m.group(1), m.group(2)
                if read_num == "1":
                    temp_files[sample_id]["fastq_1"].append(fq_file)
                elif read_num == "2":
                    temp_files[sample_id]["fastq_2"].append(fq_file)
            else:
                sample_id = re.sub(r"\.(f(ast)?q)(\.gz)?$", "", fq_name)
                temp_files[sample_id]["fastq_1"].append(fq_file)
                logger.warning(f"File {fq_name} did not match R1 or R2 patterns, treat as SE: sample_id={sample_id}")

        raw_fq_dir = self.raw_fq_dir

        for sample_id, reads in temp_files.items():
            sample_info = self.samples_dict[sample_id]
            sample_info.sample_id = sample_id

            files_r1 = sorted(reads["fastq_1"])
            files_r2 = sorted(reads["fastq_2"])

            if files_r1 and files_r2:
                target_r1 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}_1.fq.gz")
                target_r2 = os.path.join(raw_fq_dir, sample_id, f"{sample_id}_2.fq.gz")
                if len(files_r1) > 1:
                    logger.info(f"[{sample_id}] Merging {len(files_r1)} R1 files into {os.path.basename(target_r1)}")
                    self._merge_files(files_r1, target_r1)
                else:
                    logger.info(f"[{sample_id}] Creating symlink for {os.path.basename(target_r1)}")
                    self._link_file(files_r1[0], target_r1)
                if len(files_r2) > 1:
                    logger.info(f"[{sample_id}] Merging {len(files_r2)} R2 files into {os.path.basename(target_r2)}")
                    self._merge_files(files_r2, target_r2)
                else:
                    logger.info(f"[{sample_id}] Creating symlink for {os.path.basename(target_r2)}")
                    self._link_file(files_r2[0], target_r2)
                sample_info.fastq_1 = target_r1
                sample_info.fastq_2 = target_r2
                sample_info.layout = Layout.PE
            elif files_r1:
                target_se = os.path.join(self.raw_fq_dir, sample_id, f"{sample_id}.single.fq.gz")
                if len(files_r1) > 1:
                    logger.info(f"[{sample_id}] Merging {len(files_r1)} SE files into {os.path.basename(target_se)}")
                    self._merge_files(files_r1, target_se)
                else:
                    logger.info(f"[{sample_id}] Creating symlink for {os.path.basename(target_se)}")
                    self._link_file(files_r1[0], target_se)
                sample_info.fastq_1 = target_se
                sample_info.layout = Layout.SE
            else:
                logger.warning(f"Sample {sample_id} has no FASTQ files, skipping.")
                continue

            logger.info(f"Sample {sample_id} layout inferred as: {sample_info.layout}")

        logger.info(f"Successfully processed {len(self.samples_dict)} samples.")


    def _merge_files(self, files: List[str], out: str) -> None:
        """Concatenate multiple files into a single output file.

        Skips if the output file already exists. Files are sorted before merging
        to ensure deterministic output.

        Args:
            files: List of input file paths to concatenate.
            out: Output file path.
        """
        if os.path.exists(out):
            logger.debug(f"[SKIP] Merged file already exists: {out}")
            return

        logger.info(f"[MERGE] Creating {out} from {len(files)} files")
        os.makedirs(os.path.dirname(out), exist_ok=True)

        with open(out, "wb") as w:
            for f in sorted(files):
                logger.info(f"  -> Merging file: {f}")
                with open(f, "rb") as r:
                    shutil.copyfileobj(r, w)

    def _link_file(self, src: str, dst: str) -> None:
        """Create a symbolic link to a file or directory.

        Fails fast when src does not exist: silently creating a dangling
        symlink here defers the error to pipeline runtime (e.g. Snakemake
        "Unable to obtain modification time ... although it existed before"),
        so a missing source raises immediately with the offending path.

        If dst is already a symlink pointing to src (and src exists), this
        is a no-op. If dst is a dangling symlink or points elsewhere, it is
        replaced. If dst exists and is not a symlink, a RuntimeError is
        raised.
        """
        src_given = os.fspath(src)
        src = os.path.realpath(src_given)
        dst = os.fspath(dst)

        if not os.path.exists(src):
            detail = f" (resolved: {src})" if src != src_given else ""
            raise FileNotFoundError(
                f"Source file does not exist, refusing to create symlink: "
                f"src={src_given}{detail}, dst={dst}. "
                f"Check the path in the meta file (was the data dir renamed or moved?)."
            )

        os.makedirs(os.path.dirname(os.path.abspath(dst)), exist_ok=True)

        if os.path.islink(dst):
            if os.path.realpath(dst) == src:
                logger.debug(f"[SKIP] Link already correct: {dst}")
                return
            logger.warning(
                f"Replacing stale/dangling symlink: {dst} -> {os.path.realpath(dst)} (new target: {src})"
            )
            os.unlink(dst)
        elif os.path.exists(dst):
            raise RuntimeError(f"Destination exists and is not symlink: {dst}")

        os.symlink(src, dst, target_is_directory=os.path.isdir(src))
        logger.info(f"LINK: {dst} -> {src}")

    def group_pairs_by_organism(
        self, pairs: List[Tuple[str, str]], samples: Dict[str, SampleInfo]
    ) -> Dict[str, List[Tuple[str, str]]]:
        """Group (ctr_sample, exp_sample) pairs by organism.

        Args:
            pairs: List of (control_sample_id, experiment_sample_id) tuples.
            samples: Dict mapping sample_id to SampleInfo.

        Returns:
            Dict mapping organism name to list of (ctr, exp) pairs.
        """
        out = defaultdict(list)
        for ctr, exp in pairs:
            org = samples.get(ctr, SampleInfo()).organism or "UNKNOWN"
            out[org].append((ctr, exp))
        return out

    def run(self):
        """Main entry point: auto-detect metadata type and prepare samples.

        Dispatches to the appropriate prepare_* method based on detected columns:
          - bam + pbi column → prepare_bam_meta
          - bam + bai column → prepare_bam_meta
          - ms_file column → prepare_ms_meta
          - fastq_dir + sample_prefix → prepare_scRNAseq_meta
          - otherwise → prepare_fastq_meta

        After FASTQ preparation, builds design pairs if a design column exists.

        Returns:
            Tuple of (samples_dict, sample_pairs, group_pairs, raw_fq_dir, raw_files).
        """
        if self.meta:
            df = self.load_meta(self.meta)
            if "fastq_1" in df.columns or "fastq_2" in df.columns:
                logger.info("Detected fastq_1/fastq_2 columns in metadata, preparing FASTQ metadata")
                self.prepare_fastq_meta(df = df, sample_id_col = "sample_id", data_id_col = self.data_id_col, design_col=self.design_col)
            elif "fastq_dir" in df.columns and "sample_prefix" in df.columns:
                logger.info("Detected fastq_dir/sample_prefix columns in metadata, preparing scRNA-seq metadata")
                self.prepare_scRNAseq_meta(df = df, sample_id_col = "sample_id", fastq_dir_col = "fastq_dir", sample_prefix_col = "sample_prefix")
            elif "cellranger_dir" in df.columns and df["cellranger_dir"].notna().any():
                logger.info("Detected cellranger_dir column in metadata, preparing BAM/cellranger metadata")
                self.prepare_bam_meta(df = df, sample_id_col = "sample_id", bam_col = "bam", pbi_col = "pbi", design_col=self.design_col)
            elif "bam" in df.columns:
                logger.info("Detected BAM column in metadata, preparing BAM metadata")
                self.prepare_bam_meta(df = df, sample_id_col = "sample_id", bam_col = "bam", pbi_col = "pbi", design_col=self.design_col)
            elif "ms_file" in df.columns:
                logger.info("Detected ms_file columns in metadata, preparing MS metadata")
                self.prepare_ms_meta(df = df, sample_id_col = 'sample_id', ms_file_col = 'ms_file', design_col=self.design_col)
            else:
                logger.info("No recognized FASTQ, BAM/PBI, or MS columns found in metadata, preparing FASTQ metadata by default")
                raise ValueError("Metadata must contain either fastq_1/fastq_2, fastq_dir/sample_prefix, bam/pbi, or ms_file columns.")

            if self.design:
                sample_pairs, group_pairs = self.build_design_model_pairs(self.design)
            elif self.design_col in df.columns and not bool(df[self.design_col].isnull().all()):
                column_design = self.build_design_from_column()
                sample_pairs, group_pairs = (
                    self.build_design_model_pairs(column_design)
                    if column_design else ([], []))
            else:
                logger.info("no design model (run.py --design) and no meta design column, skip pair derivation")
                sample_pairs, group_pairs = [], []
            return self.samples_dict, sample_pairs, group_pairs, self.raw_fq_dir, self._collect_raw_files(), self.cellranger_input_dict
        elif self.fastq_dir:
            self.prepare_fastq_dir(self.fastq_dir)
            if self.design:
                sample_pairs, group_pairs = self.build_design_model_pairs(self.design)
            else:
                sample_pairs, group_pairs = [], []
            return self.samples_dict, sample_pairs, group_pairs, self.raw_fq_dir, self._collect_raw_files(), {}
        else:
            raise ValueError("Either meta or fastq_dir must be provided.")


def main():
    """CLI entry point for MetadataUtils.

    Usage:
        python MetaUtil.py --meta meta.tsv --outdir output/
        python MetaUtil.py --fastq_dir /path/to/fq --outdir output/
    """
    parser = argparse.ArgumentParser(description="Metadata Variants Utils")
    parser.add_argument("--meta", help="Path to metadata file (CSV/TSV)")
    parser.add_argument("--outdir", required=True, help="Output directory for processed FASTQ and logs")
    parser.add_argument("--fastq_dir", help="Directory containing FASTQ files (if not specified in meta)")
    parser.add_argument("--log", help="Path to log file (default: stdout)")
    parser.add_argument("--workflow", default=None,
                        help="workflow context for species-alias resolution "
                             "(e.g. PacVar/Fiberseq resolve mouse -> T2T_mhaESC_v1.5)")
    parser.add_argument("--design", default=None,
                        help="design JSON file (sample_params.design shape); "
                             "derives group_pairs / designPairs")

    args = parser.parse_args()

    design = None
    if args.design:
        with open(args.design, "r", encoding="utf-8") as fh:
            design = json.load(fh)
    metadataUtils = MetadataUtils(
        meta=args.meta,
        outdir=args.outdir,
        fastq_dir=args.fastq_dir,
        workflow=args.workflow,
        design=design,
    )
    res = metadataUtils.run()
    return res
if __name__ == "__main__":
    main()