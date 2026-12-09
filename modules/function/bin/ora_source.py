#!/usr/bin/env python3
"""ORA reader over the six go-kegg.r tables (single source of truth).

Consumer-side twin of ``ora_vs_gsea.extract_ora``: statistics are read
verbatim from the go_up/go_down/kegg_up/kegg_down/gset_up/gset_down tables
(Count, BgRatio, pvalue, p.adjust) and never recomputed; a direction whose
tables lack the set gets the same padj=1 padding row extract_ora writes into
ora.tsv. Per-set ``set_focus/<set>/ora.tsv`` files are figure artifacts
produced only for ORA-significant units (不显著不出表); every other consumer
reads the statistics here instead.

The set is matched by term ID (the tables' ``ID`` column).  The name -> ID
mapping comes from the unit's go_kegg_sets.gmt (name -> description/ID
column, exactly what ora_vs_gsea's load_gmt_ids reads): exact name first,
then the norm_set key (ignores the per-unit '(ID)' collision suffix),
first hit wins.  A set absent from the gmt is untestable in that unit and
comes back fully padded.  Do NOT resolve IDs via gsea.csv: fgsea drops
small sets, so a set the ORA tables carry can be missing there.

``UnitOra`` caches one unit's parsed tables so consumers looping many sets
over the same units parse each file once.
"""
import csv
import os
import re
import typing as _t

import pandas as pd

_ID_SUFFIX = re.compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+|gset(?::[0-9]+)?)\)$")

PADDED = (0, 0, 1.0, 1.0)          # k, K, pvalue, padj
STEMS = ("go_up", "go_down", "kegg_up", "kegg_down", "gset_up", "gset_down")


def norm_set(name):
    """Comparison key that ignores the per-unit '(ID)' collision suffix."""
    return _ID_SUFFIX.sub("", str(name))


class UnitOra:
    """One unit's ORA statistics: name->ID via gmt, ID->stats tables."""

    def __init__(self, gmt: str, gsea_csv: str, up_files: _t.List[str],
                 down_files: _t.List[str]):
        self.gmt = gmt or ""
        self.gsea_csv = gsea_csv or ""
        self.up_files = list(up_files)
        self.down_files = list(down_files)
        self._gmt_ids: _t.Optional[_t.Dict[str, str]] = None
        self._gsea_rows: _t.Optional[_t.List[_t.Tuple[str, float]]] = None
        self._tables: _t.Dict[str, _t.Dict[str, _t.Tuple[int, int, float,
                                                         float]]] = {}

    def _ids(self):
        if self._gmt_ids is None:
            ids = {}
            if self.gmt and os.path.isfile(self.gmt):
                with open(self.gmt) as fh:
                    for ln in fh:
                        parts = ln.rstrip("\n").split("\t")
                        if len(parts) >= 2 and parts[0]:
                            ids[parts[0]] = parts[1]
            self._gmt_ids = ids
        return self._gmt_ids

    def resolve_set_id(self, set_name: str) -> _t.Optional[str]:
        ids = self._ids()
        if str(set_name) in ids:
            return ids[str(set_name)]
        norm_hits = [sid for name, sid in ids.items()
                     if norm_set(name) == norm_set(set_name)]
        return norm_hits[0] if norm_hits else None

    def _rows(self):
        if self._gsea_rows is None:
            rows = []
            if self.gsea_csv and os.path.isfile(self.gsea_csv):
                with open(self.gsea_csv, newline="") as fh:
                    for row in csv.DictReader(fh):
                        name = row.get("pathway") or ""
                        if not name:
                            continue
                        try:
                            padj = float(row.get("padj"))
                        except (TypeError, ValueError):
                            padj = float("nan")
                        rows.append((name, padj))
            self._gsea_rows = rows
        return self._gsea_rows

    def gsea_padj(self, set_name: str) -> _t.Optional[float]:
        """GSEA padj of one set (norm_set match, first hit), None if absent."""
        for name, padj in self._rows():
            if norm_set(name) == norm_set(set_name):
                return padj
        return None

    def _table(self, path: str):
        if path not in self._tables:
            rows = {}
            if os.path.isfile(path):
                df = pd.read_csv(path, sep=None, engine="python")
                for sid, k, bg, pval, padj in zip(
                        df["ID"].astype(str), df["Count"], df["BgRatio"],
                        df["pvalue"], df["p.adjust"]):
                    bg = str(bg)
                    rows[sid] = (int(k),
                                 int(bg.split("/")[0]) if "/" in bg else 0,
                                 float(pval), float(padj))
            self._tables[path] = rows
        return self._tables[path]

    def stats(self, set_name: str) -> _t.Dict[str, _t.Dict[str, _t.Any]]:
        """{up, down} -> {k, K, pvalue, padj, padded} for one set name."""
        sid = self.resolve_set_id(set_name)
        out: _t.Dict[str, _t.Dict[str, _t.Any]] = {}
        for direction, files in (("up", self.up_files),
                                 ("down", self.down_files)):
            src = None
            if sid is not None:
                for path in files:
                    src = self._table(path).get(sid)
                    if src is not None:
                        break
            if src is None:
                out[direction] = {"k": PADDED[0], "K": PADDED[1],
                                  "pvalue": PADDED[2], "padj": PADDED[3],
                                  "padded": True}
            else:
                out[direction] = {"k": src[0], "K": src[1], "pvalue": src[2],
                                  "padj": src[3], "padded": False}
        return out


def ora_stats(gmt: str, gsea_csv: str, up_files: _t.List[str],
              down_files: _t.List[str], set_name: str
              ) -> _t.Dict[str, _t.Dict[str, _t.Any]]:
    """One-shot wrapper around UnitOra (fine for single-set consumers)."""
    return UnitOra(gmt, gsea_csv, up_files, down_files).stats(set_name)
