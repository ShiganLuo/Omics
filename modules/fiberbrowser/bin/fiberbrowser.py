#!/usr/bin/env python3
"""Paper-style fiber-seq locus browser — Peter et al., Cell Rep Methods 2024,
100911 Fig 2H/1D scheme, per the paper's figure legends, methods, and pixels.

What the paper draws (verified against figure legends + methods + the figure
itself at 500 dpi):
  - Fiber rows are UCSC BED12-style: a BLACK connecting line carries the
    molecule; its visible segments between blocks are nucleosomes ('n').
    Purple rectangles ('L') mark linker DNA.  MSPs scoring as regulatory
    elements ('P' promoter / 'RE') are colored by FIRE FDR tier:
    orange 0.10>=q>0.05, bright red 0.05>=q>0.01, dark red-brown q<=0.01.
  - (brown) m5CpG track per cell type, stacked at the top of the Fiber-seq
    section: dark red-brown filled histogram.
  - (black) FIRE score track per sample: S_g = -(50/C_g)*sum(log10(q_i)) over
    FIRE elements overlapping g (FIRE pipeline README); unscored (<3 FIREs)
    as in the pipeline.  Drawn as black bars ("black blocks").
  - Fiber coverage track: multi-color stacked element coverages — nucleosome
    coverage (grey, top), linker coverage (purple, middle), FIRE coverage
    (red, bottom), i.e. the FIRE pipeline's element coverages.
  - Each fiber stack is bracketed at the left with a green label box
    ("sample Single Fibers").
  - No coordinate axes on subplots (UCSC screenshot style); a kb scale bar
    sits under the last fiber stack.  Real data only: no decorative banner
    and no hand-drawn schematic key.

Per-call FIRE q: the Ma/AQ tag spec (molecular-annotation crate) writes
`fire.Q:` sections whose per-call linear qualities live in the `Aq` B-array,
Aq = precision*255 (u8); q = 1 - Aq/255.  The FIRE pipeline caps precision at
0.99 which rounds to 252 in u8, so Aq>=252 is the q<=0.01 tier.
"""
from __future__ import annotations

import argparse
import json
import logging
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

NUC_LINE = "#1A1A1A"
LINKER = "#8A78B6"
FIRE_ORANGE = "#F0A246"
FIRE_RED = "#E01B24"
FIRE_DKRED = "#7D3219"
MCPG_FILL = "#7D3219"
FIRE_BAR = "#1A1A1A"
COV_NUC = "#B0B1B5"
COV_LNK = "#8A78B6"
COV_FIRE = "#C0392B"
BANNER_BG = "#D2E8D2"
GENE_EXON = "#2F4F6F"
LABEL_BOX = "#D8ECD8"
HILITE = "#C9E4F2"
HILITE_EC = "#7FB3D0"
GAP_ANN = "#7A7A7A"
VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

logger = logging.getLogger("fiberbrowser")


def setup_logging() -> None:
    """Initialize module logging (spec: bin scripts use logging, not print)."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s")


def read_to_ref(pos0: int, cigar: str) -> Dict[int, int]:
    ref_of_read: Dict[int, int] = {}
    ref, read = pos0, 0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            for i in range(n):
                ref_of_read[read + i] = ref + i
            read += n
            ref += n
        elif op in "DN":
            ref += n
        else:
            read += n
    return ref_of_read

def aligned_ref_segments(pos0: int, cigar: str) -> List[Tuple[int, int]]:
    """Merged (ref_start, ref_end) of aligned blocks (M/=/X); gaps = D/N."""
    segs: List[Tuple[int, int]] = []
    ref = pos0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            if segs and segs[-1][1] == ref:
                segs[-1] = (segs[-1][0], segs[-1][1] + n)
            else:
                segs.append((ref, ref + n))
            ref += n
        elif op in "DN":
            ref += n
    return segs

def mm_positions(entry: str, seq: str) -> List[int]:
    """MM tag entry -> read positions of modified bases."""
    m = re.match(r"([ACGTN])([+-])([a-z]+)(\.?)", entry)
    if not m:
        return []
    base = m.group(1)
    nums = entry[m.end():].lstrip(",?")
    try:
        deltas = [int(x) for x in nums.split(",") if x != ""]
    except ValueError:
        return []
    idx = [i for i, c in enumerate(seq) if c.upper() == base]
    out, cur = [], -1
    for d in deltas:
        cur = d if not out else cur + 1 + d
        if 0 <= cur < len(idx):
            out.append(idx[cur])
        else:
            break
    return out

def clip_blocks_to_segs(blocks: List[Tuple[int, int]],
                        segs: List[Tuple[int, int]]
                        ) -> List[Tuple[int, int]]:
    """Split ref blocks at aligned-segment boundaries so nothing bridges a
    deletion gap (a Ma block spanning a D in read coords would otherwise be
    stretched across the deleted reference stretch)."""
    out: List[Tuple[int, int]] = []
    for a, b in blocks:
        for sa, sb in segs:
            lo, hi = max(a, sa), min(b, sb)
            if hi > lo:
                out.append((lo, hi))
    return out

def clip_blocks_q(blocks: List[Tuple[int, int, int]],
                  segs: List[Tuple[int, int]]
                  ) -> List[Tuple[int, int, int]]:
    out: List[Tuple[int, int, int]] = []
    for a, b, q in blocks:
        for sa, sb in segs:
            lo, hi = max(a, sa), min(b, sb)
            if hi > lo:
                out.append((lo, hi, q))
    return out

def parse_blocks_q(ma_value: str, key: str, rmap: Dict[int, int],
                   aq: List[int], aq_off: List[int]
                   ) -> List[Tuple[int, int, int]]:
    """Ma `key` blocks -> (ref_start, ref_end, quality).  `aq_off` is a
    one-element counter indexing into the Aq array (qualities are grouped
    per annotation in Ma-string order; in these files only `fire` has
    qualities, and the Aq length matches the fire block count exactly)."""
    out: List[Tuple[int, int, int]] = []
    last_read = max(rmap) if rmap else 0
    for seg in ma_value.split(";"):
        m = re.match(rf"{re.escape(key)}\.([A-Za-z0-9]*):", seg)
        if not m:
            continue
        for blk in seg[m.end():].split(","):
            if "-" not in blk:
                continue
            s, l = blk.split("-")[:2]
            rs, rl = int(s), int(l)
            q = aq[aq_off[0]] if aq_off[0] < len(aq) else 255
            aq_off[0] += 1
            a = rmap.get(rs)
            b = rmap.get(min(rs + rl - 1, last_read))
            if a is None or b is None:
                continue
            out.append((min(a, b), max(a, b), q))
    return out

def parse_blocks(ma_value: str, key: str, rmap: Dict[int, int]
                 ) -> List[Tuple[int, int]]:
    """Ma `key` blocks (no quality) -> reference-coordinate (start, end).

    `ma_value` is the Ma tag body; `key` names the section (nuc/msp);
    `rmap` maps read to reference positions.  Blocks whose endpoints do
    not map (outside the alignment) are dropped.
    """
    blocks: List[Tuple[int, int]] = []
    last_read = max(rmap) if rmap else 0
    for seg in ma_value.split(";"):
        m = re.match(rf"{re.escape(key)}\.([A-Za-z0-9]*):", seg)
        if not m:
            continue
        for blk in seg[m.end():].split(","):
            if "-" not in blk:
                continue
            s, l = blk.split("-")[:2]
            rs, rl = int(s), int(l)
            a = rmap.get(rs)
            b = rmap.get(min(rs + rl - 1, last_read))
            if a is None or b is None:
                continue
            blocks.append((min(a, b), max(a, b)))
    return blocks

def fire_tier_color(aq: int) -> str:
    """Aq = precision*255 (u8); q = 1 - Aq/255.  Paper tiers by FDR q."""
    if aq >= 252:
        return FIRE_DKRED
    if aq >= 243:
        return FIRE_RED
    return FIRE_ORANGE

def _sam_records(path: str):
    """Yield (name, flag, ref_name, pos0, cigar, seq, tags) from a text SAM.

    Tag values keep their SAM strings; Aq arrives comma-joined so both
    record sources share one downstream parse.
    """
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            tags: Dict[str, str] = {}
            for t in f[11:]:
                p = t.split(":", 2)
                if len(p) == 3:
                    tags[p[0]] = p[2]
            yield (f[0], int(f[1]), f[2], int(f[3]) - 1, f[5], f[9], tags)


_CIGAR_OPS = {0: "M", 1: "I", 2: "D", 3: "N", 4: "S", 5: "H", 6: "P", 7: "=", 8: "X"}


def _bam_records(path: str, chrom: str, start: int, end: int):
    """Yield the same 7-tuples from BAM/CRAM via pysam.

    Fetches only the locus when an index is present, else scans the file.
    Aq arrays are re-serialized to the text-SAM form so one parser serves
    both sources.
    """
    import pysam
    bam = pysam.AlignmentFile(path, "rb")
    try:
        try:
            it = bam.fetch(chrom, start, end)
        except ValueError:
            it = bam.fetch(until_eof=True)
        for rec in it:
            if rec.is_unmapped or rec.reference_name != chrom:
                continue
            tags: Dict[str, str] = {}
            for key in ("Ma", "MM"):
                if rec.has_tag(key):
                    tags[key] = str(rec.get_tag(key))
            if rec.has_tag("Aq"):
                tags["Aq"] = ",".join(str(int(v)) for v in rec.get_tag("Aq"))
            cigar = "".join(f"{n}{_CIGAR_OPS[op]}" for op, n in
                            (rec.cigartuples or []))
            yield (rec.query_name or "", rec.flag, chrom,
                   rec.reference_start, cigar,
                   rec.query_sequence or "", tags)
    finally:
        bam.close()


def _iter_records(path: str, chrom: str, start: int, end: int):
    """Dispatch by suffix: .bam/.cram via pysam, anything else text SAM."""
    if path.lower().endswith((".bam", ".cram")):
        yield from _bam_records(path, chrom, start, end)
    else:
        yield from _sam_records(path)


def parse_sam(path: str, chrom: str, start: int, end: int) -> List[dict]:
    """Primary fibers overlapping the locus -> molecule records.

    Accepts text SAM or indexed BAM/CRAM.  Secondary/supplementary
    alignments (flag 0x900) are skipped so split segments never masquerade
    as whole molecules.
    """
    fibers: List[dict] = []
    for name, flag, ref_name, pos0, cigar, seq, tags in _iter_records(
            path, chrom, start, end):
        if ref_name != chrom or flag & 0x900:
            continue
        if not cigar or cigar == "*":
            continue
        segs = aligned_ref_segments(pos0, cigar)
        if not segs or segs[-1][1] <= start or segs[0][0] >= end:
            continue
        rmap = read_to_ref(pos0, cigar)
        ma = tags.get("Ma", "")
        aq = [int(x) for x in tags.get("Aq", "").replace("B", "").split(",")
              if x.strip().isdigit()]
        cpg: List[int] = []
        for part in tags.get("MM", "").split(";"):
            if part[:2] in ("C+", "G-"):
                cpg += [rmap[p] for p in mm_positions(part, seq)
                        if p in rmap and start <= rmap[p] < end]
        nuc = clip_blocks_to_segs(parse_blocks(ma, "nuc", rmap), segs)
        msp = clip_blocks_to_segs(parse_blocks(ma, "msp", rmap), segs)
        fire_q = clip_blocks_q(parse_blocks_q(ma, "fire", rmap, aq, [0]),
                               segs)
        fibers.append({"name": name, "segs": segs, "nuc": nuc, "msp": msp,
                       "fire_q": fire_q, "cpg": cpg})
    return fibers


def split_msp_by_fire(msp: List[Tuple[int, int]],
                      fire: List[Tuple[int, int, int]]
                      ) -> Tuple[List[Tuple[int, int]],
                                 List[Tuple[int, int, int]]]:
    """MSP intervals -> (linker purple parts, FIRE parts with q).

    FIRE blocks sit inside MSP blocks: the FIRE sub-intervals are regulatory
    elements (RE/P); the remaining MSP sub-intervals are linker DNA (L).
    """
    linkers: List[Tuple[int, int]] = []
    fires: List[Tuple[int, int, int]] = []
    for a, b in msp:
        cuts = sorted((max(a, fa), min(b, fb), q) for fa, fb, q in fire
                      if fa < b and a < fb)
        cur = a
        for ca, cb, q in cuts:
            if ca > cur:
                linkers.append((cur, ca))
            fires.append((ca, cb, q))
            cur = max(cur, cb)
        if cur < b:
            linkers.append((cur, b))
    return linkers, fires

BRIDGE_MAX_GAP = 150

def bridge_segs(segs: List[Tuple[int, int]],
                max_gap: int = BRIDGE_MAX_GAP) -> List[Tuple[int, int]]:
    """Merge alignment blocks separated by small deletions/skips (D/N).

    Used for drawing the connecting line and the 'n' regions so the fiber
    reads as one continuous chain; the raw segs remain untouched for
    coverage accounting.
    """
    out: List[Tuple[int, int]] = []
    for a, b in segs:
        if out and a - out[-1][1] <= max_gap:
            out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return out

DIFF_SMOOTH_BP = 200

def diff_center(samples, group_labels, start: int, end: int, kind: str) -> int:
    """Genomic position of the maximal absolute between-group difference.

    kind: "diff-fire" (FIRE score tracks) or "diff-cpg" (m5CpG density).
    Exactly two sample groups are required.  Positions without aligned
    coverage in either group are ignored (a one-sided coverage gap must not
    drive the choice); the per-base difference is smoothed over
    DIFF_SMOOTH_BP before taking the maximum.
    """
    uniq = sorted(set(group_labels))
    if len(uniq) != 2:
        raise ValueError(
            f"{kind} zoom-centre needs exactly two sample groups, "
            f"got {uniq}")

    def pooled(g: str) -> List[dict]:
        return [f for (_lbl, fl), gr in zip(samples, group_labels)
                if gr == g for f in fl]

    fa, fb = pooled(uniq[0]), pooled(uniq[1])
    if kind == "diff-fire":
        sa = fire_score_track(fa, start, end)
        sb = fire_score_track(fb, start, end)
    else:
        sa = per_base(fa, "cpg", start, end)
        sb = per_base(fb, "cpg", start, end)
    ca = per_base(fa, "cov", start, end)
    cb = per_base(fb, "cov", start, end)
    sm = smooth([abs(a - b) for a, b in zip(sa, sb)], DIFF_SMOOTH_BP)
    best_i, best_v = None, -1.0
    for i in range(end - start):
        if ca[i] <= 0 or cb[i] <= 0:
            continue
        if sm[i] > best_v:
            best_i, best_v = i, sm[i]
    if best_i is None:
        logger.warning(
            f"{kind}: no position has coverage in both groups; "
            "falling back to the locus midpoint")
        return (start + end) // 2
    return start + best_i

def per_base(fibers: List[dict], kind: str, start: int, end: int
             ) -> List[float]:
    """Per-base signal of `kind` over [start, end).

    kind: "cpg" (m5CpG mark counts), "cov" (aligned depth, M/=/X only),
    "nuc" / "lnk" / "fire" (nucleosome / linker / FIRE-element coverage).
    Returns a float list of length end-start.
    """
    arr = [0.0] * (end - start)
    for rec in fibers:
        if kind == "cpg":
            for x in rec["cpg"]:
                if start <= x < end:
                    arr[x - start] += 1.0
        elif kind == "cov":
            for a, b in rec["segs"]:
                for i in range(max(a, start) - start, min(b, end) - start):
                    arr[i] += 1.0
        elif kind == "nuc":
            for a, b in rec["nuc"]:
                for i in range(max(a, start) - start, min(b, end) - start):
                    arr[i] += 1.0
        elif kind == "lnk":
            for a, b in split_msp_by_fire(rec["msp"], rec["fire_q"])[0]:
                for i in range(max(a, start) - start, min(b, end) - start):
                    arr[i] += 1.0
        elif kind == "fire":
            for a, b, _q in rec["fire_q"]:
                for i in range(max(a, start) - start, min(b, end) - start):
                    arr[i] += 1.0
    return arr

def smooth(arr: List[float], k: int = 20) -> List[float]:
    """Centered moving average of window k, edge-clamped at both ends."""
    n = len(arr)
    pre = [0.0]
    for v in arr:
        pre.append(pre[-1] + v)
    return [ (pre[min(i + k // 2 + 1, n)] - pre[max(0, i - k // 2)])
             / (min(i + k // 2 + 1, n) - max(0, i - k // 2))
             for i in range(n) ]

def fire_score_track(fibers: List[dict], start: int, end: int
                     ) -> List[float]:
    """FIRE score S_g = -(50/C_g) * sum(log10(q_i)), q_i = 1 - Aq/255.
    Positions with <3 overlapping FIRE elements are unscored (-1 in the FIRE
    pipeline) and plotted as 0."""
    cov = per_base(fibers, "cov", start, end)
    qs: List[List[float]] = [[] for _ in range(end - start)]
    for rec in fibers:
        for a, b, aq in rec["fire_q"]:
            q = 1.0 - aq / 255.0
            for i in range(max(a, start) - start, min(b, end) - start):
                qs[i].append(q)
    out = [0.0] * (end - start)
    for i, lst in enumerate(qs):
        if len(lst) >= 3 and cov[i] > 0:
            out[i] = -(50.0 / cov[i]) * sum(math.log10(q) for q in lst)
    return out


def parse_gtf_genes(gtf_path: str, chrom: str, start: int, end: int,
                    te: bool = False) -> List[dict]:
    """Gene models overlapping [start, end) from a GTF/GTF.gz.

    One pass over the annotation; keeps only `gene`/`exon` features of
    `chrom` inside the locus.  Exons are merged per gene_id (union of all
    transcripts) so the drawn model stays compact.  With te=True the model
    key is transcript_id instead (RepeatMasker-style TE GTF: gene_id is the
    family, transcript_id the copy id), so every element stays its own row
    labeled by its copy id.  Returns models sorted by start: {'name',
    'strand', 'start', 'end', 'exons': [(a, b), ...]}.
    """
    import gzip
    opener = gzip.open if gtf_path.endswith(".gz") else open
    genes: Dict[str, dict] = {}
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != chrom or f[2] not in ("gene", "exon"):
                continue
            a, b = int(f[3]), int(f[4])
            if b <= start or a >= end:
                continue
            attrs = f[8]
            m = re.search(r'gene_id "([^"]+)"', attrs)
            gid = m.group(1) if m else f"{chrom}:{a}-{b}"
            if te:
                t = re.search(r'transcript_id "([^"]+)"', attrs)
                if t:
                    gid = t.group(1)
            nm = re.search(r'gene_name "([^"]+)"', attrs)
            g = genes.setdefault(gid, {"name": nm.group(1) if nm and
                                       nm.group(1) else gid,
                                       "strand": f[6],
                                       "start": a, "end": b, "exons": []})
            g["start"] = min(g["start"], a)
            g["end"] = max(g["end"], b)
            if f[2] == "exon":
                g["exons"].append((a, b))
    for g in genes.values():
        merged: List[Tuple[int, int]] = []
        for a, b in sorted(set(g["exons"])):
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        g["exons"] = merged
    return sorted(genes.values(), key=lambda g: (g["start"], g["end"]))


def parse_bed_elements(bed_path: str, chrom: str, start: int, end: int
                       ) -> List[dict]:
    """Annotation elements overlapping [start, end) from a BED/BED.gz.

    One model per row (no merging): name = column 4, strand = column 6 when
    '+/-'; BED start is 0-based half-open and converted to the 1-based
    inclusive coordinates used by the track drawing.  Returns the same
    shape as parse_gtf_genes, sorted by start.
    """
    import gzip
    opener = gzip.open if bed_path.endswith(".gz") else open
    out: List[dict] = []
    with opener(bed_path, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith(("track",
                                                               "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or f[0] != chrom:
                continue
            a, b = int(f[1]) + 1, int(f[2])
            if b <= start or a >= end:
                continue
            name = f[3] if len(f) > 3 and f[3] else f"{chrom}:{a}-{b}"
            strand = f[5] if len(f) > 5 and f[5] in "+-" else "."
            out.append({"name": name, "strand": strand, "start": a,
                        "end": b, "exons": [(a, b)]})
    return sorted(out, key=lambda g: (g["start"], g["end"]))


def pack_lanes(genes: List[dict], gap: int) -> int:
    """Greedy lane packing for element tracks: longest element first, each
    placed on the first lane whose intervals all clear it by >= gap bp (the
    gap keeps name labels apart).  Attaches g['lane']; returns lane count.
    """
    lanes: List[List[Tuple[int, int]]] = []
    order = sorted(genes, key=lambda g: (g["end"] - g["start"], g["start"]),
                   reverse=True)
    for g in order:
        placed = False
        for li, ivs in enumerate(lanes):
            if all(g["end"] + gap <= a or g["start"] - gap >= b
                   for a, b in ivs):
                ivs.append((g["start"], g["end"]))
                g["lane"] = li
                placed = True
                break
        if not placed:
            lanes.append([(g["start"], g["end"])])
            g["lane"] = len(lanes) - 1
    return len(lanes)


def draw_gene_track(ax, genes: List[dict], start: int, end: int, span: int,
                    track_label: str = "gene", pack: bool = False
                    ) -> None:
    """Gene-structure row(s): exon boxes on a strand-arrowed backbone line,
    one stacked row per gene model, name above each model.  With pack=True
    rows are packed lanes (see pack_lanes) instead of one model per row."""
    ax.set_xlim(0, span)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    n_rows = max(1, len(genes))
    if pack and genes:
        n_rows = max(1, max(g["lane"] for g in genes) + 1)
    ax.set_ylim(-0.5, n_rows - 0.5)
    for idx, g in enumerate(genes):
        y = n_rows - 1 - (g.get("lane", idx) if pack else idx)
        gs, ge = max(g["start"], start), min(g["end"], end)
        ax.plot([gs - start, ge - start], [y, y], lw=0.9, color=NUC_LINE,
                solid_capstyle="butt", zorder=1)
        for a, b in g["exons"]:
            lo, hi = max(a, start), min(b, end)
            if hi > lo:
                ax.add_patch(Rectangle((lo - start, y - 0.17), hi - lo, 0.34,
                                       facecolor=GENE_EXON, ec="none",
                                       zorder=2))
        step = max(span // 15, 200)
        marker = ">" if g["strand"] != "-" else "<"
        x = gs + step // 2
        while x < ge - step // 4:
            ax.plot([x - start], [y], marker=marker, ms=2.6, color=NUC_LINE,
                    zorder=3)
            x += step
        ax.text((gs + ge) / 2 - start, y + 0.22, g["name"], ha="center",
                va="bottom", fontsize=6.5)
    ax.set_ylabel(track_label, fontsize=7, rotation=0, ha="right", va="center")


def binarize_fiber(rec: dict, start: int, end: int, bin_size: int
                   ) -> List[int]:
    """Per-bin open/closed pattern of one fiber over [start, end).

    A bin is open (1) when the fiber's MSP calls cover at least half of it.
    """
    import numpy as np
    span = end - start
    n_bins = -(-span // bin_size)
    d = np.zeros(span + 1, dtype=np.int32)
    for a, b in rec["msp"]:
        lo = max(a, start) - start
        hi = min(b, end) - start
        if hi > lo:
            d[lo] += 1
            d[hi] -= 1
    cov = np.cumsum(d[:span])
    out = []
    for i in range(n_bins):
        lo = i * bin_size
        hi = min(lo + bin_size, span)
        out.append(1 if cov[lo:hi].sum() >= (hi - lo) / 2 else 0)
    return out


def _silhouette_score(dist, labels) -> float:
    """Mean silhouette of a labeling given a square distance matrix."""
    import numpy as np
    n = len(labels)
    uniq = sorted(set(labels))
    if len(uniq) < 2:
        return -1.0
    s = np.zeros(n)
    for i in range(n):
        own = [j for j in range(n) if labels[j] == labels[i] and j != i]
        a = float(np.mean([dist[i, j] for j in own])) if own else 0.0
        b = min(float(np.mean([dist[i, j] for j in range(n)
                               if labels[j] == c]))
                for c in uniq if c != labels[i])
        s[i] = 0.0 if max(a, b) == 0 else (b - a) / max(a, b)
    return float(s.mean())


def assign_clusters(samples: List[Tuple[str, List[dict]]], start: int,
                    end: int, bin_size: int = 100, k: int = 0
                    ) -> Optional[dict]:
    """Cluster the pooled fibers by their per-bin accessibility pattern.

    Binarizes every fiber (bin open when MSP covers >= half of it), pools
    all samples' fibers, and clusters by average-linkage hierarchical
    clustering on Hamming distance; k <= 0 selects k by highest silhouette
    over 2..6.  Attaches rec['cluster'] (1-based, most-open cluster first)
    to every fiber and returns {'k', 'silhouette', 'counts'}; returns None
    when clustering does not apply (< 4 fibers or no informative bins).
    """
    import numpy as np
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import pdist, squareform

    recs = []
    rows = []
    for _label, fibers in samples:
        for rec in fibers:
            rows.append(binarize_fiber(rec, start, end, bin_size))
            recs.append(rec)
    if len(recs) < 4:
        logger.info("cluster: only %d fibers (need >= 4) — skipped",
                    len(recs))
        return None
    mat = np.array(rows, dtype=float)
    keep = [j for j in range(mat.shape[1])
            if mat[:, j].min() != mat[:, j].max()]
    mat = mat[:, keep]
    if mat.shape[1] == 0:
        logger.info("cluster: no informative bins — skipped")
        return None
    condensed = pdist(mat, "hamming")
    dist = squareform(condensed)
    if float(condensed.max()) == 0.0:
        for rec in recs:
            rec["cluster"] = 1
        logger.info("cluster: identical patterns — single cluster")
        return {"k": 1, "silhouette": None, "counts": {1: len(recs)}}
    z = linkage(condensed, "average")
    k_max = max(6, min(15, len(recs) // 20))
    k_max = min(k_max, len(recs) - 1)
    logger.info("cluster: searching k in 2..%d (%d fibers)", k_max,
                len(recs))
    if k > 0:
        labels = fcluster(z, k, criterion="maxclust")
        score = _silhouette_score(dist, labels)
    else:
        best = None
        for kk in range(2, k_max + 1):
            labels = fcluster(z, kk, criterion="maxclust")
            if len(set(labels)) < 2:
                continue
            score = _silhouette_score(dist, labels)
            if best is None or score > best[1]:
                best = (labels, score)
        if best is None:
            for rec in recs:
                rec["cluster"] = 1
            return {"k": 1, "silhouette": None, "counts": {1: len(recs)}}
        labels, score = best
    uniq = sorted(set(labels),
                  key=lambda c: -float(mat[labels == c].sum(axis=1).mean()))
    remap = {c: i + 1 for i, c in enumerate(uniq)}
    for rec, lab in zip(recs, labels):
        rec["cluster"] = remap[lab]
    counts: Dict[int, int] = {}
    for rec in recs:
        counts[rec["cluster"]] = counts.get(rec["cluster"], 0) + 1
    logger.info("cluster: k=%d, silhouette=%.3f, pooled counts %s",
                len(uniq), score, dict(sorted(counts.items())))
    for label, fibers in samples:
        sc: Dict[int, int] = {}
        for rec in fibers:
            if "cluster" in rec:
                sc[rec["cluster"]] = sc.get(rec["cluster"], 0) + 1
        if sc:
            logger.info("cluster: %s counts %s", label,
                        dict(sorted(sc.items())))
    return {"k": len(uniq), "silhouette": score, "counts": counts}


def plot_locus(locus, samples, out_base, image_formats=None,
               max_fibers=12, dpi=300, zoom=False, zoom_bp=2100, gtf=None,
               gtf_format="gene", zoom_center=None, zoom_center_mode=None,
               group_labels=None, cluster=False):
    """Render the paper-style locus figure (Fig 2H scheme) to disk.

    locus: (chrom, start, end, name); samples: [(label, fibers)] in display
    order; out_base: output prefix (writes out_base + "." + fmt per format);
    image_formats: list of matplotlib formats, None -> ["png"]; max_fibers:
    fiber rows drawn per sample (most aligned bases first); zoom: add the
    paper-style selection + zoom row; zoom_bp: width of the zoomed region.
    """
    chrom, start, end, name = locus
    formats = image_formats or ["png"]
    span = end - start
    n = len(samples)
    if gtf and gtf.endswith((".bed", ".bed.gz")):
        genes = parse_bed_elements(gtf, chrom, start, end)
    else:
        genes = parse_gtf_genes(gtf, chrom, start, end,
                                te=(gtf_format == "te")) if gtf else []
    pack_track = bool(genes) and (gtf_format == "te"
                                  or bool(gtf and gtf.endswith(
                                      (".bed", ".bed.gz"))))
    if pack_track:
        pack_lanes(genes, max(150, int(span * 0.03)))
    n_gene_rows = max(1, len(genes))
    if pack_track:
        n_gene_rows = max(1, max(g["lane"] for g in genes) + 1)
    gene_ratio = 0.5 + 0.35 * n_gene_rows
    if zoom:
        n_rows = n + 3 * n + (1 if gtf else 0) + 1
        ratios = ([0.8] * n + [0.7, 0.7, 3.0] * n
                  + ([gene_ratio] if gtf else []) + [1.2])
    else:
        n_rows = n + 3 * n + (1 if gtf else 0)
        ratios = ([0.8] * n + [0.7, 0.7, 3.2] * n
                  + ([gene_ratio] if gtf else []))
    if cluster:
        row_term = 0
        for _lbl, fl in samples:
            sizes: Dict[int, int] = {}
            for r in fl:
                c = r.get("cluster")
                if c is not None:
                    sizes[c] = sizes.get(c, 0) + 1
            if sizes:
                row_term += sum(min(v, max_fibers) for v in sizes.values())
            else:
                row_term += min(len(fl), max_fibers)
    else:
        row_term = min(max_fibers, 90)
    fig, axes = plt.subplots(
        n_rows, 1,
        figsize=(11, 1.2 + n * 1.5 + 0.12 * min(row_term, 150)
                 + (0.35 * n_gene_rows if gtf else 0)),
        gridspec_kw={"hspace": 0.10, "height_ratios": ratios})

    data_axes = axes[:-1] if zoom else axes
    for ax in data_axes:
        ax.set_xlim(0, span)
        ax.set_xticks([])

    row = 0
    for sname, fibers in samples:
        ax = axes[row]; row += 1
        mc = per_base(fibers, "cpg", start, end)
        pos = [x for x in range(span) if mc[x] > 0]
        ax.vlines(pos, 0, [mc[x] for x in pos], color=MCPG_FILL, lw=0.7)
        ax.set_ylim(0, max(max(mc) * 1.1, 1))
        ax.set_yticks([])
        ax.set_ylabel(f"{sname}\nm5CpG", fontsize=6.5, rotation=0,
                      ha="right", va="center")
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)

    last_fiber_ax = None
    stacks = []
    for sname, fibers in samples:
        ax = axes[row]; row += 1
        fs = fire_score_track(fibers, start, end)
        ax.fill_between(range(span), fs, step="mid", color=FIRE_BAR, lw=0)
        ax.set_ylim(0, max(max(fs) * 1.15, 5))
        ax.set_yticks([])
        ax.set_ylabel("FIRE\nscore", fontsize=7, rotation=0, ha="right",
                      va="center")
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)

        ax = axes[row]; row += 1
        nuc = per_base(fibers, "nuc", start, end)
        lnk = per_base(fibers, "lnk", start, end)
        fir = per_base(fibers, "fire", start, end)
        ax.fill_between(range(span),
                        [f + l + u for f, l, u in zip(fir, lnk, nuc)],
                        color=COV_NUC, lw=0)
        ax.fill_between(range(span), [f + l for f, l in zip(fir, lnk)],
                        color=COV_LNK, lw=0)
        ax.fill_between(range(span), fir, color=COV_FIRE, lw=0)
        tot = [f + l + u for f, l, u in zip(fir, lnk, nuc)]
        ax.set_ylim(0, max(max(tot) * 1.1, 1.0))
        ax.set_yticks([])
        ax.set_ylabel("coverage", fontsize=7, rotation=0, ha="right",
                      va="center")
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)

        gap_start = None
        for i, v in enumerate(tot):
            if v < 0.5:
                if gap_start is None:
                    gap_start = i
            else:
                if gap_start is not None and i - gap_start >= 500:
                    mid = (gap_start + i) / 2
                    ax.annotate(
                        f"deletion {((i - gap_start) / 1000):.1f} kb",
                        xy=(mid, max(max(tot) * 0.15, 0.3)),
                        fontsize=6, color=GAP_ANN, ha="center", va="bottom")
                gap_start = None

        ax = axes[row]; row += 1
        last_fiber_ax = ax

        def inwin(rec):
            return sum(min(b, end) - max(a, start)
                       for a, b in rec["segs"] if a < end and b > start)
        fib_all = sorted(fibers, key=inwin, reverse=True)
        cluster_totals: Dict[int, int] = {}
        if cluster and fib_all and "cluster" in fib_all[0]:
            for r in fib_all:
                cluster_totals[r["cluster"]] = \
                    cluster_totals.get(r["cluster"], 0) + 1
            by_cluster: Dict[int, List[dict]] = {}
            for r in fib_all:
                by_cluster.setdefault(r["cluster"], []).append(r)
            fib_list = []
            for c in sorted(by_cluster):
                fib_list.extend(sorted(by_cluster[c], key=inwin,
                                       reverse=True)[:max_fibers])
        else:
            fib_list = fib_all[:max_fibers]

        positions: List[float] = []
        spans: List[list] = []
        y = 0.0
        for rec in fib_list:
            c = rec.get("cluster") if cluster else None
            if c is not None:
                if spans and spans[-1][0] == c:
                    spans[-1][2] = y
                else:
                    if spans:
                        y += 0.55
                    spans.append([c, y, y,
                                  cluster_totals.get(c, 1)])
            positions.append(y)
            y += 1.0
        total = y
        stacks.append((sname, ax, fib_list, positions))

        for i, rec in enumerate(fib_list):
            yi = positions[i]
            for a, b in bridge_segs(rec["segs"]):
                lo, hi = max(a, start), min(b, end)
                if hi <= lo:
                    continue
                ax.plot([lo - start, hi - start], [yi, yi], lw=0.9,
                        color=NUC_LINE, zorder=1, solid_capstyle="butt")
            linkers, fires = split_msp_by_fire(rec["msp"], rec["fire_q"])
            for a, b in linkers:
                if b < start or a > end:
                    continue
                ax.add_patch(Rectangle(
                    (max(a, start) - start, yi - 0.25),
                    min(b, end) - max(a, start), 0.50,
                    facecolor=LINKER, ec="none", zorder=2))
            for a, b, q in fires:
                if b < start or a > end:
                    continue
                ax.add_patch(Rectangle(
                    (max(a, start) - start, yi - 0.28),
                    min(b, end) - max(a, start), 0.56,
                    facecolor=fire_tier_color(q), ec="none", zorder=3))
        ax.set_ylim(-0.6, total - 0.2)
        ax.set_yticks([])
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)

        ax.plot([-0.012, -0.012], [0.0, 1.0], transform=ax.transAxes,
                color=NUC_LINE, lw=1.0, clip_on=False, zorder=5)
        ax.plot([-0.012, -0.004], [0.0, 0.0], transform=ax.transAxes,
                color=NUC_LINE, lw=1.0, clip_on=False, zorder=5)
        ax.plot([-0.012, -0.004], [1.0, 1.0], transform=ax.transAxes,
                color=NUC_LINE, lw=1.0, clip_on=False, zorder=5)
        ax.text(-0.022, 0.5, f"{sname}\nSingle Fibers", transform=ax.transAxes,
                fontsize=6.5, ha="right", va="center", zorder=5,
                bbox=dict(boxstyle="round,pad=0.35", facecolor=LABEL_BOX,
                          edgecolor="#7A9A7A", lw=0.6))
        if spans:
            ytf = ax.get_yaxis_transform()
            for cid, y0, y1, n in spans:
                col = plt.cm.tab10((cid - 1) % 10)
                ax.plot([1.004, 1.004], [y0 - 0.3, y1 + 0.3],
                        transform=ytf, color=col, lw=2.2,
                        solid_capstyle="butt", clip_on=False, zorder=6)
                ax.plot([1.001, 1.004], [y0 - 0.3, y0 - 0.3],
                        transform=ytf, color=col, lw=1.2, clip_on=False,
                        zorder=6)
                ax.plot([1.001, 1.004], [y1 + 0.3, y1 + 0.3],
                        transform=ytf, color=col, lw=1.2, clip_on=False,
                        zorder=6)
                ax.text(1.016, (y0 + y1) / 2, f"c{cid} n{n}",
                        transform=ytf, rotation=90, fontsize=6.5,
                        ha="center", va="center", color=col, zorder=6,
                        clip_on=False)

    if gtf:
        ax = axes[row]; row += 1
        draw_gene_track(ax, genes, start, end, span,
                        "TE" if gtf_format == "te" else "gene",
                        pack=pack_track)

    if zoom:
        best = None
        for sname_s, axf, flist, pos_s in stacks:
            for ridx, rec in enumerate(flist):
                nf = sum(1 for a, b, _q in rec["fire_q"]
                         if a < end and b > start)
                iw = sum(min(b, end) - max(a, start)
                         for a, b in rec["segs"] if a < end and b > start)
                if best is None or (nf, iw) > best[0]:
                    best = ((nf, iw), sname_s, axf, pos_s[ridx], rec)
        _key, sname, axf, ypos, rec = best
        if zoom_center is not None:
            zmid = min(max(int(zoom_center), start), end)
            if not any(a <= zmid < b for _lbl, fl in samples for rec in fl
                       for a, b in rec["segs"]):
                logger.warning(
                    f"--zoom-center {zoom_center} has no read coverage in any "
                    f"sample (deletion/assembly gap?); the zoom row will be "
                    f"empty — consider omitting --zoom-center for automatic "
                    f"FIRE-based selection")
        elif zoom_center_mode:
            zmid = diff_center(samples, group_labels or [], start, end,
                               zoom_center_mode)
            logger.info(f"zoom-centre ({zoom_center_mode}): "
                        f"{chrom}:{zmid:,}")
        else:
            fires_in = [(a, b, q) for a, b, q in rec["fire_q"]
                        if a < end and b > start]
            if fires_in:
                a0, b0, _q0 = min(fires_in, key=lambda t: t[2])
                zmid = (max(a0, start) + min(b0, end)) // 2
            else:
                zmid = (start + end) // 2
        zw = min(zoom_bp, span)
        z0 = max(start, min(zmid - zw // 2, end - zw))
        z1 = z0 + zw
        sw = max(zw // 3, 50)
        s0 = max(z0, zmid - sw // 2)
        s1 = min(z1, s0 + sw)

        invf = fig.transFigure.inverted()
        p_top = invf.transform(data_axes[0].transData.transform(
            (s0 - start, data_axes[0].get_ylim()[1])))
        p_bot = invf.transform(data_axes[-1].transData.transform(
            (s1 - start, data_axes[-1].get_ylim()[0])))
        fig.add_artist(Rectangle(
            (p_top[0], p_bot[1]), p_bot[0] - p_top[0], p_top[1] - p_bot[1],
            facecolor="#B9B9B9", alpha=0.30, lw=0, zorder=5,
            clip_on=False))
        axf.add_patch(Rectangle(
            (z0 - start, ypos - 0.55), z1 - z0, 1.1,
            facecolor=HILITE, ec=HILITE_EC, lw=0.7, zorder=0.4))

        pos = axes[-1].get_position()
        pos_d = data_axes[-1].get_position()
        zoff, zlen_w = z0, z1 - z0
        lane = max(zlen_w // 10, 120)
        inv0 = fig.transFigure.inverted()
        cs = inv0.transform(data_axes[-1].transData.transform(
            ((s0 + s1) / 2 - start, data_axes[-1].get_ylim()[0])))[0]
        zwidth = 0.85 * pos_d.width
        lo = pos_d.x0 + 0.03 * pos_d.width
        hi = pos_d.x0 + 0.97 * pos_d.width - zwidth
        xc = (zlen_w / 2) / (zlen_w + lane + 260)
        zx0 = min(max(cs - xc * zwidth, lo), hi)
        axes[-1].set_position([zx0, pos.y0, zwidth, pos.height])
        ax = axes[-1]
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlim(0, zlen_w + lane + 260)
        ax.set_ylim(-0.8, 1.5)
        ax.add_patch(Rectangle((s0 - z0, -0.8), s1 - s0, 2.3,
                               facecolor="#B9B9B9", alpha=0.25, lw=0,
                               zorder=5, clip_on=False))
        for a, b in bridge_segs(rec["segs"]):
            lo, hi = max(a, z0), min(b, z1)
            if hi > lo:
                ax.plot([lo - zoff, hi - zoff], [0, 0], lw=1.4,
                        color=NUC_LINE, zorder=1, solid_capstyle="butt")
        linkers, fires = split_msp_by_fire(rec["msp"], rec["fire_q"])
        covered: List[Tuple[int, int]] = []
        label_cands: List[Tuple[str, int, int]] = []
        for a, b in linkers:
            lo, hi = max(a, z0), min(b, z1)
            if hi <= lo:
                continue
            ax.add_patch(Rectangle((lo - zoff, -0.22), hi - lo, 0.44,
                                   facecolor=LINKER, ec="none", zorder=2))
            covered.append((lo, hi))
            label_cands.append(("L", lo, hi))
        for a, b, q in fires:
            lo, hi = max(a, z0), min(b, z1)
            if hi <= lo:
                continue
            ax.add_patch(Rectangle((lo - zoff, -0.25), hi - lo, 0.50,
                                   facecolor=fire_tier_color(q),
                                   ec="none", zorder=3))
            covered.append((lo, hi))
            label_cands.append(("RE", lo, hi))
        for a, b in bridge_segs(rec["segs"]):
            lo, hi = max(a, z0), min(b, z1)
            if hi <= lo:
                continue
            cur = lo
            for ca, cb in sorted(covered):
                if cb <= cur or ca >= hi:
                    continue
                if ca > cur:
                    label_cands.append(("n", cur, ca))
                cur = max(cur, cb)
            if hi > cur:
                label_cands.append(("n", cur, hi))
        inv_px = ax.transData.inverted()
        x_per_px = inv_px.transform((1, 0))[0] - inv_px.transform((0, 0))[0]
        placed: List[Tuple[float, float, int]] = []
        for typ in ("L", "RE", "n"):
            lst = [c for c in label_cands if c[0] == typ]
            if not lst:
                continue
            _, lo, hi = max(lst, key=lambda c: c[2] - c[1])
            cx = (lo + hi) / 2 - zoff
            w = (len(typ) * 0.62 * 7.5 * dpi / 72 + 4) * x_per_px
            cx = min(max(cx, w / 2), zlen_w - w / 2)
            x0, x1 = cx - w / 2, cx + w / 2
            margin = 4 * x_per_px
            level = 0
            while any(lv == level and
                      not (x1 + margin < p0 or x0 - margin > p1)
                      for p0, p1, lv in placed):
                level += 1
            placed.append((x0, x1, level))
            ax.text(cx, 0.42 + 0.34 * level, typ, ha="center", va="bottom",
                    fontsize=7.5, zorder=6)
        ax.plot([zlen_w + lane + 20, zlen_w + lane + 170], [0, 0], lw=2,
                color=NUC_LINE)
        ax.text(zlen_w + lane + 95, 0.10, "150 bp", ha="center", va="bottom",
                fontsize=7)
        ax.set_ylabel(f"{sname}\nzoom", fontsize=7, rotation=0, ha="right",
                      va="center")

        inv = fig.transFigure.inverted()
        axb = data_axes[-1]
        yb = axb.get_ylim()[0]
        pL = inv.transform(axb.transData.transform((s0 - start, yb)))
        pR = inv.transform(axb.transData.transform((s1 - start, yb)))
        ztop = ax.get_ylim()[1]
        zL = inv.transform(ax.transData.transform((s0 - z0, ztop)))
        zR = inv.transform(ax.transData.transform((s1 - z0, ztop)))
        for px, py, zx, zy in ((pL[0], pL[1], zL[0], zL[1]),
                               (pR[0], pR[1], zR[0], zR[1])):
            fig.add_artist(Line2D([px, zx], [py, zy], color="#9A9A9A",
                                  lw=0.8, ls=(0, (4, 3)), zorder=6))


    axes[0].set_title(f"{name}  ({chrom}:{start:,}-{end:,})",
                      fontsize=11, loc="center", pad=26)
    handles = [
        Rectangle((0, 0), 1, 1, facecolor=LINKER, label="L linker DNA (MSP)"),
        Rectangle((0, 0), 1, 1, facecolor=FIRE_ORANGE,
                  label="MSP FIRE q>0.05"),
        Rectangle((0, 0), 1, 1, facecolor=FIRE_RED,
                  label="MSP FIRE 0.01<q<=0.05"),
        Rectangle((0, 0), 1, 1, facecolor=FIRE_DKRED,
                  label="MSP FIRE q<=0.01 (RE/P)"),
    ]
    pos_d0 = data_axes[0].get_position()
    cx = pos_d0.x0 + pos_d0.width / 2
    fig.legend(handles=handles, frameon=False, fontsize=7, ncol=4,
               loc="lower center",
               bbox_to_anchor=(cx, pos_d0.y0 + pos_d0.height + 0.002))
    out = Path(out_base)
    out.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(f"{out_base}.{fmt}", dpi=dpi, bbox_inches="tight",
                    facecolor="white")
        logger.info(f"saved {out_base}.{fmt}")
    plt.close(fig)

def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry: parse arguments, load fibers per sample, render every
    requested figure variant.  Returns 0 on success.

    The sample arguments consume the config's native dicts (JSON), so the
    workflow layer can pass its config values through without inventing an
    intermediate string format.
    """
    p = argparse.ArgumentParser(
        description="Paper-style fiber-seq locus browser (Fig2H scheme).")
    p.add_argument("--locus", required=True, help="chrom:start-end|name")
    p.add_argument("--sample-sams", required=True,
                   help="JSON dict sample_id -> SAM/BAM path (the config-"
                        "native form, passed straight through)")
    p.add_argument("--sample-group-dict", default="{}",
                   help="JSON dict sample_id -> group label shown in the "
                        "figure labels, e.g. '{\"s1\": \"aged\"}'")
    p.add_argument("--out-dir", required=True,
                   help="output directory; writes <name>.<fmt> and "
                        "<name>_zoom.<fmt> per requested variant")
    p.add_argument("--format", dest="formats", action="append", default=None,
                   help="image format (repeatable; png pdf svg ps eps tif "
                        "tiff jpg jpeg pgf raw rgba)")
    p.add_argument("--variant", action="append", default=None,
                   choices=["plain", "zoom"],
                   help="which figure variants to write (repeatable)")
    p.add_argument("--max-fibers", type=int, default=12)
    p.add_argument("--zoom-bp", type=int, default=2100,
                   help="width of the zoomed region in bp (the light-blue "
                        "box; the grey key shadow is 1/3 of it)")
    p.add_argument("--gtf", default=None,
                   help="optional GTF/GTF.gz or BED/BED.gz annotation: adds "
                        "an annotation track (exon boxes/element blocks, "
                        "strand arrows, names) at the bottom of every "
                        "figure; BED input draws one block per row labeled "
                        "by the name column, packed into lanes longest-first "
                        "so short non-overlapping elements share rows; the "
                        "zoom's grey key shadow extends across it")
    p.add_argument("--gtf-format", default="gene", choices=["gene", "te"],
                   help="annotation dialect of --gtf: 'gene' = standard gene "
                        "models (rows merged per gene_id); 'te' = "
                        "RepeatMasker-style TE GTF (gene_id = family, "
                        "transcript_id = copy id): one row per element, "
                        "labeled by copy id, no intron backbone between "
                        "elements")
    p.add_argument("--zoom-center", type=int, default=None,
                   help="genomic coordinate the blue zoom box (and its grey "
                        "key shadow) is centered on; default: the best "
                        "FIRE call of the representative fiber (locus "
                        "midpoint when the locus has no FIRE); out-of-locus "
                        "values are clamped to the locus")
    p.add_argument("--zoom-center-mode", default=None,
                   choices=["diff-fire", "diff-cpg"],
                   help="automatic zoom-centre rule: 'diff-fire' centres on "
                        "the position of maximal absolute between-group "
                        "FIRE-score difference, 'diff-cpg' on the maximal "
                        "m5CpG difference (exactly two groups in "
                        "--sample-group-dict are required). An explicit "
                        "--zoom-center takes precedence")
    p.add_argument("--sample-order", default=None,
                   help="comma-separated sample_ids fixing the display order "
                        "top to bottom (e.g. 's_youth,s_aged'); samples not "
                        "listed keep their input order below the listed ones")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--cluster", action="store_true",
                   help="cluster the fiber rows by their per-bin "
                        "accessibility pattern (MSP, pooled across all "
                        "samples); rows are regrouped per cluster with "
                        "tinted brackets and full-cluster counts on the "
                        "right margin, drawing up to --max-fibers "
                        "representative fibers (most aligned bases) per "
                        "cluster")
    p.add_argument("--cluster-k", type=int, default=0,
                   help="number of clusters for --cluster; 0 = automatic "
                        "(highest silhouette over 2..k_max, k_max = "
                        "max(6, min(15, fibers/20)) — scales with fiber "
                        "count, keeps >= ~20 fibers per cluster on average)")
    p.add_argument("--cluster-bin", type=int, default=100,
                   help="bin size in bp for the --cluster accessibility "
                        "pattern")
    args = p.parse_args(argv)
    m = re.match(r"(\S+):(\d+)-(\d+)\|(.+)", args.locus)
    if not m:
        p.error("--locus must be chrom:start-end|name")
    locus = (m.group(1), int(m.group(2)), int(m.group(3)), m.group(4))
    formats = args.formats or ["png"]
    bad = [f for f in formats if f not in VALID_FORMATS]
    if bad:
        p.error(f"unsupported formats {bad}")
    setup_logging()
    sams = json.loads(args.sample_sams)
    groups = json.loads(args.sample_group_dict)
    samples_map: Dict[str, tuple] = {}
    for sid, sam_path in sams.items():
        label = f"{sid} ({groups[sid]})" if sid in groups else sid
        fibers = parse_sam(sam_path, *locus[:3])
        nfire = sum(len(r["fire_q"]) for r in fibers)
        logger.info(f"{label}: {len(fibers)} primary fibers, {nfire} FIRE calls")
        samples_map[sid] = (label, fibers)
    order = ([s.strip() for s in args.sample_order.split(",") if s.strip()]
             if args.sample_order else [])
    unknown = [s for s in order if s not in samples_map]
    if unknown:
        p.error(f"--sample-order ids not in --sample-sams: {unknown}")
    ordered = order + [s for s in sams if s not in order]
    samples = [samples_map[s] for s in ordered]
    group_labels = [groups.get(s, s) for s in ordered]
    cluster_info = None
    if args.cluster:
        cluster_info = assign_clusters(samples, locus[1], locus[2],
                                       args.cluster_bin, args.cluster_k)
        if cluster_info:
            logger.info("cluster: drawing up to %d representative fibers "
                        "per cluster (bracket counts are full cluster "
                        "sizes)", args.max_fibers)
    variants = args.variant or ["plain"]
    out_dir = Path(args.out_dir)
    name = locus[3]
    for variant in variants:
        out_base = str(out_dir / (name if variant == "plain" else f"{name}_zoom"))
        plot_locus(locus, samples, out_base, formats, args.max_fibers, args.dpi,
                   zoom=(variant == "zoom"), zoom_bp=args.zoom_bp,
                   gtf=args.gtf, gtf_format=args.gtf_format,
                   zoom_center=args.zoom_center,
                   zoom_center_mode=args.zoom_center_mode,
                   group_labels=group_labels,
                   cluster=bool(cluster_info))
    return 0

if __name__ == "__main__":
    sys.exit(main())
