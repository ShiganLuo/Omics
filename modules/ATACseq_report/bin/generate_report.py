#!/usr/bin/env python3
"""
ATAC-seq QC Report Generator

Generates:
  1. PPT report with QC summary (FRiP, TSSe with ENCODE threshold bands,
     sex call, peak count), fragment-size distribution, and
     peaks-vs-annotation summary.
  2. Excel workbook with the same tables.

Usage:
    python generate_report.py \
        --samples s1 --samples s2 \
        --qc-dir ... --tssenrich-dir ... --fragment-dir ... \
        --sexcheck-dir ... --qc-summary-dir ... \
        --peaks-dir ... --annotation-dir ... \
        --output report.pptx --excel-output report.xlsx
"""

import argparse
import csv
import os
import shutil
import sys
import time
import tempfile
from collections import Counter
from typing import List, Optional

import logging


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream=None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers."""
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


LOGGER_NAME = "ATACseq_report"
logger = setup_logger(LOGGER_NAME, logging.INFO, stream=sys.stdout)

EXCEL_MAX_ROWS = 1_048_576
EXCEL_MAX_FILE_MB = 200


def estimate_lines_size_mb(lines) -> float:
    """Estimate the xlsx size (MB) a list of row strings expands to."""
    return sum(len(str(line)) for line in lines) * 1.5 / 1024**2


def sheet_row_capacity(header_rows: int = 1) -> int:
    """Max data rows per sheet given rows already used by banner/header rows."""
    return EXCEL_MAX_ROWS - header_rows


def split_lines(lines, capacity: int) -> List[list]:
    """Split a list of rows into consecutive chunks of at most *capacity* rows."""
    if len(lines) <= capacity:
        return [list(lines)]
    return [list(lines[i:i + capacity]) for i in range(0, len(lines), capacity)]


def part_path(output_path: str, part_index: int) -> str:
    """Workbook path for *part_index* (1-based); part 1 keeps *output_path*."""
    if part_index <= 1:
        return output_path
    root, ext = os.path.splitext(output_path)
    return f"{root}_part{part_index}{ext}"


def continuation_sheet_name(base: str, part_index: int, max_len: int = 31) -> str:
    """Sheet name for the *part_index*-th row chunk (part 1 keeps *base*)."""
    if part_index <= 1:
        return base[:max_len]
    suffix = f"_p{part_index}"
    return base[:max_len - len(suffix)] + suffix


def sanitize_sheet_name(name: str, max_len: int = 31) -> str:
    """Strip characters Excel rejects in sheet names and cap the length."""
    for ch in ":\\/?*[]":
        name = name.replace(ch, "_")
    return name[:max_len]


def unique_sheet_name(name: str, used: set, max_len: int = 31) -> str:
    """Return *name* (<= max_len chars) not yet in *used*; adds it to *used*."""
    base = sanitize_sheet_name(name, max_len)
    title = base
    if title in used:
        for n in range(1, 100):
            suffix = str(n)
            candidate = base[:max_len - len(suffix)] + suffix
            if candidate not in used:
                title = candidate
                break
    used.add(title)
    return title


def plan_workbook_parts(sheet_jobs, max_file_mb: float = EXCEL_MAX_FILE_MB):
    """Group sheet jobs into workbooks by estimated xlsx size.

    Each job dict must carry ``est_mb``; a job whose estimate alone exceeds
    *max_file_mb* is placed in its own workbook. Order is preserved.
    """
    parts = []
    current = []
    current_mb = 0.0
    for job in sheet_jobs:
        est = float(job.get("est_mb", 0.0))
        if est >= max_file_mb:
            if current:
                parts.append(current)
                current, current_mb = [], 0.0
            parts.append([job])
            continue
        if current and current_mb + est > max_file_mb:
            parts.append(current)
            current, current_mb = [], 0.0
        current.append(job)
        current_mb += est
    if current or not parts:
        parts.append(current)
    return parts



import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_FONT_PREFERENCE = ["Times New Roman", "SimSun", "WenQuanYi Zen Hei",
                    "WenQuanYi Micro Hei", "Noto Sans CJK SC",
                    "Source Han Sans SC", "SimHei", "DejaVu Sans"]
_available_fonts = []
for _font_name in _FONT_PREFERENCE:
    try:
        matplotlib.font_manager.findfont(_font_name, fallback_to_default=False)
        _available_fonts.append(_font_name)
    except Exception:
        continue
if _available_fonts:
    plt.rcParams["font.family"] = _available_fonts
plt.rcParams["axes.unicode_minus"] = False
import numpy as np
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

PlotFormat = str

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

_PICK_EXTS = ("png", "jpg", "jpeg", "tif", "tiff",
              "pdf", "svg", "ps", "eps", "pgf", "raw", "rgba")
_RASTER_EXTS = ("png", "jpg", "jpeg", "tif", "tiff")


def _pick_variant(base: str) -> str:
    """Raster-first existing variant of a consumed producer figure.

    *base* is the legacy hardcoded path (with extension); the scan probes
    ``<stem>.<fmt>`` in raster-first order and returns the first existing
    file, falling back to *base* when no variant exists.
    """
    stem, ext = os.path.splitext(base)
    if ext.lstrip(".").lower() not in _PICK_EXTS:
        stem = base
    for fmt in _PICK_EXTS:
        cand = "{}.{}".format(stem, fmt)
        if os.path.isfile(cand):
            return cand
    return base


def _embeddable(path: str) -> bool:
    """True when *path* exists as a raster PPTX can embed.

    Vector-only variants (svg/pdf/...) degrade like missing figures —
    python-pptx embeds rasters only, so never hand them to add_picture.
    """
    return (bool(path) and os.path.isfile(path)
            and os.path.splitext(path)[1].lstrip(".").lower() in _RASTER_EXTS)


SLIDE_W = 10.0
SLIDE_H = 5.625
HEADER_H = 0.65
MARGIN_L = 0.45
CONTENT_W = SLIDE_W - 2 * MARGIN_L
CONTENT_TOP = HEADER_H + 0.18
DPI = 300

C_NAVY = RGBColor(0x18, 0x25, 0x43)
C_ACCENT = RGBColor(0x00, 0x94, 0xD8)
C_GREEN = RGBColor(0x00, 0xA8, 0x78)
C_RED = RGBColor(0xD6, 0x45, 0x45)
C_ORANGE = RGBColor(0xF0, 0x9A, 0x36)
C_TEXT = RGBColor(0x33, 0x33, 0x33)
C_MUTED = RGBColor(0x74, 0x74, 0x74)
C_BG = RGBColor(0xF6, 0xF8, 0xFB)
C_WHITE = RGBColor(0xFF, 0xFF, 0xFF)
C_ROW_ALT = RGBColor(0xF1, 0xF5, 0xFA)

FRIP_THRESH = 0.20
TSSE_CONCERNING = 10.0
TSSE_IDEAL = 15.0

I18N = {
    "zh": {
        "report_title": "ATAC-seq QC 分析报告",
        "pipeline_label": "分析流程", "date_label": "报告日期",
        "qc_summary_title": "QC 汇总",
        "fragment_title": "片段大小分布",
        "annotation_title": "Peak 注释 — 基因组区域分布",
        "summary_title": "总结与 QC 评估",
        "sample": "样本", "frip_score": "FRiP", "sex_call": "Sex Call",
        "peak_count": "Peak 数",
    },
    "en": {
        "report_title": "ATAC-seq QC Report",
        "pipeline_label": "Pipeline", "date_label": "Date",
        "qc_summary_title": "QC Summary",
        "fragment_title": "Fragment Size Distribution",
        "annotation_title": "Peak Annotation — Genomic Region Distribution",
        "summary_title": "Summary & QC Assessment",
        "sample": "Sample", "frip_score": "FRiP", "sex_call": "Sex Call",
        "peak_count": "Peak Count",
    },
}


def t(key, lang="zh"):
    return I18N.get(lang, I18N["zh"]).get(key, key)


def tsse_band(value):
    """ENCODE TSSe threshold band (mm10 Refseq).

    Below 10 is concerning, 10-15 acceptable, above 15 ideal.
    """
    if value is None:
        return "-"
    if value < TSSE_CONCERNING:
        return "concerning"
    if value <= TSSE_IDEAL:
        return "acceptable"
    return "ideal"


def _header(slide, text):
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(SLIDE_W), Inches(HEADER_H))
    bar.fill.solid(); bar.fill.fore_color.rgb = C_NAVY; bar.line.fill.background()
    tx = slide.shapes.add_textbox(Inches(MARGIN_L), Inches(0.08), Inches(CONTENT_W), Inches(0.45))
    p = tx.text_frame.paragraphs[0]
    p.text = text; p.font.size = Pt(22); p.font.bold = True; p.font.color.rgb = C_WHITE


def _bg(slide):
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = C_BG


def _textbox(slide, left, top, width, height, text, font_size=11, bold=False, color=C_TEXT, align=PP_ALIGN.LEFT):
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame; tf.word_wrap = True
    p = tf.paragraphs[0]; p.text = text; p.font.size = Pt(font_size)
    p.font.bold = bold; p.font.color.rgb = color; p.alignment = align
    return box


def _bullets(slide, left, top, width, height, items, font_size=10, color=C_TEXT):
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame; tf.word_wrap = True
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = f"• {item}"; p.font.size = Pt(font_size); p.font.color.rgb = color; p.space_after = Pt(3)
    return box


def _table(slide, left, top, width, height, data, font_size=10):
    rows, cols = len(data), len(data[0]) if data else 1
    shape = slide.shapes.add_table(rows, cols, Inches(left), Inches(top), Inches(width), Inches(height))
    tbl = shape.table
    for r, row in enumerate(data):
        for c, val in enumerate(row):
            cell = tbl.cell(r, c); cell.text = str(val); cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            if r == 0:
                cell.fill.solid(); cell.fill.fore_color.rgb = C_ACCENT
            elif r % 2 == 0:
                cell.fill.solid(); cell.fill.fore_color.rgb = C_ROW_ALT
            for p in cell.text_frame.paragraphs:
                p.font.size = Pt(font_size)
                p.font.bold = (r == 0); p.font.color.rgb = C_WHITE if r == 0 else C_TEXT
    return tbl


def _add_img(slide, path, left, top, max_w, max_h):
    if path and _embeddable(path):
        slide.shapes.add_picture(path, Inches(left), Inches(top), Inches(max_w), Inches(max_h))


def discover_samples(peaks_dir, qc_dir, samples):
    """Sample IDs from config, else discovered from the peaks/FRiP dirs."""
    if samples:
        return list(samples)
    found = []
    for d in (peaks_dir, qc_dir):
        if d and os.path.isdir(d):
            for entry in sorted(os.listdir(d)):
                if os.path.isdir(os.path.join(d, entry)) and entry not in found:
                    found.append(entry)
    return found


def load_frip(qc_dir, sample):
    """Parse {qc_dir}/{sample}/{sample}.FRiP.txt -> float or None."""
    ff = os.path.join(qc_dir, sample, f"{sample}.FRiP.txt")
    if not os.path.isfile(ff):
        return None
    with open(ff) as f:
        for ln in f:
            parts = ln.strip().split()
            if len(parts) >= 2:
                try:
                    return float(parts[1])
                except ValueError:
                    continue
    return None


def load_peak_count(peaks_dir, sample):
    """Count narrowPeak lines for one sample."""
    pf = os.path.join(peaks_dir, sample, f"{sample}_peaks.narrowPeak")
    if not os.path.isfile(pf):
        return 0
    with open(pf) as f:
        return sum(1 for ln in f if ln.strip() and not ln.startswith("#"))


def load_annotation(annotation_dir, sample):
    """Parse HOMER annotatePeaks.txt -> (region counts, rows)."""
    af = os.path.join(annotation_dir, sample, f"{sample}_peaks.annotatePeaks.txt")
    if not os.path.isfile(af):
        return None, []
    regions = Counter()
    rows = []
    with open(af) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        for row in reader:
            if len(row) >= 10:
                ann = row[7].strip() if len(row) > 7 else ""
                if "Promoter" in ann: regions["promoter"] += 1
                elif "Exon" in ann: regions["exon"] += 1
                elif "Intron" in ann: regions["intron"] += 1
                elif "Intergenic" in ann: regions["intergenic"] += 1
                elif "TTS" in ann: regions["tts"] += 1
                else: regions["other"] += 1
                rows.append({
                    "peak_id": row[0], "chr": row[1], "start": row[2], "end": row[3],
                    "strand": row[4] if len(row) > 4 else "", "score": row[5] if len(row) > 5 else "",
                    "annotation": row[7] if len(row) > 7 else "",
                    "detailed_annotation": row[8] if len(row) > 8 else "",
                    "distance_to_tss": row[9] if len(row) > 9 else "",
                    "nearest_promoter": row[10] if len(row) > 10 else "",
                    "entrez_id": row[11] if len(row) > 11 else "",
                    "gene_name": row[15] if len(row) > 15 else "",
                    "gene_alias": row[16] if len(row) > 16 else "",
                    "gene_description": row[17] if len(row) > 17 else "",
                    "gene_type": row[18] if len(row) > 18 else "",
                })
    return (dict(regions) if regions else None), rows


def load_top_genes(annotation_dir, sample, top_n=5):
    """Top target genes ranked by peak score."""
    _, rows = load_annotation(annotation_dir, sample)
    scored = [{"gene": r["gene_name"] or r["annotation"],
               "position": f"{r['chr']}:{r['start']}-{r['end']}",
               "score": float(r["score"]) if r["score"] else 0,
               "distance_to_tss": r["distance_to_tss"]}
              for r in rows if r["score"]]
    scored.sort(key=lambda x: -x["score"])
    return scored[:top_n]


def load_tss_distances(annotation_dir, sample):
    """Distance-to-TSS summary from HOMER annotation rows."""
    _, rows = load_annotation(annotation_dir, sample)
    distances = []
    for r in rows:
        try: distances.append(abs(int(r["distance_to_tss"])))
        except (ValueError, TypeError): pass
    if not distances: return None
    total = len(distances)
    w1 = sum(1 for d in distances if d <= 1000)
    w5 = sum(1 for d in distances if d <= 5000)
    w10 = sum(1 for d in distances if d <= 10000)
    return {"total": total, "distances": distances,
            "within_1kb": w1, "within_1kb_pct": w1/total*100,
            "within_5kb": w5, "within_5kb_pct": w5/total*100,
            "within_10kb": w10, "within_10kb_pct": w10/total*100}


def load_tssenrichment(tssenrich_dir):
    """Parse TSSenrichment.tsv -> {sample: tsse_float}.

    Tolerant to header naming: the sample column is the first column whose
    lowercase name is in {sample, sample_id, sample_name, id} (else the
    first column); the TSSe column is the first column whose lowercase name
    contains 'tsse' or 'tss_enrichment' or 'tss enrichment' (else the last
    numeric column).
    """
    tf = os.path.join(tssenrich_dir, "TSSenrichment.tsv")
    if not os.path.isfile(tf):
        return {}
    out = {}
    with open(tf) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if not header:
            return {}
        low = [h.strip().lower() for h in header]
        sample_idx = 0
        for cand in ("sample", "sample_id", "sample_name", "id"):
            if cand in low:
                sample_idx = low.index(cand)
                break
        tsse_idx = None
        for i, h in enumerate(low):
            if "tsse" in h or "tss_enrichment" in h or "tss enrichment" in h:
                tsse_idx = i
                break
        for row in reader:
            if not row or len(row) <= sample_idx:
                continue
            sample = row[sample_idx].strip()
            if not sample:
                continue
            val = None
            if tsse_idx is not None and tsse_idx < len(row):
                try:
                    val = float(row[tsse_idx])
                except ValueError:
                    val = None
            if val is None:
                for cell in reversed(row):
                    try:
                        val = float(cell)
                        break
                    except ValueError:
                        continue
            if val is not None:
                out[sample] = val
    return out


def load_fragment_size(fragment_dir):
    """Parse FragmentSize.txt -> {sample: [(insertion_size, count), ...]}.

    Wide table: first column is insertion-size, remaining columns are
    sample IDs, values are counts.
    """
    ff = os.path.join(fragment_dir, "fragment", "FragmentSize.txt")
    if not os.path.isfile(ff):
        return {}
    out = {}
    with open(ff) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 2:
            return {}
        sample_cols = [(i, h.strip()) for i, h in enumerate(header[1:], start=1) if h.strip()]
        for _, s in sample_cols:
            out[s] = []
        for row in reader:
            if not row or len(row) < 2:
                continue
            try:
                size = int(float(row[0]))
            except ValueError:
                continue
            for i, s in sample_cols:
                if i < len(row):
                    try:
                        count = int(float(row[i]))
                    except ValueError:
                        count = 0
                    out[s].append((size, count))
    return out


def get_fragment_figure(fragment_dir):
    """Existing fragment-size figure (raster-first variant) or None."""
    base = os.path.join(fragment_dir, "fragment", "FragmentSize.png")
    path = _pick_variant(base)
    return path if os.path.isfile(path) else None


def load_sexcheck(sexcheck_dir):
    """Parse sexcheck.tsv -> {sample: {sex, ratio_x_to_y, ...}}."""
    sf = os.path.join(sexcheck_dir, "sexcheck.tsv")
    if not os.path.isfile(sf):
        return {}
    out = {}
    with open(sf) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = (row.get("sample") or row.get("sample_id") or "").strip()
            if not sample:
                continue
            out[sample] = dict(row)
    return out


def load_qc_summary(qc_summary_dir):
    """Parse qc_summary.tsv -> {sample: {metric: value}}."""
    qf = os.path.join(qc_summary_dir, "qc_summary.tsv")
    if not os.path.isfile(qf):
        return {}
    out = {}
    with open(qf) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = (row.get("sample_id") or row.get("sample") or "").strip()
            if not sample:
                continue
            out[sample] = dict(row)
    return out


FIG_DIR = ""
FIG_MANIFEST = []
_TEMP_EMBEDS = []


def save_fig(fig, name, image_formats: Optional[List[PlotFormat]] = None,
             dpi=DPI):
    """Write every figure as ``<FIG_DIR>/<name>.<fmt>`` and return the raster
    path used for PPTX embedding (the png variant when produced, else a
    temporary png). Save formats. Default ``["png"]``."""
    if image_formats is None:
        image_formats = ["png"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}")
    os.makedirs(FIG_DIR, exist_ok=True)
    for fmt in image_formats:
        out_path = os.path.join(FIG_DIR, f"{name}.{fmt}")
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        FIG_MANIFEST.append((name, f"{name}.{fmt}"))
    if "png" in image_formats:
        embed = os.path.join(FIG_DIR, f"{name}.png")
    else:
        embed = tempfile.mktemp(suffix=".png")
        fig.savefig(embed, dpi=dpi, bbox_inches="tight")
        _TEMP_EMBEDS.append(embed)
    plt.close(fig)
    return embed


def plot_fragment_size(frag_data, image_formats=None, dpi=DPI):
    """Per-sample fragment-size distribution from FragmentSize.txt."""
    if not frag_data:
        return None
    fig, ax = plt.subplots(figsize=(8, 4))
    for sample, pairs in frag_data.items():
        if not pairs:
            continue
        sizes = [p[0] for p in pairs]
        counts = [p[1] for p in pairs]
        total = sum(counts) or 1
        ax.plot(sizes, [c / total for c in counts], label=sample, linewidth=1.2)
    ax.set_xlabel("Fragment size (bp)")
    ax.set_ylabel("Fraction")
    ax.set_title("Fragment Size Distribution")
    ax.legend(fontsize=8)
    plt.tight_layout()
    return save_fig(fig, "fragment_size", image_formats, dpi=dpi)


def plot_annotation(anns, lang="zh", image_formats=None, dpi=DPI):
    """Peak annotation genomic region distribution."""
    if not anns: return None
    labels = ["promoter", "exon", "intron", "intergenic", "tts", "other"]
    samples = list(anns.keys())
    fig, ax = plt.subplots(figsize=(8, 4))
    x = np.arange(len(samples)); width = 0.12
    for i, label in enumerate(labels):
        vals = [anns[s].get(label, 0) for s in samples]
        ax.bar(x + i * width, vals, width, label=label)
    ax.set_xticks(x + width * 2.5); ax.set_xticklabels(samples)
    ax.set_ylabel("Peak Count"); ax.set_title("Peak Annotation — Genomic Region Distribution")
    ax.legend(fontsize=7, ncol=3); plt.tight_layout()
    return save_fig(fig, "annotation", image_formats, dpi=dpi)


def plot_tss_distance(tss_stats, image_formats=None, dpi=DPI):
    """Distance-to-TSS distribution."""
    fig, ax = plt.subplots(figsize=(8, 4))
    for sample, ts in tss_stats.items():
        if ts and ts.get("distances"):
            bins = np.arange(0, max(min(ts["distances"]), 10000) + 100, 100)
            ax.hist(ts["distances"], bins=bins, alpha=0.5, label=sample, density=True)
    ax.set_xlabel("Distance to TSS (bp)"); ax.set_ylabel("Density")
    ax.set_title("TSS Distance Distribution"); ax.set_xlim(0, 10000); ax.legend(fontsize=8)
    plt.tight_layout()
    return save_fig(fig, "tss_distance", image_formats, dpi=dpi)


def build_title_slide(prs, title, subtitle, date, pipeline, lang):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = C_NAVY
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(SLIDE_W), Inches(1.8))
    bar.fill.solid(); bar.fill.fore_color.rgb = C_NAVY; bar.line.fill.background()
    _textbox(slide, MARGIN_L, 0.35, CONTENT_W, 0.6, title, font_size=28, bold=True, color=C_WHITE)
    _textbox(slide, MARGIN_L, 1.0, CONTENT_W, 0.4, subtitle, font_size=14, color=RGBColor(0xB0, 0xC4, 0xDE))
    meta = []
    if pipeline: meta.append(f"{t('pipeline_label', lang)}: {pipeline}")
    if date: meta.append(f"{t('date_label', lang)}: {date}")
    if meta: _textbox(slide, MARGIN_L, 2.2, CONTENT_W, 0.3, "  |  ".join(meta), font_size=10, color=C_MUTED)
    band = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.8), Inches(4.8), Inches(8.4), Inches(0.15))
    band.fill.solid(); band.fill.fore_color.rgb = C_ACCENT; band.line.fill.background()


def build_qc_summary_slide(prs, samples, frips, tsses, sexes, peaks, lang):
    """QC summary table: FRiP, TSSe with ENCODE band, sex call, peak count."""
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("qc_summary_title", lang))
    data = [[t("sample", lang), t("frip_score", lang), "TSSe", "TSSe Band", t("sex_call", lang), t("peak_count", lang)]]
    for s in samples:
        frip = frips.get(s)
        tsse = tsses.get(s)
        sex = sexes.get(s, {}).get("sex", "-") if sexes.get(s) else "-"
        n_peaks = peaks.get(s, 0)
        data.append([
            s,
            f"{frip*100:.1f}%" if frip is not None else "-",
            f"{tsse:.2f}" if tsse is not None else "-",
            tsse_band(tsse),
            sex,
            str(n_peaks),
        ])
    _table(slide, MARGIN_L, CONTENT_TOP, CONTENT_W, 0.28 * len(data), data)
    bullets = [
        "ENCODE TSSe 阈值(mm10 Refseq): <10 concerning, 10-15 acceptable, >15 ideal" if lang == "zh" else "ENCODE TSSe thresholds (mm10 Refseq): <10 concerning, 10-15 acceptable, >15 ideal",
        "FRiP 反映 reads 在 peak 区域的富集程度;Sex call 来自 sexcheck" if lang == "zh" else "FRiP measures read enrichment in peaks; sex call from sexcheck",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_fragment_slide(prs, img_path, frag_data, lang):
    """Fragment-size distribution figure + per-sample median/mean table."""
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("fragment_title", lang))
    _add_img(slide, img_path, MARGIN_L, CONTENT_TOP, 6.0, 3.5)
    data = [[t("sample", lang), "Median (bp)", "Mean (bp)"]]
    for s, pairs in frag_data.items():
        if not pairs:
            continue
        sizes = [p[0] for p in pairs]
        counts = [p[1] for p in pairs]
        total = sum(counts) or 1
        mean = sum(sz * c for sz, c in pairs) / total
        cum = 0
        median = sizes[0]
        for sz, c in pairs:
            cum += c
            if cum >= total / 2:
                median = sz
                break
        data.append([s, str(median), f"{mean:.1f}"])
    _table(slide, 6.5, CONTENT_TOP, 3.2, 0.22 * len(data), data, font_size=10)
    bullets = [
        "片段大小分布反映 ATAC-seq 文库的核小体周期性" if lang == "zh" else "Fragment size distribution reflects nucleosome periodicity in ATAC-seq libraries",
        "典型 ATAC-seq 文库应呈现无核小体区(NFR)与单核小体峰" if lang == "zh" else "Typical ATAC-seq libraries show nucleosome-free region (NFR) and mononucleosome peaks",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_annotation_slide(prs, img_path, anns, lang):
    """Peaks-vs-annotation summary: region distribution chart + table."""
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("annotation_title", lang))
    _add_img(slide, img_path, MARGIN_L, CONTENT_TOP, 6.0, 3.5)
    labels = ["promoter", "exon", "intron", "intergenic", "tts", "other"]
    data = [[t("sample", lang)] + labels]
    for s, reg in anns.items():
        data.append([s] + [str(reg.get(l, 0)) for l in labels])
    _table(slide, 6.5, CONTENT_TOP, 3.2, 0.22 * len(data), data, font_size=10)
    bullets = [
        "HOMER annotatePeaks.pl 将 peaks 注释到最近的基因和基因组区域" if lang == "zh" else "HOMER annotatePeaks.pl annotates peaks to nearest genes and genomic regions",
        "Promoter 区域的 peak 优先关注，可能直接影响基因表达调控" if lang == "zh" else "Peaks in promoter regions are of primary interest for gene regulation",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_summary_slide(prs, samples, frips, tsses, sexes, peaks, lang):
    """Per-sample QC status table."""
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("summary_title", lang))
    data = [[t("sample", lang), t("frip_score", lang), "TSSe", "TSSe Band", t("sex_call", lang), t("peak_count", lang), "Status"]]
    for s in samples:
        frip = frips.get(s)
        tsse = tsses.get(s)
        sex = sexes.get(s, {}).get("sex", "-") if sexes.get(s) else "-"
        n_peaks = peaks.get(s, 0)
        band = tsse_band(tsse)
        ok = (frip is not None and frip >= FRIP_THRESH) and (band in ("acceptable", "ideal"))
        status = "✓ OK" if ok else "⚠"
        data.append([
            s,
            f"{frip*100:.1f}%" if frip is not None else "-",
            f"{tsse:.2f}" if tsse is not None else "-",
            band,
            sex,
            str(n_peaks),
            status,
        ])
    _table(slide, MARGIN_L, CONTENT_TOP, CONTENT_W, 0.28 * len(data), data)
    bullets = [
        f"FRiP 阈值 ≥{FRIP_THRESH*100}%, TSSe 阈值 ≥{TSSE_CONCERNING} (ENCODE mm10 Refseq)" if lang == "zh" else f"Thresholds: FRiP ≥{FRIP_THRESH*100}%, TSSe ≥{TSSE_CONCERNING} (ENCODE mm10 Refseq)",
        "✓ = 所有指标合格，⚠ = 存在 QC 异常" if lang == "zh" else "✓ = all pass, ⚠ = QC issues detected",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_conclusion_slide(prs, samples, frips, tsses, peaks, lang):
    """Conclusion slide with dark background, key findings, and QC cards."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = C_NAVY
    _textbox(slide, 0.8, 0.4, 4.0, 0.5, "总结与结论" if lang == "zh" else "Conclusions",
             font_size=28, bold=True, color=C_WHITE)
    bullets = []
    total_peaks = sum(peaks.get(s, 0) for s in samples)
    frip_vals = [frips[s] for s in samples if frips.get(s) is not None]
    tsse_vals = [tsses[s] for s in samples if tsses.get(s) is not None]
    avg_frip = np.mean(frip_vals) if frip_vals else 0
    avg_tsse = np.mean(tsse_vals) if tsse_vals else 0
    all_ok = all(
        (frips.get(s) is not None and frips.get(s) >= FRIP_THRESH) and
        (tsse_band(tsses.get(s)) in ("acceptable", "ideal"))
        for s in samples
    )
    if lang == "zh":
        bullets.append(f"共鉴定 {total_peaks:,} 个 peaks（{len(samples)} 个样本）")
        bullets.append(f"平均 FRiP {avg_frip*100:.1f}%，平均 TSSe {avg_tsse:.2f}")
        if all_ok:
            bullets.append("所有样本 QC 指标均合格 ✓")
        else:
            bad = [s for s in samples if not ((frips.get(s) is not None and frips.get(s) >= FRIP_THRESH) and (tsse_band(tsses.get(s)) in ("acceptable", "ideal")))]
            bullets.append(f"⚠ 以下样本 QC 异常: {', '.join(bad)}")
    else:
        bullets.append(f"Identified {total_peaks:,} peaks across {len(samples)} samples")
        bullets.append(f"Mean FRiP {avg_frip*100:.1f}%, mean TSSe {avg_tsse:.2f}")
        if all_ok:
            bullets.append("All samples pass QC thresholds ✓")
        else:
            bad = [s for s in samples if not ((frips.get(s) is not None and frips.get(s) >= FRIP_THRESH) and (tsse_band(tsses.get(s)) in ("acceptable", "ideal")))]
            bullets.append(f"⚠ QC issues in: {', '.join(bad)}")
    _bullets(slide, 0.9, 1.1, 8.2, 1.4, bullets, font_size=14, color=C_WHITE)

    cards = [
        ("样本数" if lang == "zh" else "Samples", str(len(samples))),
        ("总 Peaks" if lang == "zh" else "Total Peaks", f"{total_peaks:,}"),
        ("平均 FRiP" if lang == "zh" else "Mean FRiP", f"{avg_frip*100:.1f}%"),
    ]
    for i, (label, value) in enumerate(cards):
        x = 0.8 + i * 2.75
        card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(2.8), Inches(2.45), Inches(0.8))
        card.fill.solid(); card.fill.fore_color.rgb = RGBColor(0x25, 0x38, 0x5A)
        card.line.color.rgb = C_ACCENT
        tf = card.text_frame; tf.clear()
        p1 = tf.paragraphs[0]; p1.text = label
        p1.font.size = Pt(12); p1.font.color.rgb = RGBColor(0xC9, 0xD7, 0xE8); p1.alignment = PP_ALIGN.CENTER
        p2 = tf.add_paragraph(); p2.text = value
        p2.font.size = Pt(22); p2.font.bold = True; p2.font.color.rgb = C_WHITE; p2.alignment = PP_ALIGN.CENTER

    band = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.8), Inches(3.8), Inches(8.4), Inches(0.12))
    band.fill.solid(); band.fill.fore_color.rgb = C_ACCENT; band.line.fill.background()

    mini = [[t("sample", lang), t("frip_score", lang), "TSSe", "TSSe Band", t("peak_count", lang), "Status"]]
    for s in samples:
        frip = frips.get(s)
        tsse = tsses.get(s)
        band_v = tsse_band(tsse)
        ok = (frip is not None and frip >= FRIP_THRESH) and (band_v in ("acceptable", "ideal"))
        mini.append([s, f"{frip*100:.1f}%" if frip is not None else "-",
                     f"{tsse:.2f}" if tsse is not None else "-", band_v,
                     str(peaks.get(s, 0)), "✓" if ok else "⚠"])
    _table(slide, 0.8, 4.1, 8.4, 0.22 * len(mini), mini, font_size=10)


def write_results_excel(output_path, samples, frips, tsses, sexes, peaks,
                        frag_data, anns, genes, tss_stats, qc_summary):
    """Write all result tables to Excel workbook(s) without truncating rows.

    Sheets over Excel's row limit continue in ``<name>_p2`` ...; sheets spill
    into ``<output>_part2.xlsx`` ... when one workbook would exceed
    EXCEL_MAX_FILE_MB.
    """
    logger.info(f"inventory: collecting result tables for {output_path}")
    _jobs = []

    class _Buf:
        __slots__ = ("name", "source", "rows")

        def __init__(self, name, source=""):
            self.name = name
            self.source = source
            self.rows = []

        def append(self, row):
            self.rows.append(list(row))

    def _new(name, source=""):
        buf = _Buf(name, source)
        _jobs.append(buf)
        return buf

    def _auto_width(ws, max_w=40):
        pass

    def _write_dicts(ws, rows, keys=None):
        if not rows: return
        if keys is None: keys = list(rows[0].keys())
        ws.append(keys)
        for r in rows:
            ws.append([r.get(k, "") for k in keys])
        _auto_width(ws)

    ws = _new("Overview")
    for row in [["Category", "Item", "Value"],
                ["Analysis", "n_samples", str(len(samples))],
                ["Analysis", "samples", ", ".join(samples)]]:
        ws.append(row)
    _auto_width(ws)

    ws2 = _new("QC Summary")
    ws2.append(["Sample", "FRiP", "FRiP (%)", "TSSe", "TSSe Band", "Sex", "Peak Count", "Status"])
    for s in samples:
        frip = frips.get(s)
        tsse = tsses.get(s)
        sex = sexes.get(s, {}).get("sex", "") if sexes.get(s) else ""
        n_peaks = peaks.get(s, 0)
        band = tsse_band(tsse)
        ok = (frip is not None and frip >= FRIP_THRESH) and (band in ("acceptable", "ideal"))
        ws2.append([s, frip if frip is not None else "", round(frip*100, 2) if frip is not None else "",
                    tsse if tsse is not None else "", band, sex, n_peaks, "OK" if ok else "WARN"])
    _auto_width(ws2)

    ws3 = _new("FRiP")
    ws3.append(["Sample", "FRiP", "FRiP (%)"])
    for s in samples:
        frip = frips.get(s)
        ws3.append([s, frip if frip is not None else "", round(frip*100, 2) if frip is not None else ""])
    _auto_width(ws3)

    ws4 = _new("TSSe")
    ws4.append(["Sample", "TSSe", "TSSe Band"])
    for s in samples:
        tsse = tsses.get(s)
        ws4.append([s, tsse if tsse is not None else "", tsse_band(tsse)])
    _auto_width(ws4)

    ws5 = _new("Sexcheck")
    sex_keys = []
    for s in samples:
        if sexes.get(s):
            sex_keys = list(sexes[s].keys())
            break
    ws5.append(["Sample"] + sex_keys)
    for s in samples:
        row = sexes.get(s, {})
        ws5.append([s] + [row.get(k, "") for k in sex_keys])
    _auto_width(ws5)

    ws6 = _new("Fragment Size")
    ws6.append(["Sample", "Insertion Size (bp)", "Count"])
    for s, pairs in frag_data.items():
        for size, count in pairs:
            ws6.append([s, size, count])
    _auto_width(ws6)

    ws7 = _new("Peak Counts")
    ws7.append(["Sample", "Peak Count"])
    for s in samples:
        ws7.append([s, peaks.get(s, 0)])
    _auto_width(ws7)

    ws8 = _new("Annotation Region Distribution")
    ann_labels = ["promoter", "exon", "intron", "intergenic", "tts", "other"]
    ws8.append(["Sample"] + ann_labels + ["Total"])
    for s in samples:
        reg = anns.get(s, {})
        total = sum(reg.get(l, 0) for l in ann_labels)
        ws8.append([s] + [reg.get(l, 0) for l in ann_labels] + [total])
    _auto_width(ws8)

    ws9 = _new("Top Genes")
    ws9.append(["Sample", "Gene", "Position", "Score", "Distance to TSS"])
    for s in samples:
        for g in genes.get(s, []):
            ws9.append([s, g["gene"], g["position"], g["score"], g.get("distance_to_tss", "")])
    _auto_width(ws9)

    ws10 = _new("TSS Distance")
    ws10.append(["Sample", "Total", "≤1kb", "≤1kb (%)", "≤5kb", "≤5kb (%)", "≤10kb", "≤10kb (%)"])
    for s in samples:
        ts = tss_stats.get(s)
        if ts:
            ws10.append([s, ts["total"], ts["within_1kb"], round(ts["within_1kb_pct"], 2),
                         ts["within_5kb"], round(ts["within_5kb_pct"], 2),
                         ts["within_10kb"], round(ts["within_10kb_pct"], 2)])
    _auto_width(ws10)

    import openpyxl
    from openpyxl.utils import get_column_letter

    sheet_jobs = []
    for buf in _jobs:
        rows = buf.rows or [["(no data / 未运行)"]]
        chunks = split_lines(rows, sheet_row_capacity(0))
        if len(chunks) > 1:
            logger.warning(f"sheet {buf.name}: {len(rows)} rows exceed Excel sheet limit; "
                           f"split into {len(chunks)} continuation sheets")
        for idx, chunk in enumerate(chunks, 1):
            sheet_jobs.append({
                "name": continuation_sheet_name(sanitize_sheet_name(buf.name), idx),
                "rows": chunk, "source": buf.source,
                "est_mb": estimate_lines_size_mb(
                    ["\t".join(str(v) for v in r) for r in chunk])})
    parts = plan_workbook_parts(sheet_jobs)
    index_rows = [["sheet", "source", "workbook"]]
    for i, part in enumerate(parts, 1):
        used = set()
        wb_name = os.path.basename(part_path(output_path, i))
        for job in part:
            job["title"] = unique_sheet_name(job["name"], used)
            index_rows.append([job["title"], job["source"], wb_name])
    for i, part in enumerate(parts, 1):
        path = part_path(output_path, i)
        wb = openpyxl.Workbook()
        wb.remove(wb.active)
        for job in part:
            ws = wb.create_sheet(job["title"])
            for row in job["rows"]:
                ws.append(row)
            for c_idx, col_cells in enumerate(
                    ws.iter_cols(min_row=1, max_row=min(ws.max_row, 200)), 1):
                ml = max((len(str(c.value or "")) for c in col_cells), default=8)
                ws.column_dimensions[get_column_letter(c_idx)].width = min(ml + 2, 40)
        ws_idx = wb.create_sheet("SheetIndex")
        for row in index_rows:
            ws_idx.append(row)
        wb.save(path)
        logger.info(f"inventory: saved {path} ({len(part)} sheets, "
                    f"{os.path.getsize(path) / 1048576:.1f} MB)")


def apply_deck_fonts(prs, latin: str = "Times New Roman", ea: str = "宋体") -> None:
    """Set deck-wide run typefaces: latin text uses *latin*, CJK uses *ea*."""
    from pptx.oxml.ns import qn

    def _fix_tf(tf):
        for para in tf.paragraphs:
            for run in para.runs:
                rPr = run._r.get_or_add_rPr()
                latin_el = rPr.get_or_add_latin()
                latin_el.set("typeface", latin)
                ea_el = rPr.find(qn("a:ea"))
                if ea_el is None:
                    ea_el = latin_el.makeelement(qn("a:ea"), {})
                    latin_el.addnext(ea_el)
                ea_el.set("typeface", ea)

    for slide in prs.slides:
        for shape in slide.shapes:
            if shape.has_text_frame:
                _fix_tf(shape.text_frame)
            if getattr(shape, "has_table", False):
                for row in shape.table.rows:
                    for cell in row.cells:
                        _fix_tf(cell.text_frame)


def main():
    ap = argparse.ArgumentParser(description="Generate ATAC-seq QC PPT report")
    ap.add_argument("--samples", action="append", default=[], help="Sample names (repeatable)")
    ap.add_argument("--qc-dir", required=True)
    ap.add_argument("--tssenrich-dir", required=True)
    ap.add_argument("--fragment-dir", required=True)
    ap.add_argument("--sexcheck-dir", required=True)
    ap.add_argument("--qc-summary-dir", required=True)
    ap.add_argument("--peaks-dir", required=True)
    ap.add_argument("--annotation-dir", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--excel-output", default="")
    ap.add_argument("--img-dir", default="")
    ap.add_argument("--dpi", type=int, default=300,
                    help="Figure resolution in dpi (default: 300)")
    ap.add_argument("-f", "--format", action="append", dest="formats", metavar="FMT",
                    help="Image format (png/pdf/svg/...). Repeatable. "
                         "Default: png.")
    ap.add_argument("--title", default="")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--pipeline", default="")
    ap.add_argument("--genome", default="")
    ap.add_argument("--date", default="")
    ap.add_argument("--top-n", type=int, default=5)
    ap.add_argument("--lang", choices=["zh", "en"], default="zh")
    ap.add_argument("--log", default="", help="Optional log file path")
    args = ap.parse_args()
    global logger
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
        logger = setup_logger(LOGGER_NAME, logging.INFO, log_file=args.log, stream=sys.stdout)
    t0 = time.time()

    image_formats = args.formats if args.formats else ["png"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}")

    lang = args.lang
    samples = discover_samples(args.peaks_dir, args.qc_dir, args.samples)

    if not args.title: args.title = t("report_title", lang)
    if not args.subtitle: args.subtitle = " & ".join(samples) + (f" — {args.genome}" if args.genome else "")

    frips = {s: load_frip(args.qc_dir, s) for s in samples}
    tsses = load_tssenrichment(args.tssenrich_dir)
    sexes = load_sexcheck(args.sexcheck_dir)
    qc_summary = load_qc_summary(args.qc_summary_dir)
    peaks = {s: load_peak_count(args.peaks_dir, s) for s in samples}
    frag_data = load_fragment_size(args.fragment_dir)
    anns = {}
    for s in samples:
        reg, _ = load_annotation(args.annotation_dir, s)
        if reg: anns[s] = reg
    genes = {s: load_top_genes(args.annotation_dir, s, args.top_n) for s in samples}
    tss_stats = {s: ts for s in samples if (ts := load_tss_distances(args.annotation_dir, s))}

    global FIG_DIR
    FIG_DIR = args.img_dir or tempfile.mkdtemp(prefix="report_figs_")
    os.makedirs(FIG_DIR, exist_ok=True)

    frag_img = get_fragment_figure(args.fragment_dir)
    if not frag_img:
        frag_img = plot_fragment_size(frag_data, image_formats, dpi=args.dpi)
    ann_img = plot_annotation(anns, lang, image_formats, dpi=args.dpi) if anns else None

    with open(os.path.join(FIG_DIR, "manifest.tsv"), "w") as fh:
        for name, fname in FIG_MANIFEST:
            fh.write(f"{name}\t{fname}\n")

    logger.info(f"{LOGGER_NAME}: start output={args.output} samples={args.samples}")
    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W); prs.slide_height = Inches(SLIDE_H)
    build_title_slide(prs, args.title, args.subtitle, args.date, args.pipeline, lang)
    build_qc_summary_slide(prs, samples, frips, tsses, sexes, peaks, lang)
    if frag_img:
        build_fragment_slide(prs, frag_img, frag_data, lang)
    if ann_img:
        build_annotation_slide(prs, ann_img, anns, lang)
    build_summary_slide(prs, samples, frips, tsses, sexes, peaks, lang)
    build_conclusion_slide(prs, samples, frips, tsses, peaks, lang)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    apply_deck_fonts(prs)
    prs.save(args.output)
    logger.info(f"saved report {args.output} ({len(prs.slides)} slides)")

    excel_path = args.excel_output or os.path.splitext(args.output)[0] + ".xlsx"
    os.makedirs(os.path.dirname(os.path.abspath(excel_path)), exist_ok=True)
    write_results_excel(excel_path, samples, frips, tsses, sexes, peaks,
                        frag_data, anns, genes, tss_stats, qc_summary)

    for img in _TEMP_EMBEDS:
        if img and os.path.exists(img): os.unlink(img)
    if not args.img_dir:
        shutil.rmtree(FIG_DIR, ignore_errors=True)
    logger.info(f"ATACseq_report done in {{time.time() - t0:.1f}}s")


if __name__ == "__main__":
    main()