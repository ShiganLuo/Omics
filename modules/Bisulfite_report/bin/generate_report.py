#!/usr/bin/env python3
"""
Bisulfite-seq Report Generator

Generates:
  1. PPT report with methylation/coverage QC, per-contrast DMR counts, and an
     explicit CHH conversion-proxy note (with its limitation).
  2. Excel workbook with ALL result data from every module.

Usage:
    python generate_report.py \
        --samples s1 --samples s2 \
        --methyl-qc-dir QC/methyl_qc --sexcheck-dir QC/sexcheck \
        --qc-summary-dir QC/qc_summary --dmr-dir results/dmr \
        --methylation-call-dir results/methylation_call \
        --output Bisulfite_report.pptx --excel-output Bisulfite_report.xlsx
"""
import argparse
import csv
import os
import shutil
import sys
import time
import tempfile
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


LOGGER_NAME = "Bisulfite_report"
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

CHH_REF_PCT = 2.0

I18N = {
    "zh": {
        "report_title": "Bisulfite-seq 甲基化分析报告",
        "pipeline_label": "分析流程", "date_label": "报告日期",
        "workflow_title": "分析流程概览",
        "methyl_qc_title": "甲基化与覆盖度 QC",
        "dmr_title": "差异甲基化区域 (DMR)",
        "conversion_proxy_title": "转化效率代理指标 (CHH)",
        "summary_title": "总结与 QC 评估",
        "sample": "样本", "contrast": "对比",
        "conclusions": "结论", "recommendations": "建议",
    },
    "en": {
        "report_title": "Bisulfite-seq Methylation Report",
        "pipeline_label": "Pipeline", "date_label": "Date",
        "workflow_title": "Workflow Overview",
        "methyl_qc_title": "Methylation & Coverage QC",
        "dmr_title": "Differentially Methylated Regions (DMR)",
        "conversion_proxy_title": "Conversion Proxy (CHH)",
        "summary_title": "Summary & QC Assessment",
        "sample": "Sample", "contrast": "Contrast",
        "conclusions": "Conclusions", "recommendations": "Recommendations",
    },
}

def t(key, lang="zh"):
    return I18N.get(lang, I18N["zh"]).get(key, key)


def _to_float(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return None


def _fmt(v, nd=2):
    f = _to_float(v)
    return f"{f:.{nd}f}" if f is not None else "-"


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
    if path and os.path.isfile(path):
        slide.shapes.add_picture(path, Inches(left), Inches(top), Inches(max_w), Inches(max_h))


def _read_tsv(path):
    """Read a TSV into a list of dicts; None when the file is absent."""
    if not os.path.isfile(path):
        return None
    rows = []
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


_PADJ_COLS = ("padj", "qvalue", "fdr", "p_adj", "adj.p.val", "q_value", "qval")


def _count_sig(rows, padj_cut):
    """Count significant rows using the first recognized padj column."""
    if not rows:
        return 0
    padj_col = None
    for col in rows[0].keys():
        if col.lower() in _PADJ_COLS:
            padj_col = col
            break
    if padj_col is None:
        return len(rows)
    n = 0
    for r in rows:
        try:
            if float(r[padj_col]) < padj_cut:
                n += 1
        except (ValueError, TypeError):
            pass
    return n


def load_methyl_qc(methyl_qc_dir):
    """Parse methyl_qc.tsv into a list of per-sample metric dicts."""
    return _read_tsv(os.path.join(methyl_qc_dir, "methyl_qc.tsv")) or []


def load_sexcheck(sexcheck_dir):
    """Parse sexcheck.tsv into a list of per-sample sex-call dicts."""
    return _read_tsv(os.path.join(sexcheck_dir, "sexcheck.tsv")) or []


def load_qc_summary(qc_summary_dir):
    """Parse qc_summary.tsv (wide, sample_id index) into a list of dicts."""
    return _read_tsv(os.path.join(qc_summary_dir, "qc_summary.tsv")) or []


def load_dmr_contrasts(dmr_dir, padj_cut=0.05):
    """Iterate contrast subdirs under dmr_dir; read dmc.tsv + dmr.tsv."""
    contrasts = {}
    if not os.path.isdir(dmr_dir):
        return contrasts
    for name in sorted(os.listdir(dmr_dir)):
        cdir = os.path.join(dmr_dir, name)
        if not os.path.isdir(cdir):
            continue
        dmc = _read_tsv(os.path.join(cdir, "dmc.tsv"))
        dmr = _read_tsv(os.path.join(cdir, "dmr.tsv"))
        if dmc is None and dmr is None:
            continue
        contrasts[name] = {
            "dmc": dmc or [],
            "dmr": dmr or [],
            "n_dmc_sig": _count_sig(dmc or [], padj_cut),
            "n_dmr_sig": _count_sig(dmr or [], padj_cut),
        }
    return contrasts


def _parse_cytosine_summary(path):
    """Parse a Bismark cytosine_context_summary.txt into context counts."""
    contexts = {}
    try:
        with open(path) as f:
            for ln in f:
                ln = ln.strip()
                if not ln or ln.startswith("#"):
                    continue
                parts = ln.split("\t")
                if len(parts) < 5:
                    continue
                ctx = parts[1].strip()
                try:
                    meth = int(parts[3])
                    unmeth = int(parts[4])
                except ValueError:
                    continue
                if ctx not in contexts:
                    contexts[ctx] = {"meth": 0, "unmeth": 0}
                contexts[ctx]["meth"] += meth
                contexts[ctx]["unmeth"] += unmeth
    except Exception:
        return None
    if not contexts:
        return None
    out = {}
    for ctx, c in contexts.items():
        total = c["meth"] + c["unmeth"]
        out[ctx] = {
            "meth": c["meth"], "unmeth": c["unmeth"],
            "rate": c["meth"] / total if total > 0 else None,
        }
    return out


def load_methylation_call_reports(methylation_call_dir):
    """Glob per-sample bismark cytosine_context_summary.txt reports."""
    reports = {}
    if not os.path.isdir(methylation_call_dir):
        return reports
    for root, dirs, files in os.walk(methylation_call_dir):
        for f in files:
            if f.endswith(".cytosine_context_summary.txt"):
                sample = os.path.basename(root)
                parsed = _parse_cytosine_summary(os.path.join(root, f))
                if parsed:
                    reports[sample] = parsed
    return reports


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


def plot_methyl_qc(metrics, image_formats=None, dpi=DPI):
    """Per-sample mean methylation + coverage (>=10x CpG fraction)."""
    if not metrics:
        return None
    samples = [m.get("sample_id", "") for m in metrics]
    mean_meth = [_to_float(m.get("mean_methylation")) for m in metrics]
    pct_ge10 = [_to_float(m.get("pct_cpgs_ge10x")) for m in metrics]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
    ax1.bar(samples, [v or 0 for v in mean_meth], color="#0094D8", width=0.5)
    ax1.set_title("Mean CpG Methylation (%)")
    ax1.set_ylabel("Methylation (%)")
    ax1.tick_params(axis='x', rotation=30)
    for i, v in enumerate(mean_meth):
        if v is not None:
            ax1.text(i, v + 1, f"{v:.1f}", ha="center", fontsize=8)
    ax2.bar(samples, [v or 0 for v in pct_ge10], color="#00A878", width=0.5)
    ax2.set_title("CpGs at >=10x Coverage (%)")
    ax2.set_ylabel("CpGs >=10x (%)")
    ax2.tick_params(axis='x', rotation=30)
    for i, v in enumerate(pct_ge10):
        if v is not None:
            ax2.text(i, v + 1, f"{v:.1f}", ha="center", fontsize=8)
    plt.tight_layout()
    return save_fig(fig, "methyl_qc", image_formats, dpi=dpi)


def plot_dmr_counts(contrasts, image_formats=None, dpi=DPI):
    """Per-contrast significant DMR / DMC counts."""
    if not contrasts:
        return None
    names = list(contrasts.keys())
    n_dmr = [contrasts[c]["n_dmr_sig"] for c in names]
    n_dmc = [contrasts[c]["n_dmc_sig"] for c in names]
    fig, ax = plt.subplots(figsize=(8, 4))
    x = np.arange(len(names))
    width = 0.35
    ax.bar(x - width / 2, n_dmr, width, label="DMR (sig)", color="#0094D8")
    ax.bar(x + width / 2, n_dmc, width, label="DMC (sig)", color="#F09A36")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=30, ha="right")
    ax.set_ylabel("Significant Count")
    ax.set_title("Differentially Methylated Regions / Cytosines")
    ax.legend(fontsize=8)
    plt.tight_layout()
    return save_fig(fig, "dmr_counts", image_formats, dpi=dpi)


def plot_chh_proxy(metrics, image_formats=None, dpi=DPI):
    """CHH methylation rate per sample (bisulfite conversion proxy)."""
    if not metrics:
        return None
    samples = [m.get("sample_id", "") for m in metrics]
    chh = [_to_float(m.get("chh_methylation_rate")) for m in metrics]
    fig, ax = plt.subplots(figsize=(8, 4))
    vals = [v or 0 for v in chh]
    colors = ["#D64545" if (v is not None and v > CHH_REF_PCT) else "#00A878" for v in chh]
    ax.bar(samples, vals, color=colors, width=0.5)
    ax.set_title("CHH Methylation Rate (Conversion Proxy)")
    ax.set_ylabel("CHH Methylation (%)")
    ax.tick_params(axis='x', rotation=30)
    ax.axhline(CHH_REF_PCT, color="red", linestyle="--", alpha=0.5,
               label=f"{CHH_REF_PCT}% reference")
    for i, v in enumerate(chh):
        if v is not None:
            ax.text(i, v + 0.1, f"{v:.2f}", ha="center", fontsize=8)
    ax.legend(fontsize=8)
    plt.tight_layout()
    return save_fig(fig, "chh_proxy", image_formats, dpi=dpi)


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


def build_workflow_slide(prs, samples, lang):
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("workflow_title", lang))
    steps = [("FastQC", "QC"), ("TrimGalore", "Trim"), ("bwa-meth", "Align"),
             ("MarkDup", "Dedup"), ("MethylDackel", "Methyl"), ("MethylQC", "QC"),
             ("DMR", "Diff"), ("Report", "Summary")]
    n = len(steps); box_w = 0.95; box_h = 0.7; gap = 0.15
    total_w = n * box_w + (n - 1) * gap; x0 = MARGIN_L + (CONTENT_W - total_w) / 2
    for i, (name, desc) in enumerate(steps):
        x = x0 + i * (box_w + gap)
        shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(1.1), Inches(box_w), Inches(box_h))
        shape.fill.solid(); shape.fill.fore_color.rgb = C_NAVY; shape.line.color.rgb = C_ACCENT
        tf = shape.text_frame; tf.word_wrap = True
        p = tf.paragraphs[0]; p.text = f"{i+1}. {name}"; p.font.size = Pt(9); p.font.bold = True
        p.font.color.rgb = C_WHITE; p.alignment = PP_ALIGN.CENTER
        p2 = tf.add_paragraph(); p2.text = desc; p2.font.size = Pt(7)
        p2.font.color.rgb = RGBColor(0xA0, 0xB8, 0xD0); p2.alignment = PP_ALIGN.CENTER
        if i < n - 1:
            arrow = slide.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(x + box_w), Inches(1.35), Inches(gap), Inches(0.2))
            arrow.fill.solid(); arrow.fill.fore_color.rgb = C_ACCENT; arrow.line.fill.background()
    data = [[t("sample", lang)]] + [[s] for s in samples]
    _table(slide, MARGIN_L, 2.2, CONTENT_W, 0.28 * len(data), data)
    bullets = [
        "Bisulfite-seq 标准流程：质控 → 去接头 → 比对 → 去重 → 甲基化提取 → 甲基化 QC → DMR → 报告" if lang == "zh" else "Standard Bisulfite-seq pipeline: QC → Trim → Align → Dedup → Methylation Extract → Methyl QC → DMR → Report",
        f"样本数: {len(samples)}" if lang == "zh" else f"Samples: {len(samples)}",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_methyl_qc_slide(prs, metrics, img_path, lang):
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("methyl_qc_title", lang))
    _add_img(slide, img_path, MARGIN_L, CONTENT_TOP, 6.0, 3.5)
    data = [[t("sample", lang), "Total CpGs", "Mean Meth%", "CpGs>=10x%", "CHH%"]]
    for m in metrics:
        data.append([m.get("sample_id", "-"), m.get("total_cpgs", "-"),
                     _fmt(m.get("mean_methylation")), _fmt(m.get("pct_cpgs_ge10x")),
                     _fmt(m.get("chh_methylation_rate"))])
    _table(slide, 6.5, CONTENT_TOP, 3.2, 0.22 * len(data), data, font_size=9)
    bullets = [
        "甲基化/覆盖度 QC 来自 methyl_qc.tsv（逐样本 CpG 总数、平均甲基化、覆盖度分位、≥10x CpG 占比、CHH 甲基化率）" if lang == "zh" else "Methylation/coverage QC from methyl_qc.tsv (per-sample total CpGs, mean methylation, coverage quartiles, >=10x CpG fraction, CHH methylation rate)",
        "≥10x CpG 占比低提示覆盖度不足，可能影响 DMR 检出" if lang == "zh" else "Low >=10x CpG fraction suggests insufficient coverage, may affect DMR detection",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_dmr_slide(prs, contrasts, img_path, lang):
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("dmr_title", lang))
    _add_img(slide, img_path, MARGIN_L, CONTENT_TOP, 6.0, 3.5)
    data = [[t("contrast", lang), "DMR (sig)", "DMC (sig)"]]
    for name, c in contrasts.items():
        data.append([name, str(c["n_dmr_sig"]), str(c["n_dmc_sig"])])
    _table(slide, 6.5, CONTENT_TOP, 3.2, 0.22 * len(data), data, font_size=10)
    bullets = [
        "DMR/DMC 计数仅统计显著行（padj < 阈值，默认 0.05）" if lang == "zh" else "DMR/DMC counts include significant rows only (padj < threshold, default 0.05)",
        "每个对比目录下 dmc.tsv + dmr.tsv 由 dmr 模块产出" if lang == "zh" else "Each contrast dir's dmc.tsv + dmr.tsv is produced by the dmr module",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_conversion_proxy_slide(prs, metrics, img_path, lang):
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("conversion_proxy_title", lang))
    _add_img(slide, img_path, MARGIN_L, CONTENT_TOP, 6.0, 3.5)
    note_zh = ("CHH 甲基化率作为亚硫酸氢盐转化效率的代理指标：CHH 甲基化率越低，"
               "提示转化越完全。局限：CHH 甲基化并非转化效率的直接测量——它同时反映"
               "不完全转化与真实的非 CpG 甲基化（在植物、胚胎干细胞、神经元等中"
               "CHH 甲基化是真实的生物学信号）。因此高 CHH 率可能来自转化不完全，"
               "也可能来自真实的非 CpG 甲基化，需结合 spike-in 对照或其他 QC 指标"
               "综合判断，不能单独作为转化效率的定量依据。")
    note_en = ("CHH methylation rate is used as a proxy for bisulfite conversion "
               "efficiency: lower CHH rate suggests more complete conversion. "
               "Limitation: CHH methylation is not a direct measure of conversion "
               "efficiency — it reflects both incomplete conversion and genuine "
               "non-CpG methylation (biologically real in plants, embryonic stem "
               "cells, neurons, etc.). A high CHH rate can indicate either poor "
               "conversion or true non-CpG methylation; interpret alongside "
               "spike-in controls or other QC metrics, not as a standalone "
               "conversion-efficiency measurement.")
    note = note_zh if lang == "zh" else note_en
    _textbox(slide, 6.5, CONTENT_TOP, 3.2, 3.5, note, font_size=9, color=C_TEXT)


def build_summary_slide(prs, metrics, contrasts, lang):
    slide = prs.slides.add_slide(prs.slide_layouts[6]); _bg(slide); _header(slide, t("summary_title", lang))
    data = [[t("sample", lang), "Mean Meth%", "CpGs>=10x%", "CHH%", "Status"]]
    for m in metrics:
        mean_meth = _to_float(m.get("mean_methylation"))
        pct_ge10 = _to_float(m.get("pct_cpgs_ge10x"))
        chh = _to_float(m.get("chh_methylation_rate"))
        ok = (mean_meth is not None and pct_ge10 is not None and pct_ge10 >= 50)
        status = "✓ OK" if ok else "⚠"
        data.append([m.get("sample_id", "-"), _fmt(mean_meth), _fmt(pct_ge10), _fmt(chh), status])
    _table(slide, MARGIN_L, CONTENT_TOP, CONTENT_W, 0.28 * len(data), data)
    bullets = [
        "CpGs>=10x% 阈值 ≥50% 为合格；CHH% 仅作转化效率代理参考，非硬阈值" if lang == "zh" else "CpGs>=10x% threshold >=50% is acceptable; CHH% is a conversion-proxy reference only, not a hard threshold",
        "✓ = 覆盖度合格，⚠ = 覆盖度不足或数据缺失" if lang == "zh" else "✓ = coverage acceptable, ⚠ = insufficient coverage or missing data",
    ]
    _bullets(slide, MARGIN_L, 4.3, CONTENT_W, 0.8, bullets, font_size=11, color=C_MUTED)


def build_conclusion_slide(prs, metrics, contrasts, lang):
    """Conclusion slide with dark background, key findings, and QC cards."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = C_NAVY

    _textbox(slide, 0.8, 0.4, 4.0, 0.5, "总结与结论" if lang == "zh" else "Conclusions",
             font_size=28, bold=True, color=C_WHITE)
    bullets = []
    n_samples = len(metrics)
    n_contrasts = len(contrasts)
    total_dmr = sum(c["n_dmr_sig"] for c in contrasts.values())
    avg_meth = np.mean([_to_float(m.get("mean_methylation")) or 0 for m in metrics]) if metrics else 0
    if lang == "zh":
        bullets.append(f"共 {n_samples} 个样本，{n_contrasts} 个对比")
        bullets.append(f"显著 DMR 总数 {total_dmr:,}，平均 CpG 甲基化 {avg_meth:.1f}%")
        bullets.append("CHH 甲基化率作为转化效率代理，需结合 spike-in 对照综合判断")
    else:
        bullets.append(f"{n_samples} samples, {n_contrasts} contrasts")
        bullets.append(f"Total significant DMRs {total_dmr:,}, mean CpG methylation {avg_meth:.1f}%")
        bullets.append("CHH methylation rate is a conversion proxy; interpret with spike-in controls")
    _bullets(slide, 0.9, 1.1, 8.2, 1.4, bullets, font_size=14, color=C_WHITE)

    cards = [
        ("样本数" if lang == "zh" else "Samples", str(n_samples)),
        ("对比数" if lang == "zh" else "Contrasts", str(n_contrasts)),
        ("显著 DMR" if lang == "zh" else "Sig DMRs", f"{total_dmr:,}"),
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

    mini = [[t("sample", lang), "Mean Meth%", "CpGs>=10x%", "CHH%", "Status"]]
    for m in metrics:
        mean_meth = _to_float(m.get("mean_methylation"))
        pct_ge10 = _to_float(m.get("pct_cpgs_ge10x"))
        chh = _to_float(m.get("chh_methylation_rate"))
        ok = (mean_meth is not None and pct_ge10 is not None and pct_ge10 >= 50)
        mini.append([m.get("sample_id", "-"), _fmt(mean_meth), _fmt(pct_ge10), _fmt(chh),
                     "✓" if ok else "⚠"])
    _table(slide, 0.8, 4.1, 8.4, 0.22 * len(mini), mini, font_size=10)


def write_results_excel(output_path, metrics, sexcheck, qc_summary, contrasts,
                        meth_reports, samples):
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
                ["Analysis", "n_samples", str(len(metrics))],
                ["Analysis", "n_contrasts", str(len(contrasts))],
                ["Analysis", "samples", ", ".join(samples)]]:
        ws.append(row)
    _auto_width(ws)

    ws2 = _new("Methylation QC")
    _write_dicts(ws2, metrics, ["sample_id", "total_cpgs", "mean_methylation",
                                "cov_q25", "cov_q50", "cov_q75",
                                "pct_cpgs_ge10x", "chh_methylation_rate"])

    ws3 = _new("Sexcheck")
    _write_dicts(ws3, sexcheck)

    ws4 = _new("QC Summary")
    _write_dicts(ws4, qc_summary)

    ws5 = _new("DMR Summary")
    ws5.append(["Contrast", "DMR (sig)", "DMC (sig)", "DMR total", "DMC total"])
    for name, c in contrasts.items():
        ws5.append([name, c["n_dmr_sig"], c["n_dmc_sig"], len(c["dmr"]), len(c["dmc"])])
    _auto_width(ws5)

    ws6 = _new("DMR Details")
    ws6.append(["Contrast", "Type", "Row"])
    for name, c in contrasts.items():
        for r in c["dmr"]:
            ws6.append([name, "DMR", " | ".join(f"{k}={v}" for k, v in r.items())])
        for r in c["dmc"]:
            ws6.append([name, "DMC", " | ".join(f"{k}={v}" for k, v in r.items())])
    _auto_width(ws6)

    ws7 = _new("Methylation Call")
    ws7.append(["Sample", "Context", "Methylated", "Unmethylated", "Rate"])
    for sample, ctxs in meth_reports.items():
        for ctx, c in ctxs.items():
            ws7.append([sample, ctx, c["meth"], c["unmeth"], c["rate"]])
    _auto_width(ws7)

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
    ap = argparse.ArgumentParser(description="Generate Bisulfite-seq PPT report")
    ap.add_argument("--samples", action="append", default=[], help="Sample names (repeatable)")
    ap.add_argument("--methyl-qc-dir", required=True)
    ap.add_argument("--sexcheck-dir", required=True)
    ap.add_argument("--qc-summary-dir", required=True)
    ap.add_argument("--dmr-dir", required=True)
    ap.add_argument("--methylation-call-dir", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--excel-output", default="")
    ap.add_argument("--img-dir", default="")
    ap.add_argument("--dpi", type=int, default=300,
                    help="Figure resolution in dpi (default: 300)")
    ap.add_argument("-f", "--format", action="append", dest="formats", metavar="FMT",
                    help="Image format (png/pdf/svg/...). Repeatable. Default: png.")
    ap.add_argument("--title", default="")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--pipeline", default="")
    ap.add_argument("--genome", default="")
    ap.add_argument("--date", default="")
    ap.add_argument("--top-n", type=int, default=5)
    ap.add_argument("--padj-cut", type=float, default=0.05)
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
    if not args.title: args.title = t("report_title", lang)
    if not args.subtitle: args.subtitle = " & ".join(args.samples) + (f" — {args.genome}" if args.genome else "")

    metrics = load_methyl_qc(args.methyl_qc_dir)
    sexcheck = load_sexcheck(args.sexcheck_dir)
    qc_summary = load_qc_summary(args.qc_summary_dir)
    contrasts = load_dmr_contrasts(args.dmr_dir, args.padj_cut)
    meth_reports = load_methylation_call_reports(args.methylation_call_dir)

    global FIG_DIR
    FIG_DIR = args.img_dir or tempfile.mkdtemp(prefix="report_figs_")
    os.makedirs(FIG_DIR, exist_ok=True)
    methyl_img = plot_methyl_qc(metrics, image_formats, dpi=args.dpi)
    dmr_img = plot_dmr_counts(contrasts, image_formats, dpi=args.dpi)
    chh_img = plot_chh_proxy(metrics, image_formats, dpi=args.dpi)

    with open(os.path.join(FIG_DIR, "manifest.tsv"), "w") as fh:
        for name, fname in FIG_MANIFEST:
            fh.write(f"{name}\t{fname}\n")

    logger.info(f"{LOGGER_NAME}: start output={args.output} samples={args.samples}")
    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W); prs.slide_height = Inches(SLIDE_H)
    build_title_slide(prs, args.title, args.subtitle, args.date, args.pipeline, lang)
    build_workflow_slide(prs, args.samples, lang)
    if methyl_img: build_methyl_qc_slide(prs, metrics, methyl_img, lang)
    if dmr_img: build_dmr_slide(prs, contrasts, dmr_img, lang)
    if chh_img: build_conversion_proxy_slide(prs, metrics, chh_img, lang)
    build_summary_slide(prs, metrics, contrasts, lang)
    build_conclusion_slide(prs, metrics, contrasts, lang)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    apply_deck_fonts(prs)
    prs.save(args.output)
    logger.info(f"saved report {args.output} ({len(prs.slides)} slides)")
    excel_path = args.excel_output or os.path.splitext(args.output)[0] + ".xlsx"
    os.makedirs(os.path.dirname(os.path.abspath(excel_path)), exist_ok=True)
    write_results_excel(excel_path, metrics, sexcheck, qc_summary, contrasts,
                        meth_reports, args.samples)

    for img in _TEMP_EMBEDS:
        if img and os.path.exists(img): os.unlink(img)
    if not args.img_dir:
        shutil.rmtree(FIG_DIR, ignore_errors=True)
    logger.info(f"Bisulfite_report done in {{time.time() - t0:.1f}}s")


if __name__ == "__main__":
    main()