#!/usr/bin/env python3
import argparse
import math
import os
import shutil
import sys
import tempfile
import time
from collections import OrderedDict
from pathlib import Path
from typing import Dict, List, Optional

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

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt
from PIL import Image as PILImage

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


LOGGER_NAME = "RNAseq_report"
logger = setup_logger(LOGGER_NAME, logging.INFO, stream=sys.stdout)

EXCEL_MAX_ROWS = 1_048_576
EXCEL_MAX_FILE_MB = 200


def estimate_df_size_mb(df: pd.DataFrame, sample_size: int = 10000) -> float:
    """Estimate the xlsx size (MB) a DataFrame expands to."""
    n = len(df)
    m = len(df.columns)
    if n == 0:
        return 0.0
    if n > sample_size:
        sample = df.sample(sample_size, random_state=0)
        scale = n / sample_size
    else:
        sample = df
        scale = 1.0
    total_bytes = 0.0
    for col in sample.columns:
        s = sample[col]
        if pd.api.types.is_numeric_dtype(s):
            total_bytes += len(s) * 8
        elif pd.api.types.is_bool_dtype(s):
            total_bytes += len(s) * 5
        elif pd.api.types.is_datetime64_any_dtype(s):
            total_bytes += len(s) * 19
        else:
            s = s.dropna()
            if len(s) == 0:
                continue
            avg_len = s.map(lambda x: len(str(x))).mean()
            unique_ratio = s.nunique() / len(s)
            total_bytes += len(s) * unique_ratio * (avg_len + 10) + len(s) * 6
    total_bytes *= scale
    total_bytes += n * m * 6
    total_bytes *= 0.3
    return total_bytes / 1024**2


def estimate_lines_size_mb(lines) -> float:
    """Estimate the xlsx size (MB) a one-column list of strings expands to."""
    return sum(len(str(line)) for line in lines) * 1.5 / 1024**2


def sheet_row_capacity(header_rows: int = 1) -> int:
    """Max data rows per sheet given rows already used by banner/header rows."""
    return EXCEL_MAX_ROWS - header_rows


def split_df_rows(df: pd.DataFrame, capacity: int) -> List[pd.DataFrame]:
    """Split a DataFrame into consecutive chunks of at most *capacity* rows."""
    if len(df) <= capacity:
        return [df]
    return [df.iloc[i:i + capacity] for i in range(0, len(df), capacity)]


def split_lines(lines, capacity: int) -> List[list]:
    """Split a list of lines into consecutive chunks of at most *capacity*."""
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
    ext = os.path.splitext(path)[1].lstrip(".").lower()
    return (bool(path) and os.path.isfile(path) and ext in _RASTER_EXTS)

SLIDE_W = 10.0
SLIDE_H = 5.625
HEADER_H = 0.65
MARGIN_L = 0.45
MARGIN_R = 0.45
CONTENT_W = SLIDE_W - MARGIN_L - MARGIN_R
CONTENT_TOP = HEADER_H + 0.18
CONTENT_H = SLIDE_H - CONTENT_TOP - 0.22
DPI = 300

C_NAVY = RGBColor(0x18, 0x25, 0x43)
C_ACCENT = RGBColor(0x00, 0x94, 0xD8)
C_GREEN = RGBColor(0x00, 0xA8, 0x78)
C_RED = RGBColor(0xD6, 0x45, 0x45)
C_ORANGE = RGBColor(0xF0, 0x9A, 0x36)
C_TEXT = RGBColor(0x33, 0x33, 0x33)
C_MUTED = RGBColor(0x74, 0x74, 0x74)
C_BG = RGBColor(0xFF, 0xFF, 0xFF)
C_WHITE = RGBColor(0xFF, 0xFF, 0xFF)

I18N = {
    "zh": {
        "title": "RNA-seq 分析报告",
        "date": "报告日期",
        "pipeline": "分析流程",
        "workflow": "流程概览",
        "sample_overview": "样本与转录本概览",
        "qc_summary": "QC 概览",
        "qc_reads": "原始读段数",
        "qc_written": "读段保留比例",
        "qc_quality": "质量修剪比例",
        "sex": "性别",
        "xist_rpkm": "Xist RPKM",
        "y_rpkm": "Y 基因 RPKM",
        "te_summary": "TE 嵌合转录本概览",
        "te_detail": "TE 类型分布",
        "de_summary": "差异表达概览",
        "de_detail": "差异表达图谱",
        "fusion_summary": "融合转录本概览",
        "conclusion": "结果总结",
        "sample": "样本",
        "group": "分组",
        "layout": "建库",
        "total_tx": "总转录本",
        "chimeric_tx": "TE嵌合转录本",
        "chim_ratio": "嵌合占比",
        "contrast": "比较",
        "gene": "Gene",
        "te": "TE",
        "gene_te": "Gene+TE",
        "up": "上调",
        "down": "下调",
        "significant": "显著",
        "notes": "要点",
        "fusion_total": "总融合数",
        "fusion_high": "高可信",
        "fusion_support": "最大支持",
        "shared_recurrent": "高频复现融合",
        "support": "支持度",
        "n_samples": "样本数",
        "function_summary": "功能富集概览",
        "function_go_kegg": "GO/KEGG 富集",
        "function_gsea": "GSEA 富集",
        "go": "GO",
        "kegg": "KEGG",
        "up_genes": "上调基因",
        "down_genes": "下调基因",
        "pathway": "通路",
        "nes": "NES",
        "padj": "padj",
        "count": "基因数",
        "gsva": "GSVA 通路活性评分",
    },
    "en": {
        "title": "RNA-seq Analysis Report",
        "date": "Date",
        "pipeline": "Pipeline",
        "workflow": "Workflow Overview",
        "sample_overview": "Sample and Transcript Overview",
        "qc_summary": "QC Overview",
        "qc_reads": "Reads In",
        "qc_written": "Reads Written %",
        "qc_quality": "Quality Trimmed %",
        "sex": "Sex",
        "xist_rpkm": "Xist RPKM",
        "y_rpkm": "Y Genes RPKM",
        "te_summary": "TE-Chimeric Transcript Overview",
        "te_detail": "TE Type Distribution",
        "de_summary": "Differential Expression Overview",
        "de_detail": "Differential Expression Plots",
        "fusion_summary": "Fusion Transcript Overview",
        "conclusion": "Conclusions",
        "sample": "Sample",
        "group": "Group",
        "layout": "Layout",
        "total_tx": "Total Transcripts",
        "chimeric_tx": "TE-Chimeric",
        "chim_ratio": "Chimeric Ratio",
        "contrast": "Contrast",
        "gene": "Gene",
        "te": "TE",
        "gene_te": "Gene+TE",
        "up": "Up",
        "down": "Down",
        "significant": "Significant",
        "notes": "Highlights",
        "fusion_total": "Total Fusions",
        "fusion_high": "High Confidence",
        "fusion_support": "Max Support",
        "shared_recurrent": "Recurrent Fusions",
        "support": "Support",
        "n_samples": "Samples",
        "function_summary": "Functional Enrichment Overview",
        "function_go_kegg": "GO/KEGG Enrichment",
        "function_gsea": "GSEA Enrichment",
        "go": "GO",
        "kegg": "KEGG",
        "up_genes": "Up Genes",
        "down_genes": "Down Genes",
        "pathway": "Pathway",
        "nes": "NES",
        "padj": "padj",
        "count": "Count",
        "gsva": "GSVA Pathway Activity",
    },
}


def t(key: str, lang: str) -> str:
    return I18N.get(lang, I18N["zh"]).get(key, key)


class TempImageStore:
    """Figure save layer for the report (report-module spec).

    ``image_formats``: save formats. Default ``["png"]``. Every figure is
    written as a standalone deliverable ``<img_dir>/<stem>.<fmt>`` for each
    requested format; the returned path stays a raster copy for PPTX
    embedding (the png variant when produced, else a temp png).
    """

    def __init__(self, img_dir: str = "",
                 image_formats: Optional[List[PlotFormat]] = None,
                 dpi: int = DPI):
        self.img_dir = img_dir
        self.dpi = dpi
        if image_formats is None:
            image_formats = ["png"]
        bad = [f for f in image_formats if f not in VALID_FORMATS]
        if bad:
            raise ValueError(
                f"Unsupported image format(s): {', '.join(bad)}; "
                f"valid: {', '.join(VALID_FORMATS)}")
        self.image_formats = image_formats
        self.paths = []
        self.manifest = []
        if self.img_dir:
            os.makedirs(self.img_dir, exist_ok=True)

    def save_fig(self, fig, stem: str) -> str:
        """Save formats. Default ``["png"]`` (set at store construction)."""
        if self.img_dir:
            for fmt in self.image_formats:
                out_path = os.path.join(self.img_dir, f"{stem}.{fmt}")
                fig.savefig(out_path, dpi=self.dpi, bbox_inches="tight")
                self.manifest.append((stem, f"{stem}.{fmt}"))
            if "png" in self.image_formats:
                plt.close(fig)
                return os.path.join(self.img_dir, f"{stem}.png")
        fd, tmp_path = tempfile.mkstemp(prefix=f"{stem}_", suffix=".png")
        os.close(fd)
        fig.savefig(tmp_path, dpi=self.dpi, bbox_inches="tight")
        plt.close(fig)
        self.paths.append(tmp_path)
        return tmp_path

    def write_manifest(self):
        """Write <img_dir>/manifest.tsv (name<TAB>filename per delivered file)."""
        if not self.img_dir:
            return
        with open(os.path.join(self.img_dir, "manifest.tsv"), "w") as fh:
            for name, fname in self.manifest:
                fh.write(f"{name}\t{fname}\n")

    def cleanup(self):
        for path in self.paths:
            if os.path.exists(path):
                os.unlink(path)


def safe_read_tsv(path: str) -> pd.DataFrame:
    if not path or not os.path.isfile(path):
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t")


def load_group_map(contrast_dirs: list[str]) -> dict[str, str]:
    group_map: dict[str, str] = {}
    for contrast_dir in contrast_dirs:
        group_path = os.path.join(_resolve_de_root(contrast_dir), "group.tsv")
        df = safe_read_tsv(group_path)
        if df.empty or "sample" not in df.columns or "group" not in df.columns:
            continue
        for _, row in df.iterrows():
            group_map[str(row["sample"])] = str(row["group"])
    return group_map


def load_te_sample_summary(analysis_dir: str) -> pd.DataFrame:
    path = os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_sample_summary.tsv")
    df = safe_read_tsv(path)
    if df.empty:
        return df
    for col in ["total_tx", "chimeric_tx", "five_any", "three_any", "end_any", "internal_any", "none"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)
    df["chimeric_ratio"] = df["chimeric_tx"] / df["total_tx"].replace(0, pd.NA)
    if "sample" in df.columns:
        df = df.drop_duplicates(subset=["sample"], keep="first").reset_index(drop=True)
    return df


def load_qc_summary(analysis_dir: str, samples: list[str]) -> pd.DataFrame:
    """qc_summary.tsv rows filtered to the report's samples."""
    df = safe_read_tsv(os.path.join(analysis_dir, "QC", "qc_summary", "qc_summary.tsv"))
    return _filter_samples(df, samples)


def load_sexcheck(analysis_dir: str, samples: list[str]) -> pd.DataFrame:
    """sexcheck.tsv rows filtered to the report's samples."""
    df = safe_read_tsv(os.path.join(analysis_dir, "QC", "sexcheck", "sexcheck.tsv"))
    return _filter_samples(df, samples)


def _filter_samples(df: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
    if df.empty or not samples:
        return df
    col = "sample_id" if "sample_id" in df.columns else df.columns[0]
    keep = df[df[col].astype(str).isin(set(samples))]
    return keep.reset_index(drop=True) if not keep.empty else df


def load_te_group_summary(analysis_dir: str) -> pd.DataFrame:
    path = os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_group_summary.tsv")
    df = safe_read_tsv(path)
    if df.empty:
        return df
    for col in ["five_any", "three_any", "end_any", "internal_any"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)
    return df


def load_te_type_counts(analysis_dir: str) -> pd.DataFrame:
    path = os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_te_type_counts.tsv")
    df = safe_read_tsv(path)
    if df.empty:
        return df
    for col in ["five_count", "three_count", "total_count"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)
    return df


def load_fusion_summary(analysis_dir: str) -> pd.DataFrame:
    path = os.path.join(analysis_dir, "fusion", "arriba_report", "per_sample_summary.tsv")
    df = safe_read_tsv(path)
    if df.empty:
        return df
    numeric_cols = [
        "total_fusions", "unique_gene_pairs", "high_confidence", "medium_confidence",
        "low_confidence", "in_frame", "out_of_frame", "avg_support", "max_support"
    ]
    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0)
    return df


def load_recurrent_fusions(analysis_dir: str) -> pd.DataFrame:
    path = os.path.join(analysis_dir, "fusion", "arriba_report", "recurrent_fusions.tsv")
    return safe_read_tsv(path)


def safe_read_csv(path: str) -> pd.DataFrame:
    if not path or not os.path.isfile(path):
        return pd.DataFrame()
    return pd.read_csv(path)


def _count_lines(path: str) -> int:
    if not path or not os.path.isfile(path):
        return 0
    with open(path, "r") as fh:
        return sum(1 for _ in fh)


def load_function_summary(contrast_dir: str) -> dict:
    """Load GO/KEGG/GSEA enrichment results for a single contrast.

    Expects *contrast_dir* to be the function output directory for one contrast,
    e.g. ``{analysis_dir}/function/{contrast_name}``.
    """
    name = os.path.basename(contrast_dir)
    result: dict = {
        "contrast": name,
        "func_dir": contrast_dir,
        "go_plot": _pick_variant(os.path.join(contrast_dir, "go_back_to_back.png")),
        "kegg_plot": _pick_variant(os.path.join(contrast_dir, "kegg_back_to_back.png")),
        "go_up_path": os.path.join(contrast_dir, "go_up.csv"),
        "go_down_path": os.path.join(contrast_dir, "go_down.csv"),
        "kegg_up_path": os.path.join(contrast_dir, "kegg_up.csv"),
        "kegg_down_path": os.path.join(contrast_dir, "kegg_down.csv"),
        "up_genes_path": os.path.join(contrast_dir, "up_genes.txt"),
        "down_genes_path": os.path.join(contrast_dir, "down_genes.txt"),
        "gsea_plot": _pick_variant(os.path.join(contrast_dir, "GSEA", "TEcount_Gene_GSEA.jpeg")),
        "gsea_csv_path": os.path.join(contrast_dir, "GSEA", "TEcount_Gene_GSEA.csv"),
    }
    result["up_count"] = _count_lines(result["up_genes_path"])
    result["down_count"] = _count_lines(result["down_genes_path"])

    for key in ["go_up", "go_down", "kegg_up", "kegg_down"]:
        df = safe_read_csv(result[f"{key}_path"])
        result[f"{key}_df"] = df
        result[f"{key}_n"] = int(len(df.index))

    gsea_df = safe_read_csv(result["gsea_csv_path"])
    if not gsea_df.empty and "NES" in gsea_df.columns:
        gsea_df["NES"] = pd.to_numeric(gsea_df["NES"], errors="coerce")
        gsea_df["padj"] = pd.to_numeric(gsea_df.get("padj"), errors="coerce")
    result["gsea_df"] = gsea_df
    result["gsea_n"] = int(len(gsea_df.index))
    return result


def _resolve_de_root(contrast_dir: str) -> str:
    """Directory holding PCA/volcano/heatmap/upDown for one contrast.

    Newer DESeq2 output nests quant-method subdirs (TEcount/TElocal) under
    the contrast; older output sits directly in the contrast dir. Returns
    the first level that contains PCA/ or upDown/, else *contrast_dir*.
    """
    for cand in (os.path.join(contrast_dir, "TEcount"), contrast_dir):
        if (os.path.isdir(os.path.join(cand, "PCA"))
                or os.path.isdir(os.path.join(cand, "upDown"))):
            return cand
    return contrast_dir


def load_diff_summary(contrast_dir: str) -> dict:
    name = os.path.basename(contrast_dir)
    prefix = "{}.".format(name)
    de_root = _resolve_de_root(contrast_dir)
    result = {
        "contrast": name,
        "group_path": os.path.join(de_root, "group.tsv"),
        "pca": _pick_variant(os.path.join(de_root, "PCA", "{}cpmPCA.png".format(prefix))),
        "gene_volcano": _pick_variant(os.path.join(de_root, "volcano", "{}TEcount_Gene_volcano.png".format(prefix))),
        "gene_heatmap": _pick_variant(os.path.join(de_root, "heatmap", "{}TEcount_Gene_updown.png".format(prefix))),
        "gene_updown_path": os.path.join(de_root, "upDown", "{}TEcount_Gene_updown.tsv".format(prefix)),
        "te_updown_path": os.path.join(de_root, "upDown", "{}TEcount_TE_updown.tsv".format(prefix)),
        "gene_te_updown_path": os.path.join(de_root, "upDown", "{}TEcount_Gene_TE_updown.tsv".format(prefix)),
        "gene_name_tsv_path": os.path.join(de_root, "{}TEcount_Gene.name.tsv".format(prefix)),
        "te_name_tsv_path": os.path.join(de_root, "{}TEcount_TE.name.tsv".format(prefix)),
    }
    for key in ["gene", "te", "gene_te"]:
        df = safe_read_tsv(result[f"{key}_updown_path"])
        sig_series = df.get("sig", pd.Series(dtype=str)).astype(str) if not df.empty else pd.Series(dtype=str)
        result[f"{key}_total"] = int(len(df.index)) if not df.empty else 0
        result[f"{key}_up"] = int((sig_series == "up").sum()) if not df.empty else 0
        result[f"{key}_down"] = int((sig_series == "down").sum()) if not df.empty else 0
        if not df.empty and "log2FoldChange" in df.columns:
            top_df = df.copy()
            top_df["log2FoldChange"] = pd.to_numeric(top_df["log2FoldChange"], errors="coerce")
            top_df["padj"] = pd.to_numeric(top_df.get("padj"), errors="coerce")
            top_df = top_df.dropna(subset=["log2FoldChange"]).copy()
            if top_df.shape[0] > 0:
                top_df["abs_lfc"] = top_df["log2FoldChange"].abs()
                top_df = top_df.sort_values(["abs_lfc", "padj"], ascending=[False, True])
                result[f"top_{key}"] = top_df.head(5)
            else:
                result[f"top_{key}"] = pd.DataFrame()
        else:
            result[f"top_{key}"] = pd.DataFrame()
    return result


def _add_picture(slide, path: str, left: float, top: float, max_w: float, max_h: float):
    if not path or not os.path.isfile(path):
        return None
    if os.path.splitext(path)[1].lstrip(".").lower() not in _RASTER_EXTS:
        return None
    img = PILImage.open(path)
    aspect = img.size[0] / max(img.size[1], 1)
    width = max_w
    height = width / aspect
    if height > max_h:
        height = max_h
        width = height * aspect
    x = left + (max_w - width) / 2
    slide.shapes.add_picture(path, Inches(x), Inches(top), Inches(width), Inches(height))
    return width, height


def _header(slide, text: str):
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(SLIDE_W), Inches(HEADER_H))
    bar.fill.solid()
    bar.fill.fore_color.rgb = C_NAVY
    bar.line.fill.background()
    tx = slide.shapes.add_textbox(Inches(MARGIN_L), Inches(0.08), Inches(CONTENT_W), Inches(0.45))
    tf = tx.text_frame
    p = tf.paragraphs[0]
    p.text = text
    p.font.size = Pt(22)
    p.font.bold = True
    p.font.color.rgb = C_WHITE


def _textbox(slide, left, top, width, height, text, font_size=11, bold=False, color=C_TEXT, align=PP_ALIGN.LEFT):
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = text
    p.font.size = Pt(font_size)
    p.font.bold = bold
    p.font.color.rgb = color
    p.alignment = align
    return box


def _bullets(slide, left, top, width, height, items, font_size=11, color=C_TEXT):
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame
    tf.word_wrap = True
    first = True
    for item in items:
        if first:
            p = tf.paragraphs[0]
            first = False
        else:
            p = tf.add_paragraph()
        p.text = f"• {item}"
        p.font.size = Pt(font_size)
        p.font.color.rgb = color
        p.space_after = Pt(4)
    return box


def _table(slide, left, top, width, height, data, font_size=10):
    rows = len(data)
    cols = len(data[0]) if data else 1
    shape = slide.shapes.add_table(rows, cols, Inches(left), Inches(top), Inches(width), Inches(height))
    tbl = shape.table
    for r, row in enumerate(data):
        for c, value in enumerate(row):
            cell = tbl.cell(r, c)
            cell.text = str(value)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            if r == 0:
                cell.fill.solid()
                cell.fill.fore_color.rgb = C_ACCENT
            elif r % 2 == 0:
                cell.fill.solid()
                cell.fill.fore_color.rgb = RGBColor(0xF1, 0xF5, 0xFA)
            for p in cell.text_frame.paragraphs:
                p.font.size = Pt(font_size)
                p.alignment = PP_ALIGN.CENTER
                if r == 0:
                    p.font.bold = True
                    p.font.color.rgb = C_WHITE
                else:
                    p.font.color.rgb = C_TEXT
    return tbl


def plot_chimeric_ratio(df: pd.DataFrame, img_store: TempImageStore) -> str:
    fig, ax1 = plt.subplots(figsize=(7.5, 4.0))
    order = df["sample"].tolist()
    ratios = (df["chimeric_ratio"].fillna(0) * 100).tolist()
    totals = df["chimeric_tx"].tolist()
    bars = ax1.bar(order, ratios, color="#1f77b4", alpha=0.85)
    ax1.set_ylabel("Chimeric Ratio (%)")
    ax1.set_ylim(0, max(100, max(ratios) * 1.15 if ratios else 100))
    ax1.set_title("TE-chimeric Transcript Ratio by Sample", fontsize=13, weight="bold")
    ax1.tick_params(axis="x", rotation=35)
    ax1.grid(axis="y", alpha=0.25)
    ax2 = ax1.twinx()
    ax2.plot(order, totals, color="#d64545", marker="o", linewidth=2)
    ax2.set_ylabel("Chimeric Transcript Count")
    for bar, ratio in zip(bars, ratios):
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.5, f"{ratio:.1f}%", ha="center", va="bottom", fontsize=9)
    fig.tight_layout()
    return img_store.save_fig(fig, "chimeric_ratio")


def plot_de_counts(diff_summaries: list[dict], img_store: TempImageStore) -> str:
    labels = [d["contrast"] for d in diff_summaries]
    gene_vals = [d["gene_total"] for d in diff_summaries]
    te_vals = [d["te_total"] for d in diff_summaries]
    gene_te_vals = [d["gene_te_total"] for d in diff_summaries]
    x = list(range(len(labels)))
    width = 0.22
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    ax.bar([i - width for i in x], gene_vals, width=width, label="Gene", color="#1f77b4")
    ax.bar(x, te_vals, width=width, label="TE", color="#2ca02c")
    ax.bar([i + width for i in x], gene_te_vals, width=width, label="Gene+TE", color="#ff7f0e")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=20)
    ax.set_ylabel("Significant Features")
    ax.set_title("Differential Expression Summary", fontsize=13, weight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    return img_store.save_fig(fig, "de_summary")



def load_shared_sets(venn_dir: str, panel: str) -> List[str]:
    """Load the all-way shared feature list for one overlap panel.

    Reads ``venn_<panel>_shared.tsv`` (column Feature_Name) written by the
    overlap module; returns [] when the file is absent or empty.
    """
    path = os.path.join(venn_dir, f"venn_{panel}_shared.tsv")
    df = safe_read_tsv(path)
    if df.empty:
        return []
    return [str(v) for v in df[df.columns[0]].dropna().tolist()]


def build_venn_slides(prs: "Presentation", venn_dir: str, lang: str) -> Dict[str, List[str]]:
    """Build Venn/UpSet slides from precomputed overlap module figures.

    The overlap module (modules/overlap) produces one figure + one shared
    feature list per panel (gene/TE x up/down); this report step only
    embeds the figures and collects the shared lists for the Excel file.

    Returns a dict mapping sheet_name -> list[str] of feature IDs shared
    across all contrasts (for Excel output).
    """
    intersection_data: Dict[str, List[str]] = {}
    if not venn_dir or not os.path.isdir(venn_dir):
        return intersection_data

    feature_types = [
        ("gene_up", "Gene Up", "Venn_gene_up"),
        ("gene_down", "Gene Down", "Venn_gene_down"),
        ("te_up", "TE Up", "Venn_te_up"),
        ("te_down", "TE Down", "Venn_te_down"),
    ]

    for panel, slide_title, sheet_name in feature_types:
        venn_img = _pick_variant(os.path.join(venn_dir, f"venn_{panel}.png"))
        if not _embeddable(venn_img):
            continue
        slide = prs.slides.add_slide(prs.slide_layouts[6])
        slide.background.fill.solid()
        slide.background.fill.fore_color.rgb = C_BG
        _header(slide, "{}: {}".format(t("de_detail", lang), slide_title))
        _add_picture(slide, venn_img, 1.0, 0.95, 8.0, 3.8)

        shared = load_shared_sets(venn_dir, panel)
        if shared:
            intersection_data[sheet_name] = shared

    return intersection_data


def build_workflow_slide(prs: Presentation, pipeline_text: str, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("workflow", lang))
    steps = [
        "FASTQ / Meta",
        "TrimGalore / Cutadapt",
        "STAR / HISAT2",
        "TEcount / featureCounts / Arriba",
        "DESeq2 + GO/KEGG/GSEA/GSVA",
    ]
    box_w = 1.55
    gap = 0.2
    start_x = 0.5
    y = 1.5
    colors = [RGBColor(0xE8, 0xF1, 0xFB), RGBColor(0xE9, 0xF7, 0xF1), RGBColor(0xF9, 0xEE, 0xD7), RGBColor(0xF8, 0xE7, 0xEA), RGBColor(0xE9, 0xE8, 0xFA)]
    for idx, step in enumerate(steps):
        x = start_x + idx * (box_w + gap)
        shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(box_w), Inches(0.95))
        shape.fill.solid()
        shape.fill.fore_color.rgb = colors[idx]
        shape.line.color.rgb = C_ACCENT
        tf = shape.text_frame
        tf.word_wrap = True
        p = tf.paragraphs[0]
        p.text = step
        p.font.size = Pt(13)
        p.font.bold = True
        p.font.color.rgb = C_NAVY
        p.alignment = PP_ALIGN.CENTER
        if idx < len(steps) - 1:
            arrow = slide.shapes.add_shape(MSO_SHAPE.CHEVRON, Inches(x + box_w + 0.03), Inches(y + 0.28), Inches(0.14), Inches(0.34))
            arrow.fill.solid()
            arrow.fill.fore_color.rgb = C_ACCENT
            arrow.line.fill.background()
    _textbox(slide, 0.6, 3.0, 8.8, 1.3, pipeline_text, font_size=14, color=C_TEXT)
    bullets = [
        "TEcount 负责基因与转座子联合定量，DESeq2 输出差异表达结果。" if lang == "zh" else "TEcount quantifies genes and transposable elements jointly; DESeq2 performs differential expression.",
        "clusterProfiler 进行 GO/KEGG 富集，fgsea 进行 GSEA 通路分析。" if lang == "zh" else "clusterProfiler performs GO/KEGG enrichment, and fgsea runs GSEA pathway analysis.",
        "最终报告复用现有 PNG / TSV / CSV 结果，不重复计算上游分析。" if lang == "zh" else "The final report reuses existing PNG/TSV/CSV outputs without recomputing upstream analyses.",
    ]
    _bullets(slide, 0.7, 3.7, 8.6, 1.35, bullets, font_size=12)


def build_title_slide(prs: Presentation, title: str, subtitle: str, date: str, pipeline_text: str, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_NAVY
    _textbox(slide, 0.8, 0.85, 8.4, 0.9, title, font_size=28, bold=True, color=C_WHITE, align=PP_ALIGN.CENTER)
    if subtitle:
        _textbox(slide, 1.1, 1.75, 7.8, 0.7, subtitle, font_size=16, color=RGBColor(0xD9, 0xE7, 0xF5), align=PP_ALIGN.CENTER)
    meta_lines = []
    if date:
        meta_lines.append(f"{t('date', lang)}: {date}")
    if pipeline_text:
        meta_lines.append(f"{t('pipeline', lang)}: {pipeline_text}")
    _textbox(slide, 1.0, 2.55, 8.0, 1.25, "\n".join(meta_lines), font_size=12, color=RGBColor(0xC8, 0xD6, 0xE5), align=PP_ALIGN.CENTER)
    band = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.85), Inches(4.35), Inches(8.3), Inches(0.32))
    band.fill.solid()
    band.fill.fore_color.rgb = C_ACCENT
    band.line.fill.background()


_QC_MAX_ROWS = 12


def _pick_col(df: pd.DataFrame, *needles: str) -> str:
    for needle in needles:
        for col in df.columns:
            if needle.lower() in str(col).lower():
                return col
    return ""


def _fmt_pct(value) -> str:
    try:
        return f"{float(value):.1f}%"
    except (TypeError, ValueError):
        return "NA"


def build_qc_slide(prs, qc_df: pd.DataFrame, sex_df: pd.DataFrame, lang: str):
    """QC overview: trimmed-read summary table + sexcheck table."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("qc_summary", lang))
    panels = []
    truncated = False
    if not qc_df.empty:
        s_col = "sample_id" if "sample_id" in qc_df.columns else qc_df.columns[0]
        c_reads = _pick_col(qc_df, "reads_in")
        c_written = _pick_col(qc_df, "written_pct")
        c_quality = _pick_col(qc_df, "quality_trimmed")
        c_sex = _pick_col(qc_df, "sex")
        rows = [[t("sample", lang), t("qc_reads", lang), t("qc_written", lang),
                 t("qc_quality", lang), t("sex", lang)]]
        for _, row in qc_df.head(_QC_MAX_ROWS).iterrows():
            reads = "NA"
            if c_reads:
                try:
                    reads = f"{int(float(row[c_reads])):,}"
                except (TypeError, ValueError):
                    reads = "NA"
            rows.append([
                str(row[s_col]),
                reads,
                _fmt_pct(row[c_written]) if c_written else "NA",
                _fmt_pct(row[c_quality]) if c_quality else "NA",
                str(row[c_sex]) if c_sex else "NA",
            ])
        truncated = truncated or len(qc_df) > _QC_MAX_ROWS
        panels.append(rows)
    if not sex_df.empty:
        s_col = "sample_id" if "sample_id" in sex_df.columns else sex_df.columns[0]
        c_xist = _pick_col(sex_df, "xist_rpkm")
        c_y = _pick_col(sex_df, "y_rpkm_sum")
        c_sex = _pick_col(sex_df, "sex")
        rows = [[t("sample", lang), t("xist_rpkm", lang), t("y_rpkm", lang), t("sex", lang)]]
        for _, row in sex_df.head(_QC_MAX_ROWS).iterrows():
            rows.append([
                str(row[s_col]),
                f"{float(row[c_xist]):.3f}" if c_xist and pd.notna(row[c_xist]) else "NA",
                f"{float(row[c_y]):.3f}" if c_y and pd.notna(row[c_y]) else "NA",
                str(row[c_sex]) if c_sex else "NA",
            ])
        truncated = truncated or len(sex_df) > _QC_MAX_ROWS
        panels.append(rows)
    if len(panels) == 2:
        widths = [5.1, 4.15]
        lefts = [0.45, 5.75]
    else:
        widths = [9.1]
        lefts = [0.45]
    top = 0.95
    for rows, width, left in zip(panels, widths, lefts):
        height = min(0.16 + 0.28 * len(rows), 4.2)
        _table(slide, left, top, width, height, rows, font_size=9 if len(panels) == 2 else 10)
    if truncated:
        note = (f"表格仅列前 {_QC_MAX_ROWS} 个样本，完整数据见 Excel 的 qc_summary / sexcheck sheet。"
                if lang == "zh" else
                f"Table lists the first {_QC_MAX_ROWS} samples; see the qc_summary / sexcheck sheets in the Excel file for all samples.")
        _textbox(slide, 0.55, 4.75, 8.9, 0.35, note, font_size=9, color=C_MUTED)


def build_sample_slide(prs: Presentation, sample_df: pd.DataFrame, chimeric_plot: str, notes: list[str], lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("sample_overview", lang))
    table_rows = [[t("sample", lang), t("group", lang), t("layout", lang), t("chim_ratio", lang)]]
    for _, row in sample_df.iterrows():
        table_rows.append([
            row["sample"],
            row.get("group", "NA"),
            row.get("layout", "NA"),
            f"{row.get('chimeric_ratio', 0) * 100:.1f}%" if pd.notna(row.get("chimeric_ratio")) else "NA",
        ])
    _table(slide, 0.45, 0.95, 3.25, 2.55, table_rows, font_size=10)
    _add_picture(slide, chimeric_plot, 3.95, 0.95, 5.0, 2.6)
    _textbox(slide, 0.55, 3.7, 1.0, 0.25, t("notes", lang), font_size=13, bold=True)
    _bullets(slide, 0.55, 4.0, 8.7, 1.1, notes, font_size=11)


def build_te_slide(prs: Presentation, analysis_dir: str, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("te_summary", lang))
    img1 = _pick_variant(os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_group_stacked.png"))
    img2 = _pick_variant(os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_te_type_top.png"))
    _add_picture(slide, img1, 0.45, 0.95, 4.35, 3.2)
    _add_picture(slide, img2, 5.0, 0.95, 4.55, 3.2)
    bullets = [
        "左图展示各样本/分组的 5'/3'/internal TE 嵌合事件构成。" if lang == "zh" else "Left panel shows the composition of 5'/3'/internal TE-chimeric events across samples/groups.",
        "右图汇总全局最常见 TE 类型，可用于快速定位驱动重复元件。" if lang == "zh" else "Right panel summarizes the most frequent TE types and highlights dominant repetitive elements.",
    ]
    _bullets(slide, 0.55, 4.35, 8.7, 0.8, bullets, font_size=11)


def build_te_detail_slide(prs: Presentation, analysis_dir: str, te_group_df: pd.DataFrame, te_type_df: pd.DataFrame, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("te_detail", lang))
    img = _pick_variant(os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_te_type_by_group.png"))
    _add_picture(slide, img, 0.45, 0.95, 6.25, 3.45)
    group_rows = [[t("group", lang), "5'", "3'", "Internal"]]
    if not te_group_df.empty:
        for _, row in te_group_df.head(6).iterrows():
            group_rows.append([row.get("group", "NA"), int(row.get("five_any", 0)), int(row.get("three_any", 0)), int(row.get("internal_any", 0))])
    _table(slide, 6.9, 1.0, 2.55, 2.2, group_rows, font_size=10)


def pretty_contrast(name: str) -> str:
    return name.replace("_vs_", " vs ")


def build_de_summary_slide(prs: Presentation, de_plot: str, diff_summaries: list[dict], lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("de_summary", lang))
    _add_picture(slide, de_plot, 0.45, 0.95, 9.05, 2.55)
    rows = [[t("contrast", lang), f"{t('gene', lang)} {t('significant', lang)}", f"{t('te', lang)} {t('significant', lang)}", f"{t('gene_te', lang)} {t('significant', lang)}", f"{t('gene', lang)} {t('up', lang)}/{t('down', lang)}"]]
    for item in diff_summaries:
        rows.append([
            pretty_contrast(item["contrast"]),
            item["gene_total"],
            item["te_total"],
            item["gene_te_total"],
            f"{item['gene_up']}/{item['gene_down']}",
        ])
    _table(slide, 0.55, 3.7, 8.9, 1.0 + 0.3 * len(rows), rows, font_size=10)


def build_de_detail_slides(prs: Presentation, item: dict, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, f"{t('de_detail', lang)}: {pretty_contrast(item['contrast'])}")
    _add_picture(slide, item["pca"], 0.45, 0.95, 4.35, 2.55)
    _add_picture(slide, item["gene_volcano"], 5.05, 0.95, 4.45, 2.55)
    notes = [
        "PCA 用于观察组间分离，火山图用于定位显著差异基因。" if lang == "zh" else "PCA captures group separation and the volcano plot highlights significant DE genes.",
        f"Gene: {item['gene_up']} up / {item['gene_down']} down; TE: {item['te_up']} up / {item['te_down']} down.",
    ]
    _bullets(slide, 0.7, 3.85, 8.6, 0.9, notes, font_size=12)

    slide2 = prs.slides.add_slide(prs.slide_layouts[6])
    slide2.background.fill.solid()
    slide2.background.fill.fore_color.rgb = C_BG
    _header(slide2, f"{t('de_detail', lang)}: {pretty_contrast(item['contrast'])} heatmap")
    _add_picture(slide2, item["gene_heatmap"], 0.45, 0.95, 5.75, 3.6)
    top_df = item.get("top_gene", pd.DataFrame())
    rows = [["Feature", "log2FC", "padj", "sig"]]
    if isinstance(top_df, pd.DataFrame) and not top_df.empty:
        id_col = top_df.columns[0]
        for _, row in top_df.head(6).iterrows():
            rows.append([
                str(row[id_col])[:24],
                f"{float(row['log2FoldChange']):.2f}",
                f"{float(row['padj']):.2e}" if pd.notna(row['padj']) else "NA",
                str(row.get('sig', '')),
            ])
    _table(slide2, 6.35, 1.0, 3.1, 2.35, rows, font_size=9)


def build_fusion_slide(prs: Presentation, analysis_dir: str, fusion_df: pd.DataFrame, recurrent_df: pd.DataFrame, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("fusion_summary", lang))
    fig1 = _pick_variant(os.path.join(analysis_dir, "fusion", "arriba_report", "figures", "fig1_per_sample_counts.png"))
    fig5 = _pick_variant(os.path.join(analysis_dir, "fusion", "arriba_report", "figures", "fig5_recurrent_heatmap.png"))
    _add_picture(slide, fig1, 0.45, 0.95, 4.35, 2.2)
    _add_picture(slide, fig5, 5.0, 0.95, 4.55, 2.2)
    rows = [[t("sample", lang), t("fusion_total", lang), t("fusion_high", lang), t("fusion_support", lang)]]
    if not fusion_df.empty:
        for _, row in fusion_df.iterrows():
            rows.append([row["sample"], int(row["total_fusions"]), int(row["high_confidence"]), int(row["max_support"])])
    _table(slide, 0.45, 3.35, 4.35, 1.5, rows, font_size=9)
    recur_rows = [[t("shared_recurrent", lang), t("n_samples", lang), "confidence"]]
    if not recurrent_df.empty:
        for _, row in recurrent_df.head(5).iterrows():
            recur_rows.append([str(row.get("fusion", ""))[:28], int(row.get("n_samples", 0)), row.get("confidence", "")])
    _table(slide, 5.0, 3.35, 4.55, 1.5, recur_rows, font_size=9)


def _enrichment_table_rows(df: pd.DataFrame, p_col: str, top_n: int = 5) -> list[list]:
    """Build table rows from a GO/KEGG enrichment DataFrame."""
    rows: list[list] = []
    if df.empty or "Description" not in df.columns or p_col not in df.columns:
        return rows
    df = df.copy()
    df[p_col] = pd.to_numeric(df[p_col], errors="coerce")
    df = df.dropna(subset=[p_col]).sort_values(p_col)
    for _, row in df.head(top_n).iterrows():
        desc = str(row["Description"])
        if len(desc) > 40:
            desc = desc[:37] + "..."
        count_val = row.get("Count") if "Count" in df.columns else None
        count = int(count_val) if pd.notna(count_val) else ""
        pval = float(row[p_col])
        rows.append([desc, count, f"{pval:.2e}"])
    return rows


def build_function_summary_slide(prs: Presentation, func_summaries: list[dict], lang: str):
    """Summary slide: one row per contrast with GO/KEGG/GSEA counts."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("function_summary", lang))
    rows = [[t("contrast", lang), t("up_genes", lang), t("down_genes", lang),
             f"{t('go', lang)} {t('up', lang)}", f"{t('go', lang)} {t('down', lang)}",
             f"{t('kegg', lang)} {t('up', lang)}", f"{t('kegg', lang)} {t('down', lang)}",
             "GSEA"]]
    for item in func_summaries:
        rows.append([
            pretty_contrast(item["contrast"]),
            item["up_count"],
            item["down_count"],
            item["go_up_n"],
            item["go_down_n"],
            item["kegg_up_n"],
            item["kegg_down_n"],
            item["gsea_n"],
        ])
    _table(slide, 0.45, 0.95, 9.1, 0.4 + 0.32 * len(rows), rows, font_size=10)
    notes = [
        "GO/KEGG 基于差异基因 (|log2FC|>=0.58, padj<=0.05) 进行富集；GSEA 使用全部基因排序。" if lang == "zh"
        else "GO/KEGG enrichment uses DE genes (|log2FC|>=1, padj<=0.05); GSEA uses the full ranked gene list.",
        "上下调计数反映显著富集条目数，GSEA 列为总通路数。" if lang == "zh"
        else "Up/down counts are significant enriched terms; GSEA column is total pathways tested.",
    ]
    _bullets(slide, 0.55, 0.95 + 0.4 + 0.32 * len(rows) + 0.15, 8.8, 1.0, notes, font_size=11)


def build_function_go_kegg_slide(prs: Presentation, item: dict, lang: str):
    """Per-contrast GO/KEGG slide: back-to-back bar plots + top-term tables."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, f"{t('function_go_kegg', lang)}: {pretty_contrast(item['contrast'])}")
    _add_picture(slide, item["go_plot"], 0.45, 0.95, 4.35, 2.5)
    _add_picture(slide, item["kegg_plot"], 5.0, 0.95, 4.55, 2.5)

    go_rows = [[f"{t('go', lang)} {t('up', lang)}", t("count", lang), "p.adj"]]
    go_rows.extend(_enrichment_table_rows(item["go_up_df"], "p.adjust", top_n=2))
    go_rows.append([f"{t('go', lang)} {t('down', lang)}", "", ""])
    go_rows.extend(_enrichment_table_rows(item["go_down_df"], "p.adjust", top_n=2))
    _table(slide, 0.45, 3.55, 4.35, 0.22 * len(go_rows), go_rows, font_size=8)

    kegg_rows = [[f"{t('kegg', lang)} {t('up', lang)}", t("count", lang), "p.adj"]]
    kegg_rows.extend(_enrichment_table_rows(item["kegg_up_df"], "p.adjust", top_n=2))
    kegg_rows.append([f"{t('kegg', lang)} {t('down', lang)}", "", ""])
    kegg_rows.extend(_enrichment_table_rows(item["kegg_down_df"], "p.adjust", top_n=2))
    _table(slide, 5.0, 3.55, 4.55, 0.22 * len(kegg_rows), kegg_rows, font_size=8)


def build_function_gsea_slide(prs: Presentation, item: dict, lang: str):
    """Per-contrast GSEA slide: waterfall plot + top pathway table."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, f"{t('function_gsea', lang)}: {pretty_contrast(item['contrast'])}")
    _add_picture(slide, item["gsea_plot"], 0.45, 0.95, 5.75, 3.6)

    gsea_df = item.get("gsea_df", pd.DataFrame())
    rows = [[t("pathway", lang), t("nes", lang), t("padj", lang)]]
    if not gsea_df.empty and "pathway" in gsea_df.columns:
        sig = gsea_df.dropna(subset=["NES"]).copy()
        if not sig.empty:
            sig = sig.sort_values("NES", ascending=False)
            top_positive = sig.head(4)
            top_negative = sig.sort_values("NES", ascending=True).head(4)
            combined = pd.concat([top_positive, top_negative]).drop_duplicates(subset=["pathway"])
            for _, row in combined.head(8).iterrows():
                pw = str(row["pathway"])
                if len(pw) > 30:
                    pw = pw[:27] + "..."
                nes = float(row["NES"]) if pd.notna(row["NES"]) else 0.0
                padj = float(row["padj"]) if pd.notna(row["padj"]) else float("nan")
                rows.append([pw, f"{nes:.2f}", f"{padj:.2e}" if pd.notna(padj) else "NA"])
    _table(slide, 6.35, 1.0, 3.15, 0.3 * len(rows), rows, font_size=9)
    notes = [
        f"{item['up_count']} {t('up_genes', lang)}, {item['down_count']} {t('down_genes', lang)}" if lang == "zh"
        else f"{item['up_count']} {t('up_genes', lang)}, {item['down_count']} {t('down_genes', lang)}",
    ]
    _bullets(slide, 0.55, 4.7, 5.6, 0.5, notes, font_size=10)


def build_gsva_slide(prs: Presentation, gsva_heatmap: str, gsva_scores_path: str, lang: str):
    """GSVA enrichment heatmap + top gene-set table."""
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_BG
    _header(slide, t("gsva", lang))
    _add_picture(slide, gsva_heatmap, 0.45, 0.95, 6.0, 3.8)
    df = safe_read_tsv(gsva_scores_path)
    rows = [["Gene Set", "Mean |Score|"]]
    if not df.empty:
        gene_set_col = df.columns[0]
        score_cols = df.columns[1:]
        df_scores = df[score_cols].apply(pd.to_numeric, errors="coerce")
        df["mean_abs"] = df_scores.abs().mean(axis=1)
        top = df.nlargest(8, "mean_abs")
        for _, row in top.iterrows():
            name = str(row[gene_set_col])
            if len(name) > 35:
                name = name[:32] + "..."
            rows.append([name, f"{row['mean_abs']:.3f}"])
    _table(slide, 6.65, 1.0, 2.9, 0.3 * len(rows), rows, font_size=9)
    bullets = [
        "GSVA 基于预定义基因集对每个样本评分，反映通路活性差异。" if lang == "zh"
        else "GSVA scores pathway activity per sample using predefined gene sets.",
    ]
    _bullets(slide, 0.55, 4.9, 8.7, 0.5, bullets, font_size=11)


def build_conclusion_slide(prs: Presentation, bullets: list[str], stats: dict, lang: str):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = C_NAVY
    _textbox(slide, 0.8, 0.75, 4.0, 0.5, t("conclusion", lang), font_size=28, bold=True, color=C_WHITE)
    _bullets(slide, 0.9, 1.45, 8.2, 2.35, bullets, font_size=15, color=C_WHITE)
    cards = [
        ("Samples", str(stats.get("samples", 0))),
        ("Contrasts", str(stats.get("contrasts", 0))),
        ("Max fusions", str(stats.get("max_fusions", 0))),
    ]
    if lang == "zh":
        cards = [
            ("样本数", str(stats.get("samples", 0))),
            ("比较数", str(stats.get("contrasts", 0))),
            ("最大融合数", str(stats.get("max_fusions", 0))),
        ]
    x0 = 0.8
    for i, (label, value) in enumerate(cards):
        x = x0 + i * 2.75
        card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(4.0), Inches(2.45), Inches(0.7))
        card.fill.solid()
        card.fill.fore_color.rgb = RGBColor(0x25, 0x38, 0x5A)
        card.line.color.rgb = C_ACCENT
        tf = card.text_frame
        tf.clear()
        p1 = tf.paragraphs[0]
        p1.text = label
        p1.font.size = Pt(11)
        p1.font.color.rgb = RGBColor(0xC9, 0xD7, 0xE8)
        p1.alignment = PP_ALIGN.CENTER
        p2 = tf.add_paragraph()
        p2.text = value
        p2.font.size = Pt(20)
        p2.font.bold = True
        p2.font.color.rgb = C_WHITE
        p2.alignment = PP_ALIGN.CENTER
    band = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.8), Inches(4.8), Inches(8.4), Inches(0.15))
    band.fill.solid()
    band.fill.fore_color.rgb = C_ACCENT
    band.line.fill.background()


def collect_conclusion_bullets(sample_df: pd.DataFrame, fusion_df: pd.DataFrame, diff_summaries: list[dict], func_summaries: list[dict], lang: str) -> list[str]:
    bullets = []
    if not sample_df.empty and "group" in sample_df.columns:
        ratio_df = sample_df.dropna(subset=["chimeric_ratio"]).groupby("group", as_index=False)["chimeric_ratio"].mean()
        if ratio_df.shape[0] >= 2:
            ratio_df = ratio_df.sort_values("chimeric_ratio", ascending=False)
            top = ratio_df.iloc[0]
            bottom = ratio_df.iloc[-1]
            bullets.append(
                f"{top['group']} 组平均 TE 嵌合占比最高 ({top['chimeric_ratio'] * 100:.1f}%)，高于 {bottom['group']} ({bottom['chimeric_ratio'] * 100:.1f}%)。" if lang == "zh" else f"{top['group']} shows the highest mean TE-chimeric ratio ({top['chimeric_ratio'] * 100:.1f}%), above {bottom['group']} ({bottom['chimeric_ratio'] * 100:.1f}%)."
            )
    if diff_summaries:
        for item in diff_summaries:
            bullets.append(
                f"{item['contrast']} 检出 {item['gene_total']} 个显著基因、{item['te_total']} 个显著 TE。" if lang == "zh" else f"{item['contrast']} detected {item['gene_total']} significant genes and {item['te_total']} significant TEs."
            )
    if func_summaries:
        for item in func_summaries:
            go_total = item["go_up_n"] + item["go_down_n"]
            kegg_total = item["kegg_up_n"] + item["kegg_down_n"]
            bullets.append(
                f"{item['contrast']} 功能富集：GO {go_total} 条、KEGG {kegg_total} 条、GSEA {item['gsea_n']} 条通路。" if lang == "zh"
                else f"{item['contrast']}: GO {go_total} terms, KEGG {kegg_total} terms, GSEA {item['gsea_n']} pathways."
            )
    if not fusion_df.empty:
        max_row = fusion_df.sort_values("total_fusions", ascending=False).iloc[0]
        bullets.append(
            f"融合负荷最高的样本为 {max_row['sample']}，共 {int(max_row['total_fusions'])} 个候选融合，高可信 {int(max_row['high_confidence'])} 个。" if lang == "zh" else f"{max_row['sample']} has the highest fusion burden with {int(max_row['total_fusions'])} candidate fusions and {int(max_row['high_confidence'])} high-confidence events."
        )
    if not bullets:
        bullets.append("报告已生成，但可用于总结的上游结果不足。" if lang == "zh" else "The report was generated, but upstream result summaries were limited.")
    return bullets


def build_sample_dataframe(samples: list[str], paired_samples: list[str], single_samples: list[str], group_map: dict[str, str], te_sample_df: pd.DataFrame) -> pd.DataFrame:
    records = []
    te_indexed = te_sample_df.set_index("sample") if not te_sample_df.empty and "sample" in te_sample_df.columns else pd.DataFrame()
    for sample in samples:
        layout = "PE" if sample in set(paired_samples) else "SE" if sample in set(single_samples) else "NA"
        row = {"sample": sample, "group": group_map.get(sample, "NA"), "layout": layout, "chimeric_ratio": float("nan")}
        if not te_indexed.empty and sample in te_indexed.index:
            row["chimeric_ratio"] = te_indexed.loc[sample, "chimeric_ratio"]
            row["total_tx"] = te_indexed.loc[sample, "total_tx"]
            row["chimeric_tx"] = te_indexed.loc[sample, "chimeric_tx"]
        records.append(row)
    return pd.DataFrame(records)


def write_file_inventory(output_path: str, analysis_dir: str, contrasts: List[str],
                         samples: List[str], paired_samples: List[str],
                         single_samples: List[str],
                         intersection_data: Optional[Dict[str, List[str]]] = None,
                         function_contrasts: Optional[List[str]] = None) -> None:
    """Write all result data to Excel workbook(s) without dropping rows.

    Every TSV/CSV/TXT input becomes a sheet with its full rows. Rows are split
    into continuation sheets (``<name>_p2`` ...) when a sheet would exceed the
    Excel row limit, and sheets spill into extra workbooks
    (``<name>_part2.xlsx`` ...) when one workbook would exceed
    EXCEL_MAX_FILE_MB. The first workbook keeps *output_path*.
    """
    import openpyxl

    logger.info(f"inventory: collecting result files under {analysis_dir}")
    specs: List[dict] = []

    def _read_tsv_skip_comments(tsv_path: str) -> pd.DataFrame:
        """Read a TSV skipping leading '#' comment lines (e.g. featureCounts banner)."""
        if not tsv_path or not os.path.isfile(tsv_path):
            return pd.DataFrame()
        skip = 0
        with open(tsv_path, encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                if line.startswith("#"):
                    skip += 1
                else:
                    break
        return pd.read_csv(tsv_path, sep="\t", skiprows=skip, low_memory=False)

    def _add_tsv(tsv_path: str, contrast: str = "", prefix: str = "",
                 only_samples: Optional[List[str]] = None):
        if not tsv_path or not os.path.isfile(tsv_path):
            logger.warning(f"inventory: missing TSV, sheet skipped: {tsv_path}")
            return
        df = _read_tsv_skip_comments(tsv_path)
        if df.empty:
            logger.warning(f"inventory: empty TSV, sheet skipped: {tsv_path}")
            return
        if only_samples:
            col = "sample_id" if "sample_id" in df.columns else df.columns[0]
            kept = df[df[col].astype(str).isin(set(only_samples))]
            if not kept.empty:
                df = kept
        specs.append({"kind": "table", "path": tsv_path, "prefix": prefix,
                      "contrast": contrast, "df": df})

    def _add_csv(csv_path: str, contrast: str = "", prefix: str = ""):
        if not csv_path or not os.path.isfile(csv_path):
            logger.warning(f"inventory: missing CSV, sheet skipped: {csv_path}")
            return
        df = safe_read_csv(csv_path)
        if df.empty:
            logger.warning(f"inventory: empty CSV, sheet skipped: {csv_path}")
            return
        specs.append({"kind": "table", "path": csv_path, "prefix": prefix,
                      "contrast": contrast, "df": df})

    def _add_text(txt_path: str, contrast: str = "", prefix: str = ""):
        if not os.path.isfile(txt_path):
            logger.warning(f"inventory: missing TXT, sheet skipped: {txt_path}")
            return
        with open(txt_path, encoding="utf-8") as f:
            lines = [line.strip() for line in f]
        specs.append({"kind": "text", "path": txt_path, "prefix": prefix,
                      "contrast": contrast, "lines": lines, "header": "Feature"})

    te_base = os.path.join(analysis_dir, "transcripts", "TE_chimeric")
    _add_tsv(os.path.join(analysis_dir, "QC", "qc_summary", "qc_summary.tsv"),
             only_samples=samples)
    _add_tsv(os.path.join(analysis_dir, "QC", "sexcheck", "sexcheck.tsv"),
             only_samples=samples)
    _add_tsv(os.path.join(te_base, "TE_chimeric_sample_summary.tsv"))
    _add_tsv(os.path.join(te_base, "TE_chimeric_group_summary.tsv"))
    _add_tsv(os.path.join(te_base, "TE_chimeric_te_type_counts.tsv"))

    genome = os.path.basename(analysis_dir) if analysis_dir else ""
    _add_tsv(os.path.join(analysis_dir, "counts", "TEtranscripts", f"{genome}_TEcount.tsv"))
    _add_tsv(os.path.join(analysis_dir, "counts", "TEtranscripts", f"{genome}_TEcount_name.tsv"))
    _add_tsv(os.path.join(analysis_dir, "counts", "featureCounts", f"{genome}_featureCounts.tsv"))

    _add_tsv(os.path.join(analysis_dir, "function", "gsva", "gsva_scores.tsv"))

    fusion_base = os.path.join(analysis_dir, "fusion", "arriba_report")
    _add_tsv(os.path.join(fusion_base, "per_sample_summary.tsv"))
    _add_tsv(os.path.join(fusion_base, "recurrent_fusions.tsv"))
    _add_tsv(os.path.join(fusion_base, "high_medium_confidence_fusions.tsv"))
    _add_tsv(os.path.join(fusion_base, "inframe_fusions.tsv"))

    for contrast in contrasts:
        de_root = _resolve_de_root(os.path.join(analysis_dir, "diff_expression", contrast))
        contrast_prefix = "{}.".format(contrast)
        for fname in [
            "{}TEcount_Gene.name.tsv".format(contrast_prefix),
            "{}TEcount_TE.name.tsv".format(contrast_prefix),
            "{}TEcount_Gene_TE.name.tsv".format(contrast_prefix),
        ]:
            _add_tsv(os.path.join(de_root, fname), contrast=contrast)

    for contrast in (function_contrasts if function_contrasts is not None else contrasts):
        func_dir = os.path.join(analysis_dir, "function", contrast)
        _add_csv(os.path.join(func_dir, "go_up.csv"), contrast=contrast, prefix=contrast)
        _add_csv(os.path.join(func_dir, "go_down.csv"), contrast=contrast, prefix=contrast)
        _add_csv(os.path.join(func_dir, "kegg_up.csv"), contrast=contrast, prefix=contrast)
        _add_csv(os.path.join(func_dir, "kegg_down.csv"), contrast=contrast, prefix=contrast)
        _add_text(os.path.join(func_dir, "up_genes.txt"), contrast=contrast, prefix=contrast)
        _add_text(os.path.join(func_dir, "down_genes.txt"), contrast=contrast, prefix=contrast)
        _add_csv(os.path.join(func_dir, "GSEA", "TEcount_Gene_GSEA.csv"), contrast=contrast, prefix=contrast)

    if intersection_data:
        for sheet_name, feature_ids in intersection_data.items():
            specs.append({"kind": "text", "path": None, "prefix": "",
                          "contrast": "", "lines": list(feature_ids),
                          "header": "Feature_Name", "explicit_title": sheet_name,
                          "source": "Venn shared feature list"})

    def _base_sheet_name(path: str, prefix: str = "") -> str:
        """Sheet name from the source file stem (contrast-prefixed if needed).

        Excel caps sheet names at 31 chars; when over budget the contrast part
        is middle-elided so the file-type suffix stays visible.
        """
        stem = os.path.splitext(os.path.basename(path))[0]
        if prefix and not stem.startswith(prefix):
            stem = f"{prefix}.{stem}"
        stem = sanitize_sheet_name(stem, 10**6)
        if len(stem) > 31:
            head, sep, rest = stem.partition(".")
            budget = 31 - len(rest) - (1 if sep else 0)
            if sep and budget >= 5:
                keep = budget - 1
                left = keep // 2
                right = keep - left
                stem = head[:left] + "~" + head[-right:] + "." + rest
            else:
                stem = stem[:31]
        return sanitize_sheet_name(stem, 31)

    # Split rows over Excel's per-sheet row limit instead of truncating.
    sheet_jobs: List[dict] = []
    for spec in specs:
        contrast_rows = 1 if spec["contrast"] else 0
        capacity = sheet_row_capacity(1 + contrast_rows)
        if spec["kind"] == "text":
            rows_total = split_lines(spec["lines"], capacity)
        else:
            rows_total = split_df_rows(spec["df"], capacity)
        if len(rows_total) > 1:
            logger.info(f"inventory: sheet for {os.path.basename(spec['path'])} exceeds "
                        f"Excel row limit {EXCEL_MAX_ROWS}; split into {len(rows_total)} continuation sheets")
        source = spec.get("source") or (
            os.path.relpath(spec["path"], analysis_dir) if analysis_dir else spec["path"])
        for part_index, chunk in enumerate(rows_total, 1):
            if spec["kind"] == "text":
                est_mb = estimate_lines_size_mb(chunk)
                base = spec.get("explicit_title") or _base_sheet_name(spec["path"], spec["prefix"])
            else:
                est_mb = estimate_df_size_mb(chunk)
                base = _base_sheet_name(spec["path"], spec["prefix"])
            base = continuation_sheet_name(sanitize_sheet_name(base), part_index)
            sheet_jobs.append({"kind": spec["kind"], "chunk": chunk, "est_mb": est_mb,
                               "contrast": spec["contrast"], "base": base,
                               "header": spec.get("header", "Feature"), "source": source})

    logger.info(f"inventory: {len(specs)} files -> {len(sheet_jobs)} sheets, "
                f"estimated {sum(j['est_mb'] for j in sheet_jobs):.1f} MB")
    parts = plan_workbook_parts(sheet_jobs)
    for idx, part in enumerate(parts, 1):
        logger.info(f"inventory: workbook part {idx}: {len(part)} sheets, "
                    f"estimated {sum(j['est_mb'] for j in part):.1f} MB"
                    + (" (single sheet exceeds workbook budget)" if len(part) == 1 and part[0]["est_mb"] >= EXCEL_MAX_FILE_MB else ""))

    # Assign sheet titles (unique within a workbook) and workbook per sheet.
    for i, part in enumerate(parts, 1):
        used: set = set()
        wb_file = os.path.basename(part_path(output_path, i))
        for job in part:
            job["title"] = unique_sheet_name(job["base"], used)
            job["workbook"] = wb_file

    index_rows = [[job["title"], job["source"], job["workbook"]] for job in sheet_jobs]

    overview_rows = [
        ["Category", "Item", "Value"],
        ["Analysis", "analysis_dir", analysis_dir],
        ["Analysis", "n_samples", str(len(samples))],
        ["Analysis", "n_paired", str(len(paired_samples))],
        ["Analysis", "n_single", str(len(single_samples))],
        ["Analysis", "n_contrasts", str(len(contrasts))],
        ["Analysis", "contrasts", ", ".join(contrasts)],
        ["Analysis", "samples", ", ".join(samples)],
    ]

    for i, part in enumerate(parts, 1):
        path = part_path(output_path, i)
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Overview"
        for row in overview_rows:
            ws.append(row)
        ws.column_dimensions["A"].width = 12
        ws.column_dimensions["B"].width = 18
        ws.column_dimensions["C"].width = 60

        for job in part:
            ws_data = wb.create_sheet(job["title"])
            if job["contrast"]:
                ws_data.append([job["contrast"]])
            if job["kind"] == "text":
                ws_data.append([job["header"]])
                for line in job["chunk"]:
                    ws_data.append([line])
                ws_data.column_dimensions["A"].width = 30
                continue
            df = job["chunk"]
            ws_data.append(list(df.columns))
            for _, row in df.iterrows():
                ws_data.append([str(row[col]) if pd.notna(row[col]) else "" for col in df.columns])
            for c_i, col in enumerate(df.columns, 1):
                col_max = df[col].astype(str).str.len().max()
                max_len = max(len(str(col)), 0 if pd.isna(col_max) else int(col_max))
                ws_data.column_dimensions[openpyxl.utils.get_column_letter(c_i)].width = min(max_len + 2, 50)

        ws_idx = wb.create_sheet("SheetIndex")
        ws_idx.append(["Sheet", "Source", "Workbook"])
        for row in index_rows:
            ws_idx.append(row)
        ws_idx.column_dimensions["A"].width = 40
        ws_idx.column_dimensions["B"].width = 70
        ws_idx.column_dimensions["C"].width = 24

        wb.save(path)
        logger.info(f"inventory: saved {path} ({len(part)} sheets, {os.path.getsize(path) / 1048576:.1f} MB)")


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
    global logger
    ap = argparse.ArgumentParser(description="Generate RNAseq PPT report")
    ap.add_argument("--analysis-dir", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--samples", nargs="*", default=[])
    ap.add_argument("--paired-samples", nargs="*", default=[])
    ap.add_argument("--single-samples", nargs="*", default=[])
    ap.add_argument("--contrasts", nargs="*", default=[])
    ap.add_argument("--title", default="")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--pipeline", default="")
    ap.add_argument("--genome", default="")
    ap.add_argument("--date", default="")
    ap.add_argument("--lang", default="zh")
    ap.add_argument("--img-dir", default="")
    ap.add_argument("--venn-dir", default="",
                    help="Directory with precomputed overlap module outputs "
                         "(venn_gene_up.png etc.). Empty: skip Venn slides.")
    ap.add_argument("--file-inventory", default="",
                    help="If set, write all input file paths to this Excel file")
    ap.add_argument("--log", default="", help="Optional log file path")
    ap.add_argument("--dpi", type=int, default=300,
                    help="Figure resolution in dpi (default: 300)")
    ap.add_argument("-f", "--format", action="append", dest="formats", metavar="FMT",
                    help="Image format (png/pdf/svg/...). Repeatable. "
                         "Default: png.")
    args = ap.parse_args()

    analysis_dir = os.path.abspath(args.analysis_dir)
    output = os.path.abspath(args.output)
    os.makedirs(os.path.dirname(output), exist_ok=True)
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
        logger = setup_logger(LOGGER_NAME, logging.INFO, log_file=args.log, stream=sys.stdout)
    t0 = time.time()
    logger.info(f"RNAseq_report start: analysis_dir={analysis_dir} output={output} "
                f"n_samples={len(args.samples)} contrasts={args.contrasts}")

    contrast_dirs = [os.path.join(analysis_dir, "diff_expression", c) for c in args.contrasts if os.path.isdir(os.path.join(analysis_dir, "diff_expression", c))]
    if not contrast_dirs and os.path.isdir(os.path.join(analysis_dir, "diff_expression")):
        contrast_dirs = [os.path.join(analysis_dir, "diff_expression", d) for d in sorted(os.listdir(os.path.join(analysis_dir, "diff_expression"))) if os.path.isdir(os.path.join(analysis_dir, "diff_expression", d))]

    if not contrast_dirs:
        logger.warning(f"no diff_expression contrast directory found under {analysis_dir}")
    logger.info(f"loading summaries: {len(contrast_dirs)} contrast dirs")
    group_map = load_group_map(contrast_dirs)
    te_sample_df = load_te_sample_summary(analysis_dir)
    qc_df = load_qc_summary(analysis_dir, args.samples)
    sex_df = load_sexcheck(analysis_dir, args.samples)
    te_group_df = load_te_group_summary(analysis_dir)
    te_type_df = load_te_type_counts(analysis_dir)
    fusion_df = load_fusion_summary(analysis_dir)
    recurrent_df = load_recurrent_fusions(analysis_dir)
    diff_summaries = [load_diff_summary(cdir) for cdir in contrast_dirs]
    sample_df = build_sample_dataframe(args.samples, args.paired_samples, args.single_samples, group_map, te_sample_df)

    func_base_dir = os.path.join(analysis_dir, "function")
    func_contrast_dirs = [os.path.join(func_base_dir, c) for c in args.contrasts if os.path.isdir(os.path.join(func_base_dir, c))]
    if not func_contrast_dirs and os.path.isdir(func_base_dir):
        func_contrast_dirs = [os.path.join(func_base_dir, d) for d in sorted(os.listdir(func_base_dir)) if os.path.isdir(os.path.join(func_base_dir, d))]
    func_summaries = [load_function_summary(cdir) for cdir in func_contrast_dirs]
    logger.info(f"loaded: qc={len(qc_df)} sexcheck={len(sex_df)} te_samples={len(te_sample_df)} "
                f"differences={len(diff_summaries)} function={len(func_summaries)} "
                f"fusions={len(fusion_df)}")

    pipeline_text = args.pipeline or "FASTQ -> TrimGalore/Cutadapt -> STAR/HISAT2 -> TEcount/StringTie/Arriba -> DESeq2 + GO/KEGG/GSEA -> RNAseq_report"
    title = args.title or t("title", args.lang)
    subtitle_parts = []
    if args.subtitle:
        subtitle_parts.append(args.subtitle)
    if args.genome:
        subtitle_parts.append(args.genome)
    subtitle = " | ".join(subtitle_parts)

    image_formats = args.formats if args.formats else ["png"]
    img_store = TempImageStore(args.img_dir, image_formats=image_formats,
                               dpi=args.dpi)
    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W)
    prs.slide_height = Inches(SLIDE_H)

    venn_intersections: Dict[str, List[str]] = {}

    logger.info("building slides")
    build_title_slide(prs, title, subtitle, args.date, pipeline_text, args.lang)
    build_workflow_slide(prs, pipeline_text, args.lang)

    if not qc_df.empty or not sex_df.empty:
        build_qc_slide(prs, qc_df, sex_df, args.lang)
    else:
        logger.warning("QC/sexcheck tables empty; QC slide skipped")

    if not sample_df.empty and not te_sample_df.empty:
        chimeric_plot = plot_chimeric_ratio(te_sample_df, img_store)
        sample_notes = [
            f"共 {len(sample_df)} 个样本；PE {len(args.paired_samples)} 个，SE {len(args.single_samples)} 个。" if args.lang == "zh" else f"{len(sample_df)} samples total; {len(args.paired_samples)} PE and {len(args.single_samples)} SE.",
            f"TE 嵌合转录本占比范围 {te_sample_df['chimeric_ratio'].min() * 100:.1f}% - {te_sample_df['chimeric_ratio'].max() * 100:.1f}%。" if args.lang == "zh" else f"TE-chimeric ratios range from {te_sample_df['chimeric_ratio'].min() * 100:.1f}% to {te_sample_df['chimeric_ratio'].max() * 100:.1f}%.",
        ]
        build_sample_slide(prs, sample_df, chimeric_plot, sample_notes, args.lang)

    if os.path.isfile(_pick_variant(os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_group_stacked.png"))):
        build_te_slide(prs, analysis_dir, args.lang)
    if os.path.isfile(_pick_variant(os.path.join(analysis_dir, "transcripts", "TE_chimeric", "TE_chimeric_te_type_by_group.png"))):
        build_te_detail_slide(prs, analysis_dir, te_group_df, te_type_df, args.lang)

    if diff_summaries:
        logger.info(f"building differential expression slides for {len(diff_summaries)} contrast(s)")
        de_plot = plot_de_counts(diff_summaries, img_store)
        build_de_summary_slide(prs, de_plot, diff_summaries, args.lang)
        for item in diff_summaries:
            build_de_detail_slides(prs, item, args.lang)
        venn_intersections = build_venn_slides(prs, args.venn_dir, args.lang)

    if not fusion_df.empty:
        build_fusion_slide(prs, analysis_dir, fusion_df, recurrent_df, args.lang)

    if func_summaries:
        logger.info(f"building enrichment slides for {len(func_summaries)} contrast(s)")
        build_function_summary_slide(prs, func_summaries, args.lang)
        for item in func_summaries:
            if os.path.isfile(item["go_plot"]) or os.path.isfile(item["kegg_plot"]):
                build_function_go_kegg_slide(prs, item, args.lang)
            if os.path.isfile(item["gsea_plot"]):
                build_function_gsea_slide(prs, item, args.lang)

    gsva_heatmap = _pick_variant(os.path.join(analysis_dir, "function", "gsva", "gsva_heatmap.png"))
    gsva_scores = os.path.join(analysis_dir, "function", "gsva", "gsva_scores.tsv")
    if os.path.isfile(gsva_heatmap):
        build_gsva_slide(prs, gsva_heatmap, gsva_scores, args.lang)

    conclusion_bullets = collect_conclusion_bullets(sample_df, fusion_df, diff_summaries, func_summaries, args.lang)
    build_conclusion_slide(prs, conclusion_bullets, {
        "samples": len(sample_df),
        "contrasts": len(diff_summaries),
        "max_fusions": int(fusion_df["total_fusions"].max()) if not fusion_df.empty else 0,
    }, args.lang)

    apply_deck_fonts(prs)
    prs.save(output)
    img_store.write_manifest()
    img_store.cleanup()
    logger.info(f"saved report {output} ({len(prs.slides)} slides)")

    if args.file_inventory:
        inventory_path = os.path.abspath(args.file_inventory)
        os.makedirs(os.path.dirname(inventory_path), exist_ok=True)
        inventory_contrasts = [os.path.basename(c) for c in contrast_dirs]
        inventory_func_contrasts = [os.path.basename(c) for c in func_contrast_dirs]
        write_file_inventory(inventory_path, analysis_dir, inventory_contrasts,
                             args.samples, args.paired_samples, args.single_samples,
                             venn_intersections, inventory_func_contrasts)
        logger.info(f"inventory written: {inventory_path}")

    logger.info(f"RNAseq_report done in {time.time() - t0:.1f}s")
    print(output)


if __name__ == "__main__":
    main()
