#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summarize TE-gene chimeric transcripts and plot group composition.

Reads per-sample TE-chimeric transcript tables (one row per assembled
transcript) produced by the StringTie TEChimericTranscripts step.

Usage
-----
Single-dataset mode (default; legacy outputs plus the canonical metric
TSVs and the structure figure)::

    python TEChimericPlot.py -i INPUT_DIR -g GROUP_TABLE -o OUT_PREFIX \\
        [-F FAM,FAM,...] [--format png] [--dpi 300] [--require-te]

Multi-dataset mode (one structure-figure row per dataset; ``-i``/``-g``
are not allowed together with ``-d``)::

    python TEChimericPlot.py \\
        -d 'Mouse' MOUSE_INPUT_DIR MOUSE_GROUP_TABLE \\
        -d 'Human' HUMAN_INPUT_DIR HUMAN_GROUP_TABLE \\
        -F 'MT2_Mm,MERVL-int,...' -F 'SVA_D,HERVH-int,...' \\
        -o OUT_PREFIX --format png --dpi 300

Outputs for every invocation: ``<prefix>_canonical_metrics.tsv``,
``<prefix>_family_metrics.tsv`` and ``<prefix>_structure.png``; with
``-d`` the per-dataset TSVs carry a ``<prefix>_<LABEL>_`` infix and the
structure figure stacks one 4-panel row per dataset. The legacy
outputs (``_sample_summary.tsv``, ``_group_summary.tsv``,
``_te_type_counts.tsv`` and the three count PNGs) are unchanged.
"""
import argparse
import csv
import logging
import os
from collections import OrderedDict, defaultdict
from typing import Dict, List, Tuple, Optional, Any
import json
import matplotlib
matplotlib.use('Agg')
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s | %(levelname)s | %(message)s")
logger = logging.getLogger(__name__)

PlotFormat = str

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")


def detect_delimiter(path: str) -> str:
	"""Detect delimiter from a small file sample."""
	with open(path, 'r') as fh:
		sample = fh.read(4096)
		try:
			return csv.Sniffer().sniff(sample).delimiter
		except csv.Error:
			return '\t'


def read_group_table(path: str) -> List[Tuple[str, str]]:
	"""Read sample-group pairs from a TSV/CSV table."""
	delimiter = detect_delimiter(path)
	with open(path, 'r') as fh:
		reader = csv.DictReader(fh, delimiter=delimiter)
		if reader.fieldnames is None:
			raise ValueError('Group table has no header.')
		field_map = {name.lower(): name for name in reader.fieldnames}
		if 'sample' not in field_map or 'group' not in field_map:
			raise ValueError('Group table must contain columns: sample, group')
		sample_key = field_map['sample']
		group_key = field_map['group']
		rows = []
		for row in reader:
			sample = row.get(sample_key, '').strip()
			group = row.get(group_key, '').strip()
			if sample == '' or group == '':
				continue
			rows.append((sample, group))
		return rows


def parse_int(value: str) -> int:
	"""Parse integer values with fallback to 0."""
	value = value.strip()
	if value == '' or value == '.':
		return 0
	try:
		return int(value)
	except ValueError:
		return 0


def summarize_chimeric_file(path: str, require_te: bool) -> Dict[str, int]:
	"""Summarize transcript counts with TE in 5'/3'/end/internal regions."""
	counts = defaultdict(int)
	with open(path, 'r') as fh:
		reader = csv.DictReader(fh, delimiter='\t')
		for row in reader:
			te_count = parse_int(row.get('TE_count', '0'))
			if require_te and te_count == 0:
				continue
			te_5p = parse_int(row.get('TE_5p_count', '0'))
			te_3p = parse_int(row.get('TE_3p_count', '0'))
			te_end = parse_int(row.get('TE_end_unknown_count', '0'))
			te_internal = parse_int(row.get('TE_internal_count', '0'))

			if te_5p > 0:
				counts['five_any'] += 1
			if te_3p > 0:
				counts['three_any'] += 1
			if te_end > 0:
				counts['end_any'] += 1
			if te_internal > 0:
				counts['internal_any'] += 1
			if te_5p > 0 or te_3p > 0 or te_end > 0 or te_internal > 0:
				counts['any_pos'] += 1
			else:
				counts['none'] += 1
	return counts


def parse_te_names(value: str) -> List[str]:
	"""Split TE name field into a list, ignoring empty placeholders."""
	value = value.strip()
	if value == '' or value == '.':
		return []
	return [item for item in value.split(';') if item]


def summarize_te_types(path: str, require_te: bool) -> Dict[str, Dict[str, int]]:
	"""Count TE types at 5' and 3' ends for one sample file."""
	counts = defaultdict(lambda: {'five': 0, 'three': 0})
	with open(path, 'r') as fh:
		reader = csv.DictReader(fh, delimiter='\t')
		for row in reader:
			te_count = parse_int(row.get('TE_count', '0'))
			if require_te and te_count == 0:
				continue
			five_names = parse_te_names(row.get('TE_5p_names', '.'))
			three_names = parse_te_names(row.get('TE_3p_names', '.'))
			for name in five_names:
				counts[name]['five'] += 1
			for name in three_names:
				counts[name]['three'] += 1
	return counts


def find_input_file(input_dir: str, sample: str, suffix: str) -> str:
	"""Find the input file for a given sample."""
	path = os.path.join(input_dir, sample, f'{sample}{suffix}')
	if os.path.exists(path):
		return path
	raise FileNotFoundError(f'Missing input file for sample {sample}: {path}')


def write_json(
	path: str,
	data: Any,
	indent: int = 4,
	sort_keys: bool = False,
	ensure_ascii: bool = False,
) -> None:
	"""
	Write arbitrary Python object / nested dict to JSON.

	Parameters
	----------
	path
		Output JSON file path.

	data
		Arbitrary serializable object.

	indent
		JSON indentation level.

	sort_keys
		Whether to sort keys.

	ensure_ascii
		Whether to escape non-ASCII characters.
	"""

	with open(path, 'w', encoding='utf-8') as fh:

		json.dump(
			data,
			fh,
			indent=indent,
			sort_keys=sort_keys,
			ensure_ascii=ensure_ascii,
		)

def write_summary(path: str, rows: List[Dict[str, str]], header: List[str]) -> None:
	"""Write list of dict rows to TSV file with specified header."""
	with open(path, 'w', newline='', encoding='utf-8') as fh:
		writer = csv.DictWriter(fh, fieldnames=header, delimiter='\t')
		writer.writeheader()
		for row in rows:
			writer.writerow(row)

def build_count_ticks(values: List[int]) -> List[int]:
	"""Build integer tick marks based on the maximum value."""
	max_val = max(values) if values else 0
	if max_val <= 10:
		step = 1
	elif max_val <= 50:
		step = 5
	elif max_val <= 100:
		step = 10
	else:
		step = 20
	return list(range(0, max_val + step, step))




def plot_group_proportions(
	out_base: str,
	group_te_counts: Dict[str, Dict[str, int]],
	image_formats: Optional[List[PlotFormat]] = None,
	ordered_te: Optional[List[str]] = None,
	group_colors: Optional[Dict[str, str]] = None,
	fig_title:str = "",
	x_label: str = "Group",
	y_label: str = "Transcript",
	legend_title: str = "TE insert position",
	normalize: bool = False,
	fill_between_groups: bool = True,
	fill_alpha: float = 0.18,
	bar_width: float = 1,
	component_height: float = 1,
	group_gap: float = 0.35,
	dpi: int = 300,
) -> None:
	"""
	Plot stacked horizontal bar chart for TE composition across groups.

	Parameters
	----------
	out_base
		Output path without extension.
	group_te_counts
		Structure:

		{
			group_name: {
				te_name: count
			}
		}
	image_formats
		Save formats. Default ``["png"]``.

	ordered_te
		TE display order.
		If None, automatically inferred from all groups.

	group_colors
		Color mapping for each TE component.

	normalize
		If True:
			draw proportions (0~1)

		If False:
			draw raw counts

	fill_between_groups
		Whether to fill polygons between adjacent groups
		for the same TE component.

	fill_alpha
		Polygon transparency.

	component_height
		Component height.

	group_gap
		Vertical gap between groups.

	Notes
	-----
	Each group is one stacked horizontal bar.

	Polygon filling connects the same TE component
	between adjacent groups.
	"""

	if image_formats is None:
		image_formats = ["png"]
	bad = [f for f in image_formats if f not in VALID_FORMATS]
	if bad:
		raise ValueError(
			f"Unsupported image format(s): {', '.join(bad)}; "
			f"valid: {', '.join(VALID_FORMATS)}")

	if ordered_te is None:

		all_te = set()

		for te_map in group_te_counts.values():
			all_te.update(te_map.keys())

		ordered_te = sorted(all_te)

	if not ordered_te:
		return

	group_names = list(group_te_counts.keys())
	n_groups = len(group_names)
	n_legend = len(group_te_counts[group_names[0]])


	if group_colors is None:

		palette = [
			'#4E79A7',
			'#F28E2B',
			'#59A14F',
			'#E15759',
			'#B07AA1',
			'#76B7B2',
			'#EDC948',
			'#9C755F',
			'#BAB0AC',
		]

		group_colors = {
			te: palette[i % len(palette)]
			for i, te in enumerate(ordered_te)
		}


	plot_values = defaultdict(dict)

	for group in group_names:

		te_map = group_te_counts[group]

		numeric_te_map = {}

		for te, v in te_map.items():

			try:
				numeric_te_map[te] = float(v)
			except (TypeError, ValueError):
				numeric_te_map[te] = 0.0

		total = sum(numeric_te_map.values())

		for te in ordered_te:

			value = numeric_te_map.get(te, 0.0)

			if normalize:

				if total > 0:
					value = value / total
				else:
					value = 0.0

			plot_values[group][te] = value

	fig_width = n_groups * (bar_width + group_gap) + 2

	fig_height = component_height * n_legend
	fig, ax = plt.subplots(figsize=(fig_width, fig_height))


	x_positions = {}

	current_x = 0.0

	for group in group_names:

		x_positions[group] = current_x

		current_x += bar_width + group_gap

	boundaries = defaultdict(dict)

	for group in group_names:

		x = x_positions[group]

		bottom = 0.0

		for te in ordered_te:

			value = plot_values[group][te]

			y0 = bottom
			y1 = bottom + value

			boundaries[group][te] = (y0, y1)

			if value > 0:

				ax.bar(
					x=x,
					height=value,
					bottom=bottom,
					width=bar_width,
					color=group_colors[te],
					edgecolor='none',
					label=te,
					zorder=3,
				)

			bottom = y1

	if fill_between_groups and n_groups >= 2:

		for te in ordered_te:

			for i in range(n_groups - 1):

				group_a = group_names[i]
				group_b = group_names[i + 1]

				x_a = x_positions[group_a]
				x_b = x_positions[group_b]

				y0_a, y1_a = boundaries[group_a].get(
					te,
					(0, 0),
				)

				y0_b, y1_b = boundaries[group_b].get(
					te,
					(0, 0),
				)

				if (
					(y1_a - y0_a) == 0
					and
					(y1_b - y0_b) == 0
				):
					continue

				polygon = Polygon(
					[
						(x_a + bar_width / 2, y0_a),
						(x_b - bar_width / 2, y0_b),
						(x_b - bar_width / 2, y1_b),
						(x_a + bar_width / 2, y1_a),
					],
					closed=True,
					facecolor=group_colors[te],
					alpha=fill_alpha,
					edgecolor='none',
					zorder=1,
				)

				ax.add_patch(polygon)


	ax.set_xticks(
		[
			x_positions[group]
			for group in group_names
		]
	)

	ax.set_xticklabels(
		group_names,
		rotation=45,
		ha='right',
	)

	if normalize:
		ax.set_ylim(0, 1)
		ax.set_ylabel(y_label + " (proportion)")
	else:
		ax.set_ylabel(y_label+ "(count)")

	ax.set_xlabel(x_label)

	ax.set_title(fig_title)

	ax.grid(
		axis='y',
		linestyle='--',
		alpha=0.3,
		zorder=0,
	)

	handles, labels = ax.get_legend_handles_labels()

	unique = dict(zip(labels, handles))

	ax.legend(
		unique.values(),
		unique.keys(),
		frameon=False,
		loc=(1.02, 0.5),
		title=legend_title,
	)

	plt.tight_layout()

	for fmt in image_formats:
		out_path = f"{out_base}.{fmt}"
		fig.savefig(out_path, dpi=dpi, bbox_inches='tight')
		logger.info(f"Saved {out_path}")
	plt.close(fig)

def plot_te_type_top(out_base: str, te_rows: List[Dict[str, str]], top_n: int,
				 image_formats: Optional[List[PlotFormat]] = None,
				 dpi: int = 300) -> None:
	"""Plot overall top TE types with 5'/3' counts.

	Parameters
	----------
	out_base
		Output path without extension.
	te_rows
		Per-TE-type count rows (``te_type``/``five_count``/``three_count``).
	top_n
		Number of TE types to draw.
	image_formats
		Save formats. Default ``["png"]``.
	"""
	try:
		import matplotlib.pyplot as plt
	except ImportError as exc:
		raise RuntimeError('matplotlib is required for plotting.') from exc
	if image_formats is None:
		image_formats = ["png"]
	bad = [f for f in image_formats if f not in VALID_FORMATS]
	if bad:
		raise ValueError(
			f"Unsupported image format(s): {', '.join(bad)}; "
			f"valid: {', '.join(VALID_FORMATS)}")

	rows = sorted(
		te_rows,
		key=lambda r: int(r['five_count']) + int(r['three_count']),
		reverse=True,
	)
	rows = rows[:top_n]
	if not rows:
		return

	labels = [row['te_type'] for row in rows]
	five = [int(row['five_count']) for row in rows]
	three = [int(row['three_count']) for row in rows]

	fig_height = max(4, 0.3 * len(labels) + 1.5)
	fig, ax = plt.subplots(figsize=(8, fig_height))
	y = list(range(len(labels)))
	bar_height = 0.4
	ax.barh([v - bar_height / 2 for v in y], five, height=bar_height, color='#4E79A7', label="5' count")
	ax.barh([v + bar_height / 2 for v in y], three, height=bar_height, color='#F28E2B', label="3' count")
	ax.set_yticks(y)
	ax.set_yticklabels(labels)
	ax.invert_yaxis()
	ax.set_xlabel('Transcript count')
	ax.tick_params(axis='both', labelsize=9)
	ax.set_title("Top TE types by 5'/3' counts")
	ax.legend(frameon=False)
	plt.tight_layout()
	for fmt in image_formats:
		out_path = f"{out_base}.{fmt}"
		fig.savefig(out_path, dpi=dpi)
		logger.info(f"Saved {out_path}")
	plt.close(fig)


def plot_te_type_grouped(
	out_base: str,
	group_te_counts: Dict[str, Dict[str, Dict[str, int]]],
	ordered_te: List[str],
	image_formats: Optional[List[PlotFormat]] = None,
	dpi: int = 300,
) -> None:
	"""Plot multi-group TE type 5'/3' counts with shared TE ordering.

	Parameters
	----------
	out_base
		Output path without extension.
	group_te_counts
		Per-group TE type 5'/3' counts.
	ordered_te
		Shared TE display order.
	image_formats
		Save formats. Default ``["png"]``.
	"""
	try:
		import matplotlib.pyplot as plt
	except ImportError as exc:
		raise RuntimeError('matplotlib is required for plotting.') from exc
	if image_formats is None:
		image_formats = ["png"]
	bad = [f for f in image_formats if f not in VALID_FORMATS]
	if bad:
		raise ValueError(
			f"Unsupported image format(s): {', '.join(bad)}; "
			f"valid: {', '.join(VALID_FORMATS)}")

	groups = list(group_te_counts.keys())
	if not groups or not ordered_te:
		return

	fig_height = max(4, 0.3 * len(ordered_te) + 1.8)
	fig, axes = plt.subplots(
		nrows=1,
		ncols=len(groups),
		figsize=(4.0 * len(groups), fig_height),
		sharey=True,
	)
	if len(groups) == 1:
		axes = [axes]

	for ax, group in zip(axes, groups):
		te_map = group_te_counts[group]
		five = [te_map.get(te, {}).get('five', 0) for te in ordered_te]
		three = [te_map.get(te, {}).get('three', 0) for te in ordered_te]
		y = list(range(len(ordered_te)))
		bar_height = 0.4
		ax.barh([v - bar_height / 2 for v in y], five, height=bar_height, color='#4E79A7', label="5' count")
		ax.barh([v + bar_height / 2 for v in y], three, height=bar_height, color='#F28E2B', label="3' count")
		ax.set_title(group)
		ax.tick_params(axis='both', labelsize=9)
		ax.invert_yaxis()
		ax.set_yticks(y)
		ax.set_yticklabels(ordered_te)

	axes[0].legend(frameon=False, loc='lower right')
	fig.suptitle("TE types: 5'/3' counts by group", y=0.98)
	plt.tight_layout()
	for fmt in image_formats:
		out_path = f"{out_base}.{fmt}"
		fig.savefig(out_path, dpi=dpi)
		logger.info(f"Saved {out_path}")
	plt.close(fig)


# Shared group palette for the structure figure (Tableau-like).
GROUP_PALETTE = [
	'#4E79A7',
	'#F28E2B',
	'#59A14F',
	'#E15759',
	'#B07AA1',
	'#76B7B2',
	'#EDC948',
	'#9C755F',
	'#BAB0AC',
]

# TE position categories: (display label, metric key, color).
POSITION_SPECS = [
	("5' end", 'five_per1000', '#4E79A7'),
	("3' end", 'three_per1000', '#F28E2B'),
	('internal', 'internal_per1000', '#59A14F'),
]

# Same categories computed on the TPM >= 1 subset (structure panel D).
POSITION_SPECS_TPM1 = [
	("5' end", 'five_per1000_tpm1', '#4E79A7'),
	("3' end", 'three_per1000_tpm1', '#F28E2B'),
	('internal', 'internal_per1000_tpm1', '#59A14F'),
]

# Old-family auto-pick prefixes, equivalent to the regex
# ^(B1|B2|B3|B4|ID_B|MIR|L2).
OLD_FAMILY_PREFIXES = ('B1', 'B2', 'B3', 'B4', 'ID_B', 'MIR', 'L2')

CANONICAL_HEADER = [
	'sample', 'group', 'total_tx', 'five_any', 'three_any', 'end_any',
	'internal_any', 'any_pos', 'total_tpm', 'five_per1000',
	'three_per1000', 'end_per1000', 'internal_per1000', 'any_per1000',
	'five_tpm_pct', 'three_tpm_pct', 'internal_tpm_pct',
	'five_per1000_tpm1', 'five_tpm_pct_tpm1',
]

FAMILY_HEADER = [
	'sample', 'group', 'family', 'five_rows', 'five_per1000',
	'five_tpm_pct',
]


def parse_float(value: str) -> float:
	"""Parse float values with fallback to 0.0."""
	try:
		return float(str(value).strip())
	except (TypeError, ValueError):
		return 0.0


def per_thousand(count: int, total: int) -> float:
	"""Rate per 1000 transcripts (0 when the denominator is 0)."""
	if total <= 0:
		return 0.0
	return count / total * 1000.0


def percent_share(numerator: float, denominator: float) -> float:
	"""Percentage of a total (0 when the denominator is 0)."""
	if denominator <= 0:
		return 0.0
	return numerator / denominator * 100.0


def fmt_float(value: float) -> str:
	"""Format metric floats with fixed precision for TSV output."""
	return f'{value:.4f}'


def split_families(value: str) -> List[str]:
	"""Split a comma-separated family list, dropping blanks/duplicates."""
	names = OrderedDict()
	for item in value.split(','):
		name = item.strip()
		if name and name not in names:
			names[name] = True
	return list(names)


def compute_canonical_metrics(path: str) -> Dict[str, Any]:
	"""Compute canonical per-1000 and TPM-share metrics for one sample.

	Canonical metrics always count every row of the input file and are
	independent of ``--require-te``.

	Returns a dict with the canonical count/rate/share fields, the
	TPM >= 1 subset rates (``*_tpm1``, used by structure panel D), and
	two full family maps (``family_rows`` / ``family_tpm``) keyed by
	every 5' TE name observed in the file. A row counts once per
	distinct family name in ``TE_5p_names`` and its TPM counts once per
	category it belongs to.
	"""
	total_tx = 0
	five_any = three_any = end_any = internal_any = any_pos = 0
	total_tpm = 0.0
	five_tpm = three_tpm = internal_tpm = 0.0
	sub_tx = 0
	sub_tpm = 0.0
	sub_five_rows = sub_three_rows = sub_internal_rows = 0
	sub_five_tpm = 0.0
	family_rows: Dict[str, int] = defaultdict(int)
	family_tpm: Dict[str, float] = defaultdict(float)
	with open(path, 'r') as fh:
		reader = csv.DictReader(fh, delimiter='\t')
		for row in reader:
			total_tx += 1
			tpm = parse_float(row.get('TPM', '0'))
			total_tpm += tpm
			te_5p = parse_int(row.get('TE_5p_count', '0'))
			te_3p = parse_int(row.get('TE_3p_count', '0'))
			te_end = parse_int(row.get('TE_end_unknown_count', '0'))
			te_internal = parse_int(row.get('TE_internal_count', '0'))

			if te_5p > 0:
				five_any += 1
				five_tpm += tpm
			if te_3p > 0:
				three_any += 1
				three_tpm += tpm
			if te_end > 0:
				end_any += 1
			if te_internal > 0:
				internal_any += 1
				internal_tpm += tpm
			if te_5p > 0 or te_3p > 0 or te_end > 0 or te_internal > 0:
				any_pos += 1

			if tpm >= 1.0:
				sub_tx += 1
				sub_tpm += tpm
				if te_5p > 0:
					sub_five_rows += 1
					sub_five_tpm += tpm
				if te_3p > 0:
					sub_three_rows += 1
				if te_internal > 0:
					sub_internal_rows += 1

			# Family metrics: one count per row per distinct family name.
			seen = set()
			for name in parse_te_names(row.get('TE_5p_names', '.')):
				if name in seen:
					continue
				seen.add(name)
				family_rows[name] += 1
				family_tpm[name] += tpm

	metrics: Dict[str, Any] = {
		'total_tx': total_tx,
		'five_any': five_any,
		'three_any': three_any,
		'end_any': end_any,
		'internal_any': internal_any,
		'any_pos': any_pos,
		'total_tpm': total_tpm,
		'five_per1000': per_thousand(five_any, total_tx),
		'three_per1000': per_thousand(three_any, total_tx),
		'end_per1000': per_thousand(end_any, total_tx),
		'internal_per1000': per_thousand(internal_any, total_tx),
		'any_per1000': per_thousand(any_pos, total_tx),
		'five_tpm_pct': percent_share(five_tpm, total_tpm),
		'three_tpm_pct': percent_share(three_tpm, total_tpm),
		'internal_tpm_pct': percent_share(internal_tpm, total_tpm),
		'five_per1000_tpm1': per_thousand(sub_five_rows, sub_tx),
		'five_tpm_pct_tpm1': percent_share(sub_five_tpm, sub_tpm),
		'three_per1000_tpm1': per_thousand(sub_three_rows, sub_tx),
		'internal_per1000_tpm1': per_thousand(sub_internal_rows, sub_tx),
		'family_rows': family_rows,
		'family_tpm': family_tpm,
	}
	return metrics


def resolve_default_families(pooled: Dict[str, int]) -> List[str]:
	"""Pick the default structure-figure families for one dataset.

	Top 6 families by pooled 5' row count plus up to 4 old-family names
	with prefixes B1/B2/B3/B4/ID_B/MIR/L2 (the regex
	``^(B1|B2|B3|B4|ID_B|MIR|L2)``) that occur in the data and are not
	already in the top 6; old names are taken by decreasing pooled count.
	"""
	ranked = sorted(pooled.items(), key=lambda kv: (-kv[1], kv[0]))
	top = [name for name, _ in ranked[:6]]
	old = [
		name for name, _ in ranked
		if name.startswith(OLD_FAMILY_PREFIXES) and name not in top
	][:4]
	return top + old


def _jitter(index: int, count: int, span: float) -> float:
	"""Deterministic horizontal jitter inside a bar of width ``span``."""
	if count <= 1:
		return 0.0
	return (index - (count - 1) / 2) * (span / (count - 1))


def _finish_group_axis(ax: Any, groups: List[str], maxima: Tuple[float, float],
					   ylim_factor: float = 1.30) -> None:
	"""Shared x/y styling for the grouped-bar panels (A/B/D)."""
	max_mean, max_rep = maxima
	top = max(ylim_factor * max_mean, ylim_factor * max_rep)
	ax.set_ylim(0.0, top if top > 0 else 1.0)
	ax.set_xlim(-0.5, len(groups) - 0.5)
	ax.set_xticks(range(len(groups)))
	ax.set_xticklabels(groups, rotation=45, ha='right', fontsize=8)
	ax.tick_params(axis='y', labelsize=8)


def _draw_position_bars(
	ax: Any,
	groups: List[str],
	by_group: Dict[str, List[Dict[str, Any]]],
	position_specs: List[Tuple[str, str, str]],
	ylim_factor: float = 1.30,
) -> None:
	"""Grouped bars (three TE positions per group) with replicate dots."""
	offsets = (-0.28, 0.0, 0.28)
	max_mean = 0.0
	max_rep = 0.0
	for gi, group in enumerate(groups):
		for bi, (_, key, color) in enumerate(position_specs):
			values = [s['metrics'][key] for s in by_group[group]]
			mean = (sum(values) / len(values)) if values else 0.0
			max_mean = max(max_mean, mean)
			max_rep = max(max_rep, max(values) if values else 0.0)
			ax.bar(gi + offsets[bi], mean, width=0.26, color=color,
				   edgecolor='none', zorder=3)
			n = len(values)
			for k, value in enumerate(values):
				ax.plot(gi + offsets[bi] + _jitter(k, n, 0.18), value,
						marker='o', markersize=2.6, color='black',
						linestyle='none', zorder=4)
	_finish_group_axis(ax, groups, (max_mean, max_rep), ylim_factor)


def _draw_family_dots(
	ax: Any,
	groups: List[str],
	families: List[str],
	by_group: Dict[str, List[Dict[str, Any]]],
	group_colors: Dict[str, str],
) -> None:
	"""Family dot chart: group means on a log x axis, replicates faint."""
	ax.set_xscale('log')
	positives = []
	for fi, family in enumerate(families):
		for group in groups:
			values = [
				s['fam'][family]['five_per1000']
				for s in by_group[group] if family in s['fam']
			]
			mean = (sum(values) / len(values)) if values else 0.0
			color = group_colors.get(group, GROUP_PALETTE[0])
			for value in values:
				if value > 0:
					positives.append(value)
					ax.plot(value, fi, marker='o', markersize=2.0,
							color=color, alpha=0.35, linestyle='none',
							zorder=3)
			if mean > 0:
				positives.append(mean)
				ax.plot(mean, fi, marker='o', markersize=5.5,
						color=color, linestyle='none', zorder=4)
			else:
				# Never fabricate a position on the log axis.
				ax.text(0.02, fi, '0', transform=ax.get_yaxis_transform(),
						ha='left', va='center', fontsize=8, zorder=5)
	if positives:
		ax.set_xlim(min(positives) / 2.5, max(positives) * 2.5)
	else:
		ax.set_xlim(0.01, 1.0)
	ax.set_yticks(list(range(len(families))))
	ax.set_yticklabels(families, fontsize=8)
	ax.invert_yaxis()
	ax.tick_params(axis='x', labelsize=8)
	# Decade-only labels on the log axis; minor labels (2/4/6/8 ...)
	# collide into unreadable strings in narrow data ranges.
	ax.xaxis.set_minor_formatter(NullFormatter())
	ax.xaxis.set_major_locator(LogLocator(base=10.0))
	ax.set_xlabel("5' chimeric transcripts\nper 1000 (family)", fontsize=9)


def _place_family_legend(fig, ax, groups, group_colors):
	"""Group-colour legend for the family dot panel.

	Handles are DOT markers matching the panel's mark (never rectangles).
	The legend is placed INSIDE the panel at the candidate box covering the
	fewest plotted points (zero-coverage preferred); if every box covers
	data, fall back to above-panel placement so no data is occluded.
	"""
	handles = [
		Line2D([0], [0], linestyle='none', marker='o', markersize=5,
			   markerfacecolor=group_colors[group], markeredgecolor='none')
		for group in groups
	]
	legend_kwargs = dict(
		fontsize=8, frameon=True, framealpha=1.0, edgecolor='0.85',
		handletextpad=0.3, borderpad=0.35, labelspacing=0.3,
		ncol=1,
	)
	legend = ax.legend(handles, list(groups), loc='center',
			   **legend_kwargs)
	fig.canvas.draw()
	renderer = fig.canvas.get_renderer()
	inv = ax.transAxes.inverted()
	points = []
	for line in ax.get_lines():
		for x, y in zip(line.get_xdata(), line.get_ydata()):
			try:
				if x > 0:
					px, py = inv.transform(ax.transData.transform((x, y)))
					points.append((px, py))
			except (TypeError, ValueError):
				continue
	bbox = legend.get_window_extent(renderer)
	x0, y0 = inv.transform((bbox.x0, bbox.y0))
	x1, y1 = inv.transform((bbox.x1, bbox.y1))
	w, h = abs(x1 - x0), abs(y1 - y0)
	margin = 0.02
	lo_x, hi_x = w / 2 + margin, 1 - w / 2 - margin
	lo_y, hi_y = h / 2 + margin, 1 - h / 2 - margin
	candidates = []
	if hi_x >= lo_x and hi_y >= lo_y:
		for i in range(5):
			for j in range(5):
				cx = lo_x + (hi_x - lo_x) * i / 4
				cy = lo_y + (hi_y - lo_y) * j / 4
				candidates.append((cx, cy))
	best = None
	for cx, cy in candidates:
		left, right = cx - w / 2, cx + w / 2
		bottom, top = cy - h / 2, cy + h / 2
		if left < 0.01 or right > 0.99 or bottom < 0.01 or top > 0.99:
			continue
		pad_x, pad_y = w * 0.04, h * 0.04
		n_inside = sum(
			1 for px, py in points
			if left - pad_x <= px <= right + pad_x
			and bottom - pad_y <= py <= top + pad_y
		)
		if best is None or n_inside < best[0]:
			best = (n_inside, cx, cy)
		if n_inside == 0:
			break
	if best is None or best[0] > 0:
		legend.remove()
		legend = ax.legend(handles, list(groups), loc='lower right',
				   **legend_kwargs)
		legend.set_bbox_to_anchor((1.0, 1.12), transform=ax.transAxes)
		logger.info(
			"family legend: no point-free box inside the panel; "
			"placed above the panel (best box covered %s points)",
			best[0] if best else 'n/a')
	else:
		n_inside, cx, cy = best
		legend.set_bbox_to_anchor((cx, cy), transform=ax.transAxes)
		logger.info(
			"family legend inside panel at axes-frac (%.2f, %.2f); "
			"points covered: %d", cx, cy, n_inside)


def plot_structure_figure(
	out_base: str,
	dataset_specs: List[Dict[str, Any]],
	image_formats: Optional[List[PlotFormat]] = None,
	dpi: int = 300,
) -> None:
	"""Plot the 4-panel canonical structure figure (one row per dataset).

	Parameters
	----------
	out_base
		Output path without extension (``<prefix>_structure``).
	dataset_specs
		One dict per dataset row with keys ``groups`` (group-table
		first-appearance order), ``families`` (display order) and
		``samples``; each sample is a dict with ``group``, ``metrics``
		(canonical metrics) and ``fam`` (per-family metrics).
	image_formats
		Save formats. Default ``["png"]``.
	dpi
		Raster resolution.

	Notes
	-----
	House rules: no figure/axes titles and no footnote text; bold serif
	panel letters just outside each axes; axis labels at 9 pt, tick
	labels at 8 pt, panel letters at 12 pt. Figure width is 10.0 in
	with 4.0 in of height per panel row, so the rotated group labels
	below, the y-axis labels on the left and the above-panel family
	legend all stay inside the canvas without clipping. Legends: one
	position-category legend in panel A and one group legend for the
	family panel.
	"""
	if image_formats is None:
		image_formats = ["png"]
	bad = [f for f in image_formats if f not in VALID_FORMATS]
	if bad:
		raise ValueError(
			f"Unsupported image format(s): {', '.join(bad)}; "
			f"valid: {', '.join(VALID_FORMATS)}")

	n_rows = len(dataset_specs)
	if n_rows == 0:
		return

	# Group palette shared across the whole figure.
	ordered_groups: List[str] = []
	for spec in dataset_specs:
		for group in spec['groups']:
			if group not in ordered_groups:
				ordered_groups.append(group)
	group_colors = {
		group: GROUP_PALETTE[i % len(GROUP_PALETTE)]
		for i, group in enumerate(ordered_groups)
	}

	row_height = 4.0
	fig_h = row_height * n_rows
	fig, axes = plt.subplots(nrows=n_rows, ncols=4,
							 figsize=(10.0, fig_h), squeeze=False,
							 gridspec_kw={'width_ratios': [1, 1, 1.5, 1]})

	# Explicit margins: 2.0 in tall axes with row centres at
	# 2.0 + 4.0 * row index, leaving 1.0 in below the axes for the
	# rotated tick labels and 1.0 in above for the above-panel family
	# legend fallback, so nothing is clipped by the canvas.
	# NOTE: subplots_adjust top/bottom are edge positions (0..1), so the
	# top edge sits at (row centre + 1.0 in) / fig height.
	centers = [2.0 + row_height * i for i in range(n_rows)]
	bottom = (centers[0] - 1.0) / fig_h
	top = (centers[-1] + 1.0) / fig_h
	hspace = 1.0 if n_rows > 1 else 0.2
	fig.subplots_adjust(left=0.085, right=0.975, bottom=bottom, top=top,
						wspace=0.80, hspace=hspace)

	for r, spec in enumerate(dataset_specs):
		samples = spec['samples']
		groups = spec['groups']
		families = spec['families']
		by_group = OrderedDict(
			(group, [s for s in samples if s['group'] == group])
			for group in groups
		)
		ax_a, ax_b, ax_c, ax_d = axes[r]

		# Panel A: TE position per-1000 rates (grouped bars + replicates).
		# ylim headroom (1.55x) keeps the vertical position legend clear
		# of the tallest bar and its replicate dots.
		_draw_position_bars(ax_a, groups, by_group, POSITION_SPECS,
							ylim_factor=1.55)
		ax_a.set_ylabel("Transcripts with TE per 1000",
						fontsize=9)

		# Panel B: 5' TPM share per group.
		max_mean = 0.0
		max_rep = 0.0
		for gi, group in enumerate(groups):
			values = [s['metrics']['five_tpm_pct'] for s in by_group[group]]
			mean = (sum(values) / len(values)) if values else 0.0
			max_mean = max(max_mean, mean)
			max_rep = max(max_rep, max(values) if values else 0.0)
			ax_b.bar(gi, mean, width=0.5, color='#4E79A7',
					 edgecolor='none', zorder=3)
			n = len(values)
			for k, value in enumerate(values):
				ax_b.plot(gi + _jitter(k, n, 0.32), value, marker='o',
						  markersize=2.6, color='black', linestyle='none',
						  zorder=4)
		_finish_group_axis(ax_b, groups, (max_mean, max_rep))
		ax_b.set_ylabel("5' chimeric transcripts\n(% of total TPM)",
						fontsize=9)

		# Panel C: family dot chart on a log axis.
		_draw_family_dots(ax_c, groups, families, by_group, group_colors)

		# Panel D: panel A recomputed on the TPM >= 1 subset.
		_draw_position_bars(ax_d, groups, by_group, POSITION_SPECS_TPM1)
		ax_d.set_ylabel("Transcripts with TE per 1000\n(TPM >= 1)",
						fontsize=9)

		# Bold serif panel letters just outside the top-left of each axes.
		for j, ax in enumerate((ax_a, ax_b, ax_c, ax_d)):
			letter = chr(ord('A') + r * 4 + j)
			ax.text(-0.02, 1.03, letter, transform=ax.transAxes,
					fontsize=12, fontweight='bold', fontfamily='serif',
					ha='left', va='bottom')
		_place_family_legend(fig, ax_c, groups, group_colors)

	# One legend for the position categories (panels A/D); vertical so it
	# fits inside panel A (a horizontal one overflows into panel B).
	axes[0][0].legend(
		[Rectangle((0, 0), 1, 1, facecolor=color)
		 for _, _, color in POSITION_SPECS],
		[label for label, _, _ in POSITION_SPECS],
		loc='upper left', ncol=1, fontsize=8, frameon=False,
	)


	for fmt in image_formats:
		out_path = f"{out_base}.{fmt}"
		fig.savefig(out_path, dpi=dpi)
		logger.info(f"Saved {out_path}")
	plt.close(fig)


def run_legacy_pipeline(
	input_dir: str,
	group_table_path: str,
	out_prefix: str,
	suffix: str,
	require_te: bool,
	te_type_top: int,
	no_plot: bool,
	no_group_plot: bool,
	image_formats: Optional[List[PlotFormat]],
	dpi: int,
) -> None:
	"""Write the legacy per-dataset summaries and count plots.

	This is the original single-dataset pipeline; output files, columns
	and plot contents are unchanged.
	"""
	group_rows = read_group_table(group_table_path)
	if not group_rows:
		raise ValueError('No valid rows in group table.')

	sample_summaries = []
	group_summary = OrderedDict()
	group_te_counts = OrderedDict()
	for sample, group in group_rows:
		input_file = find_input_file(input_dir, sample, suffix)
		counts = summarize_chimeric_file(input_file, require_te)
		te_counts = summarize_te_types(input_file, require_te)

		total_chimeric = counts['any_pos']
		total = total_chimeric + counts['none']
		row = {
			'sample': sample,
			'group': group,
			'total_tx': str(total),
			'chimeric_tx': str(total_chimeric),
			'five_any': str(counts['five_any']),
			'three_any': str(counts['three_any']),
			'end_any': str(counts['end_any']),
			'internal_any': str(counts['internal_any']),
			'none': str(counts['none']),
		}
		sample_summaries.append(row)

		if group not in group_summary:
			group_summary[group] = defaultdict(int)
		if group not in group_te_counts:
			group_te_counts[group] = defaultdict(lambda: {'five': 0, 'three': 0})
		for key in counts:
			group_summary[group][key] += counts[key]
		for te_name, te_count in te_counts.items():
			group_te_counts[group][te_name]['five'] += te_count['five']
			group_te_counts[group][te_name]['three'] += te_count['three']

	sample_header = [
		'sample', 'group', 'total_tx', 'chimeric_tx',
		'five_any', 'three_any', 'end_any', 'internal_any', 'none',
	]
	write_summary(f'{out_prefix}_sample_summary.tsv', sample_summaries, sample_header)

	group_rows_out = {}
	for group, counts in group_summary.items():
		row = {
			'five_any': counts['five_any'],
			'three_any': counts['three_any'],
			'end_any': counts['end_any'],
			'internal_any': counts['internal_any'],
		}
		group_rows_out[group] = row
	write_summary(f'{out_prefix}_group_summary.tsv', [
		{'group': group, **row}
		for group, row in group_rows_out.items()], ['group', 'five_any', 'three_any', 'end_any', 'internal_any'])
	te_rows_out = []
	te_overall = defaultdict(lambda: {'five': 0, 'three': 0})
	for group, te_map in group_te_counts.items():
		for te_name, counts in te_map.items():
			total = counts['five'] + counts['three']
			if total == 0:
				continue
			te_rows_out.append({
				'group': group,
				'te_type': te_name,
				'five_count': str(counts['five']),
				'three_count': str(counts['three']),
				'total_count': str(total),
			})
			te_overall[te_name]['five'] += counts['five']
			te_overall[te_name]['three'] += counts['three']

	te_rows_out.sort(key=lambda r: (r['group'], r['te_type']))
	te_header = ['group', 'te_type', 'five_count', 'three_count', 'total_count']
	write_summary(f'{out_prefix}_te_type_counts.tsv', te_rows_out, te_header)

	overall_rows = []
	for te_name, counts in te_overall.items():
		total = counts['five'] + counts['three']
		if total == 0:
			continue
		overall_rows.append({
			'te_type': te_name,
			'five_count': str(counts['five']),
			'three_count': str(counts['three']),
			'total_count': str(total),
		})

	overall_rows_sorted = sorted(
		overall_rows,
		key=lambda r: int(r['five_count']) + int(r['three_count']),
		reverse=True,
	)
	ordered_te = [row['te_type'] for row in overall_rows_sorted[: te_type_top]]

	if not no_plot:
		plot_group_proportions(
			f'{out_prefix}_group_stacked',
			group_te_counts=group_rows_out,
			image_formats=image_formats,
			dpi=dpi,
		)
		plot_te_type_top(f'{out_prefix}_te_type_top', overall_rows,
						 te_type_top, image_formats=image_formats, dpi=dpi)
		if not no_group_plot:
			plot_te_type_grouped(
				f'{out_prefix}_te_type_by_group',
				group_te_counts,
				ordered_te,
				image_formats=image_formats,
				dpi=dpi,
			)


def main() -> None:
	parser = argparse.ArgumentParser(
		description='Summarize TE chimeric transcripts by 5\'/3\' position and plot group composition.'
	)
	parser.add_argument('-g', '--group-table',
						help='TSV/CSV with columns: sample, group (single-dataset mode; cannot be combined with -d)')
	parser.add_argument('-i', '--input-dir',
						help='Directory with *_TE_chimeric_transcripts.txt files (single-dataset mode; cannot be combined with -d)')
	parser.add_argument('-d', '--dataset', action='append', nargs=3,
						metavar=('LABEL', 'INPUT_DIR', 'GROUP_TABLE'),
						help='Multi-dataset mode: LABEL INPUT_DIR GROUP_TABLE; repeatable, one structure-figure row per dataset, per-dataset TSVs get a <LABEL> infix. Cannot be combined with -i/-g.')
	parser.add_argument('-s', '--suffix', default='_TE_chimeric_transcripts.txt', help='Input file suffix')
	parser.add_argument('-o', '--out-prefix', required=True, help='Output prefix for TSV/plot')
	parser.add_argument('-F', '--families', action='append', metavar='FAM[,FAM...]',
						help="Comma-separated 5' TE family list for the structure figure, matched to -d datasets by order. Default: top 6 families by pooled 5' rows plus up to 4 old-family names (B1/B2/B3/B4/ID_B/MIR/L2 prefixes) present in the data.")
	parser.add_argument('--require-te', action='store_true', help='Only count transcripts with TE_count > 0')
	parser.add_argument('--no-plot', action='store_true', help='Skip plot output')
	parser.add_argument('--te-type-top', type=int, default=20, help='Top N TE types to plot (overall)')
	parser.add_argument('--no-group-plot', action='store_true', help='Skip multi-group TE type plot')
	parser.add_argument('-f', '--format', action='append', dest='formats', metavar='FMT',
					help='Image format (png/pdf/svg/...). Repeatable. Default: png.')
	parser.add_argument('--dpi', type=int, default=300,
					help='Raster figure resolution in DPI (vector formats ignore it). Default: 300.')
	args = parser.parse_args()

	if args.dataset:
		if args.input_dir is not None or args.group_table is not None:
			parser.error('-d/--dataset cannot be combined with -i/--input-dir or -g/--group-table')
		datasets = [
			(label, input_dir, group_table)
			for label, input_dir, group_table in args.dataset
		]
	else:
		if args.input_dir is None or args.group_table is None:
			parser.error(
				'either -i/--input-dir together with -g/--group-table, '
				'or -d/--dataset, is required')
		datasets = [('', args.input_dir, args.group_table)]

	if args.families is not None and len(args.families) != len(datasets):
		parser.error(
			f'-F/--families count ({len(args.families)}) must match the '
			f'number of datasets ({len(datasets)})')
	user_families = (
		[split_families(value) for value in args.families]
		if args.families is not None
		else [None] * len(datasets)
	)

	image_formats = args.formats if args.formats else ["png"]
	multi = bool(args.dataset)
	dataset_specs = []
	for (label, input_dir, group_table_path), fam_list in zip(datasets, user_families):
		out_prefix = f'{args.out_prefix}_{label}' if multi else args.out_prefix

		group_rows = read_group_table(group_table_path)
		if not group_rows:
			raise ValueError('No valid rows in group table.')
		sample_records = []
		pooled_family_rows: Dict[str, int] = defaultdict(int)
		for sample, group in group_rows:
			input_file = find_input_file(input_dir, sample, args.suffix)
			metrics = compute_canonical_metrics(input_file)
			for family, count in metrics['family_rows'].items():
				pooled_family_rows[family] += count
			sample_records.append({
				'sample': sample,
				'group': group,
				'metrics': metrics,
			})

		families = fam_list or resolve_default_families(pooled_family_rows)
		# Families absent from this dataset are skipped for this dataset.
		families = [f for f in families if pooled_family_rows.get(f, 0) > 0]
		for record in sample_records:
			metrics = record['metrics']
			record['fam'] = {
				family: {
					'five_rows': metrics['family_rows'].get(family, 0),
					'five_per1000': per_thousand(
						metrics['family_rows'].get(family, 0),
						metrics['total_tx']),
					'five_tpm_pct': percent_share(
						metrics['family_tpm'].get(family, 0.0),
						metrics['total_tpm']),
				}
				for family in families
			}

		canonical_rows = []
		for record in sample_records:
			m = record['metrics']
			canonical_rows.append({
				'sample': record['sample'],
				'group': record['group'],
				'total_tx': str(m['total_tx']),
				'five_any': str(m['five_any']),
				'three_any': str(m['three_any']),
				'end_any': str(m['end_any']),
				'internal_any': str(m['internal_any']),
				'any_pos': str(m['any_pos']),
				'total_tpm': fmt_float(m['total_tpm']),
				'five_per1000': fmt_float(m['five_per1000']),
				'three_per1000': fmt_float(m['three_per1000']),
				'end_per1000': fmt_float(m['end_per1000']),
				'internal_per1000': fmt_float(m['internal_per1000']),
				'any_per1000': fmt_float(m['any_per1000']),
				'five_tpm_pct': fmt_float(m['five_tpm_pct']),
				'three_tpm_pct': fmt_float(m['three_tpm_pct']),
				'internal_tpm_pct': fmt_float(m['internal_tpm_pct']),
				'five_per1000_tpm1': fmt_float(m['five_per1000_tpm1']),
				'five_tpm_pct_tpm1': fmt_float(m['five_tpm_pct_tpm1']),
			})
		write_summary(f'{out_prefix}_canonical_metrics.tsv',
					  canonical_rows, CANONICAL_HEADER)

		family_rows_out = []
		for record in sample_records:
			for family in families:
				fam = record['fam'][family]
				family_rows_out.append({
					'sample': record['sample'],
					'group': record['group'],
					'family': family,
					'five_rows': str(fam['five_rows']),
					'five_per1000': fmt_float(fam['five_per1000']),
					'five_tpm_pct': fmt_float(fam['five_tpm_pct']),
				})
		write_summary(f'{out_prefix}_family_metrics.tsv',
					  family_rows_out, FAMILY_HEADER)

		run_legacy_pipeline(
			input_dir=input_dir,
			group_table_path=group_table_path,
			out_prefix=out_prefix,
			suffix=args.suffix,
			require_te=args.require_te,
			te_type_top=args.te_type_top,
			no_plot=args.no_plot,
			no_group_plot=args.no_group_plot,
			image_formats=image_formats,
			dpi=args.dpi,
		)

		# Group order: first appearance in the group table.
		groups = list(OrderedDict(
			(group, None) for _, group in group_rows).keys())
		dataset_specs.append({
			'label': label,
			'groups': groups,
			'families': families,
			'samples': sample_records,
		})

	if not args.no_plot:
		plot_structure_figure(
			f'{args.out_prefix}_structure',
			dataset_specs,
			image_formats=image_formats,
			dpi=args.dpi,
		)


if __name__ == '__main__':
	main()
