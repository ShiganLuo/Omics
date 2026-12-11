# scRNAseq python utilities

## umap_layout_adjust.py

Per-cell-type cosmetic UMAP layout adjustment for annotated scRNA-seq h5ad
files: separates chimeric populations or joins split populations by applying
per-label coordinate transforms to `obsm[umap_key]`, writes the h5ad back
(data layer, dated backup + atomic replace, provenance in
`uns["umap_layout_adjust"]`), and optionally refreshes the plain UMAP report
figures through the scanpy module's own generator
(`modules/scanpy/bin/plot.py`).

Spec JSON: `label_column`, `umap_key`, and `operations` — one entry per
population with `method` = `tanh` (compact bounded island), `blob`
(Gaussian-copula rank reshape → one unimodal cluster, idempotent), or
`shift` (rigid translation). Dataset-identity values (labels, targets) live
in the spec file, never in code.

Marker-panel and evidence UMAPs are NOT regenerated here — run
`modules/scanpy/bin/scRNAseq.py reannotate` afterwards (it re-renders
annotation-derived outputs only; labels unchanged means the h5ad is not
touched).

Options: `-i` input h5ad, `-s` spec JSON, `-o` write target (default
in-place), `-c` label column, `-u` obsm key, `-p` plot.py path (enables
figure refresh), `-d` plot dir, `-k` cluster key, `-S` sample key,
`-a` annotation columns, `-n` dry run, `--no-backup`, `-l` log file.

Example:
```bash
apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \
  python umap_layout_adjust.py \
  -i /data/16T/luosg/output/luancao_mouse/scRNAseq/common/5_combine_h5ad/Intestine/Intestine_scTE_auto.h5ad \
  -s /data/16T/luosg/output/luancao_mouse/scRNAseq/common/5_combine_h5ad/Intestine/Intestine_scTE_auto_reports/plot/scripts/umap_layout_spec.json \
  -p /data/16T/luosg/workflow/Omics/modules/scanpy/bin/plot.py \
  -d /data/16T/luosg/output/luancao_mouse/scRNAseq/common/5_combine_h5ad/Intestine/Intestine_scTE_auto_reports/plot
```

Caveat: `tanh`/`shift` are not idempotent — run against the original
coordinates (restore the dated backup before re-applying). `blob` is
rank-based and idempotent.

## h5ad_annot_io.py

Library of readers and identity scorers shared by the adjudication tools.
`read_str`/`read_obs` decode every h5ad string-column layout (plain dataset,
categorical `{categories, codes}`, nullable `{values, mask}`);
`GeneSpace(path, layer="raw"|"counts")` extracts per-gene cell values with
the CORRECT var pairing (`raw/X` ↔ `raw/var`, `layers/counts` ↔ `var` —
mixing pairs silently scrambles gene lookups) and scores gene sets in three
modes (`mean_log` for within-set block contrasts, `clipped_z` for
single-cell scoring, `p95` for block-level dropout-neutral contrasts).

Pitfalls baked into the design: `raw/X` is already log-normalized (never
re-transform), cross-set argmax on `mean_log` is invalid (baseline
abundance dominates), and single-cell marker classification on snRNA data
tops out around 0.8 accuracy — adjudicate coherent blocks, not individual
cells.

## cluster_identity_adjudication.py

Block-level identity audit (`audit`) and adjudication (`adjudicate`) for
clusters contaminated by the kNN merge-basin effect (foreign cell blocks
sitting in another cluster's UMAP territory). Detects DBSCAN components per
cluster, tabulates per-block marker evidence and outside-kNN votes, and in
`adjudicate` mode reassigns blocks whose own-marker mean drops below
`-t` x core level (default 0.6) to their outside-kNN majority, keeping
leiden / cell_type / llm_label in sync. Writes a dated backup plus
provenance in `uns["cluster_identity_adjudication"]`; `-n` dry-run
reports the plan only.

Markers JSON: `{"<label>": ["gene", ...]}` with labels spelled as in the
label column; `--treat-as-one "A,B,C"` pools several labels (e.g. myofiber
subtypes) into one identity group so no inter-subtype churn happens.

Options: `-i` h5ad, `-m` markers JSON, `-C` cluster column, `-c` label
column, `-u` umap key, `-g` layer, `-e` DBSCAN radius, `-b` min block size,
`-1` treat-as-one, `-t` core threshold (adjudicate), `-o` output, `-n`
dry-run, `--no-backup`, `-p` plot.py path + `-d` plot dir (refresh plain
UMAPs), `-a` annotation columns, `-l` log file.

Marker panels and DEG figures are NOT regenerated here — run
`modules/scanpy/bin/scRNAseq.py reannotate` afterwards.

Example (Muscle, audited then adjudicated 2026-12-10):
```bash
apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \
  python cluster_identity_adjudication.py audit \
  -i /data/16T/luosg/output/luancao_mouse/scRNAseq/common/5_combine_h5ad/Muscle/Muscle_scTE_auto.h5ad \
  -m muscle_markers.json -C leiden -c cell_type \
  -1 "Mature myofiber,Slow TypeI myofiber,Fast TypeII myofiber"
```

## knn_basin_sweep.py

Sweeps `n_neighbors` x `resolution` on the stored `obsm[X_pca_harmony]` with
engine-identical leiden (`flavor="igraph", n_iterations=2, directed=False`)
and scores each combination by the purity of the cluster containing a
marker-defined truth population (`-T` truth genes, `-B` shared bridge genes
that truth cells must score below `--bg-max` on). Use before re-running an
LLM annotation pass: absorption is basin-shaped (observed 40..550 foreign
cells across the grid), so pick a parameter inside a WIDE clean plateau,
not a single clean point.

Output TSV: `n_neighbors resolution n_clusters truth_n cluster_n purity
recall absorbed`; the best row (max purity, then min absorbed) is logged.

Example (Muscle adipocyte island):
```bash
apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \
  python knn_basin_sweep.py \
  -i /data/16T/luosg/output/luancao_mouse/scRNAseq/common/5_combine_h5ad/Muscle/Muscle_scTE_auto.h5ad \
  -T Plin1,Cidec,Pck1,Cyp2e1,Cfd -B Ttn,Myh4,Acta1,Ckm,Myl1 \
  -k 15,30,50 -r 0.5,0.65,0.8,1.0 -o muscle_basin_sweep.tsv
```
