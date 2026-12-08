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
