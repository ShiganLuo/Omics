# TRA Breakpoint Motif Mining — Methods (stage 4-7)

Companion to `tra_bp_motif.py` + `tra_bp_motif_figures.py`; continues the
`tra_te_analysis.py` evidence funnel (T0-T3) with a breakpoint-sequence layer:
background composition, motif enrichment, junction microhomology, and per-event
mechanism calls.

## Inputs

| input | path (as run) | role |
|---|---|---|
| events | `.../youth_vs_aged/tra_te/tra_events_annotated.tsv` | 143 TRA events + TE annotation (from `sv_tra_te.sh`) |
| homology | `.../youth_vs_aged/tra_te/stage3_homology.tsv` | NAHR tier (blastn ident/HSP per event) |
| reference | `/data/16T/Database/Reference/mulatta/NCBI/Mmul_T2T/GCF_049350105.2_T2T-MMU8v2.0_genomic.fa` (+`.fai`) | window extraction (fai random access, no pysam) |
| TE BED | `.../Mmul_T2T/rheMac10_rmsk_TE.lifted.bed` (cols 1-4,7,8) | TE-context matching + TE class labels |
| telocen BED | `.../Mmul_T2T.telocen_regions.bed` | telomere/centromere context |
| sample VCFs | `variation/germline_sv/<sample>/<sample>.sv.vcf.gz` | recover BND join form (merged VCF lost STRANDS) |
| motif lib | `bp_motif/motif_lib/*.motif` | HOMER-format PWMs (ctcf, ctcf-mys, yy1, sp1, nrf1, e2f1, ap1, cmyc, ets1, usf1), snapshotted from `/data/16T/Database/env/homer/homer.sif` |

## Design

1. **Breakpoint clusters.** 286 breakpoints of 143 events are clustered within
   500 bp per chromosome (246 clusters) so near-duplicate calls (SURVIVOR
   CIPOS ±109) do not pseudo-replicate the enrichment tests. Window = ±250 bp
   (501 bp) around each cluster representative; windows <60% of full length
   (chromosome ends) are dropped.
2. **Two backgrounds**, K=10 windows per representative, positions >=10 kb from
   any of the 286 breakpoints:
   - `bg_uniform`: random position, chromosome drawn proportional to its
     length (total enrichment view);
   - `bg_matched`: same chromosome, same TE-context (in-TE vs non-TE at the
     exact position), window GC within ±5 pp (`gc_tol`) and window CpG O/E
     within ±0.05 (`cpg_tol`, `Params.sv.tra_bp_motif.cpg_tol`) of the
     breakpoint window (residual enrichment view; controls GC, CpG
     composition and generic TE membership — NOT for TE family; see the
     strata check below). Rejection caps at 5000 tries per cluster and keeps
     the closest rejected candidate when short.
3. **Composition** (stage4): GC, CpG O/E, max homopolymer, max mono/di/tri/tetra
   tandem run, purine-tract length, max AT fraction in any 30 bp —
   Mann-Whitney U vs each background.
4. **Structural motifs** (stage5a), presence per window:
   - G4: `(G{3,}N{1,7}){3}G{3,}` and the C-rich mirror;
   - L1 endonuclease consensus `TTTT/AA` — strict `TTTTAA|TTAAAA`, relaxed
     `TTTTA|TAAAA`;
   - Z-DNA: `(CG){4,}` or `(CA){5,}|(TG){5,}`;
   - inverted repeats: exact 8-mer seed whose downstream partner is its reverse
     complement with 0-12 bp spacer, exact outward extension (stem >=8 bp);
   - direct repeats: same seed with 1-20 bp spacer;
   - AG-mirror `(AG|GA){6,}` (H-DNA substrate), poly-A/T `A{10,}|T{10,}`,
     telomere repeats `TTAGGG|CCCTAA` (single and x2 tandem).
5. **TF PWMs** (stage5b): HOMER `.motif` matrices scanned both strands,
   log-odds vs uniform background, hit = best score >= 0.8 x max_score (the
   `motif_scan.py` convention).
6. **k-mers** (stage5c): canonical (strand-merged) 6-mer occurrence counts,
   Fisher exact on counts vs matched background, BH-FDR.
7. **Junction microhomology** (stage7): 40 bp reference flanks x/y (left/right
   of bp1) and u/v (bp2); the four BND join geometries
   A `t[p[` = x|v, B `t]p]` = x|rc(u), C `]p]t` = u|y, D `[p[t` = rc(v)|y;
   per-geometry longest suffix-prefix overlap (<=30 bp). The called geometry is
   taken from the per-sample BND ALT (matched within 200 bp on both mates);
   records without a sample match default to A and are flagged
   `merged_default`. Null: one matched-background position pair per event
   (same two clusters' matched sets), max over the four geometries.
8. **Mechanism call** (priority order): `TE-NAHR` if stage-3 blastn ident >=90%
   and HSP >=100 bp; else `microhomology-altEJ` if called-join MH >=4 bp; else
   `short-MH` (2-3 bp); else `blunt-NHEJ-like` (<=1 bp). Structural tags (G4 /
   Z-DNA / AG-mirror / telomere repeat / L1 EN at either breakpoint) are
   recorded separately; they are not used in the call.
9. **Stratified checks**: motif presence in NAHR vs non-NAHR clusters
   (`stage5_stratified.tsv`), and — via `windows_all.tsv` (per-window features +
   TE class + TF hits) — within TE-class strata (confound check for family
   composition).

## Group strata (in-place, no separate output directories)

Per-event/per-breakpoint tables already carry the event `grp` column
(control-label, experimental-label, shared). Enrichment/composition are also
computed in-place for three disjoint cluster groups, mirroring the MEI
analysis layout:
- `<control_label>_specific`: clusters whose member breakpoints all belong to
  control-specific events;
- `<experimental_label>_specific`: same for experimental-specific events;
- `shared`: clusters containing a shared event;
- `mixed` (both specific labels in one cluster) is reported in
  `breakpoints.tsv`/`windows_all.tsv` but excluded from the three strata.

Matched/uniform background windows inherit the group of their source cluster,
so each stratum is tested against its own GC+TE-matched background.
Additional outputs (same directory):
`stage4_composition_by_group.tsv`, `stage5_motif_enrichment_by_group.tsv`
(contains an `all` row + one row per group, columns `n_bp`/`n_bg_*` added),
`stage6_kmer_by_group.tsv`; `figs/motif_enrichment.png` is now a
rows=structural/TF x columns=pooled/control-specific/experimental-specific/
shared panel grid. Analogously `tra_te` adds
`stage1_enrichment_by_group.tsv`, `stage2_family_pairs_by_group.tsv`, and
`figs/stage1_enrichment.png` / `figs/stage2_family_pairs.png` show the three
strata next to the pooled result.

## Statistics

Primary test is window-level presence with a **cluster-stratified
Mantel-Haenszel test** (`cmh_or_bg_matched`, `cmh_ci_low/high_matched`,
`cmh_p_bg_matched`, `cmh_fdr_bg_matched`; Robins-Breslow-Greenland CI):
every breakpoint cluster contributes its 1 breakpoint window against its own
K background windows, so the K background windows drawn per cluster are NOT
counted as independent replicates. Plain window-level Fisher exact
(two-sided, Woolf CI; `or_bg_matched`/`p_bg_matched`/`fdr_bg_matched`) is kept
alongside as a descriptive rate comparison but is anti-conservative because it
pools the K background windows per cluster. BH-FDR is computed per background
and per test over the 22 motifs; composition via Mann-Whitney U; k-mers via
count-level Fisher (still window-pooled, not cluster-stratified). All p-values
are exploratory (n=143 events).

## Key numbers (run 2026-12-27, seed 42, cpg_tol 0.05)

- 143 events -> 286 breakpoints -> 246 clusters; backgrounds 2395 matched /
  2460 uniform windows (matched GC 0.433 vs bp 0.436; CpG O/E 0.336 vs 0.355,
  p=0.35; both matched within the ±0.05 tolerances except 65 fallback windows).
- Composition: CpG O/E 0.355 vs 0.336 matched (ns, p=0.35) vs 0.237 uniform
  (p=2.6e-21); GC 0.436 vs 0.433 (ns); homopolymer/tandem/purine/AT-rich: ns.
- Motifs (matched bg, cluster-stratified CMH): G4 C-rich OR 3.56 (15/19 vs 58,
  FDR 8.2e-5); G4 G-rich OR 2.33 (FDR 0.024). poly-A/T depleted (OR 0.68,
  p=0.021, FDR 0.11). E2F1 PWM OR 2.50 (8 vs 31 window hits, p=0.013,
  FDR 0.093 — nominal only after CpG matching); window-level Fisher would
  give E2F1 OR 2.56 (FDR 0.16). L1 EN (strict and relaxed), Z-DNA,
  inverted/direct repeats, telomere repeats, CTCF, YY1, Sp1, NRF1, c-Myc,
  AP-1, ETS1, USF1: not significant. (Pre-2026-12-27 run, GC/TE-only matched
  background: E2F1 OR 9.65 FDR 4.6e-4, G4 C-rich OR 3.70 — the drop is the
  CpG-matching effect, see the CpG O/E stratification of that run: OR
  3.70 -> 2.71 for G4 C-rich and 9.65 -> 2.47 for E2F1.)
- By group (CMH, own matched background): youth_specific G4 C-rich OR 4.37
  (13/132 vs 27/1290, FDR 3.9e-4), E2F1 OR 3.02 (6/132, p=0.0084, FDR 0.089);
  aged_specific none (G4 C-rich OR 1.99, p=0.21; E2F1 OR 1.22, p=0.85);
  shared none (n=16).
- TE-stratified confound check (`verify_te_strata.tsv`, `windows_all.tsv`):
  G4 C-rich and G4 G-rich survive inside the non-TE stratum (11/118 vs
  36/1130, OR 3.1, p=0.003; 10/118 vs 35/1130, OR 2.9, p=0.007) and are ns
  within LTR/LINE/SINE at this n; E2F1 is enriched only in the LTR stratum
  (5/62 vs 2/187, p=0.012; nonTE 3/118 vs 8/1130, p=0.077).
- Junction MH >=4 bp: 2/143 observed vs 0/143 null (Fisher p=0.50) — bulk
  repair is homology-free.
- Mechanism: TE-NAHR 19, microhomology-altEJ 2, short-MH 2, blunt-NHEJ-like
  120. Join forms (recovered from sample BNDs): t[p[ 71, t]p] 72.
- HOMER de novo + known enrichment (`sv_tra_bp_motif_homer`, bg = matched windows,
  `homer/`, run 2026-12-27 on the CpG-matched background, bp n=246): top known
  matches E2A/near-PU.1 E-box (`NVCACCTGBN`, 116/246 vs 141.8/246 expected,
  p=1e-23), NGA4 `TKNTCAGGTG`, ZNF416 `WDNCTGGGCA`, GLIS3 `CTCCCTGGGAGGCCN`,
  poly-T `TTTTTTTTTT`, KLF1 `VDGGGYGGGGCY`, EBF1, ZEB1, TATA-box, Sp2, Ptf1a;
  de novo top 10-mers `CTGGGCTCAG`, `CTTTCCAGGT`, `GCRKGGGACC`, `TYVTCCTGCT`
  (all C/T-rich, CpG-containing), 8-mer `TCCCAGCC`, `AGGGGAAC`, `CTGGGCTC`,
  `GGCWGCAG`; 6-mer `CTCTGG`, `CTCCCA`, `GGCAGG`, `CTCCTG` — promoter/GC-rich
  signature, consistent with the PWM layer (E-box/E2F/GC-rich; no G4 motif in
  the top known list).

## Rerun

Module rules in `modules/sv/sv.smk` (wired into the Fiberseq and PacVar
subworkflows): `sv_tra_bp_motif` (engines stage 4-7; derives every input
from config — tra_te products, `genome.fasta`/`repeat_bed`/`telocen_bed`,
per-sample VCFs via `vcf_dir`+`vcf_suffix`, motif library
`modules/sv/assets/motif_lib`), `sv_tra_bp_motif_strata`
(`verify_te_strata.py`), `sv_tra_bp_motif_homer` (`findMotifs.pl` in the
HOMER SIF, `container: sif("homer.yaml")`) and `sv_tra_bp_motif_figures`
(motif_enrichment/composition_kmer/mechanism/context + `bp_motif.done` marker). Knobs live under
`Params.sv.tra_bp_motif`. Review copies of the standalone scripts live in
`<outdir>/scripts/`; the repo files in `modules/sv/bin/utils/` are the
canonical maintained versions. Individual stages are the commands recorded
in the rule receipts (`{outdir}/{comp}/sv_tra_bp_motif_*.sh`).

## Limitations

- Junction sequence is NOT assembled (pbsv BND records carry no SVINSSEQ);
  microhomology is a reference-flank proxy for the junction overlap. Definitive
  junction evidence needs per-event read-level assembly (HiFi/fiber).
- `bg_matched` controls GC + CpG O/E + TE membership but not TE family
  (residual: family-level confounding cannot be fully excluded with n=246
  windows) and not promoter/TSS, mappability or telomere/centromere context.
  k-mer counts are still window-pooled (no cluster stratification); the
  22-motif list is fixed a priori (unbiased layers: 6-mer scan and HOMER de
  novo, `homer/knownResults.txt` + `homerResults/`).
- TF PWMs come from human/mouse HOMER matrices; a hit is a sequence-similarity
  call, not binding evidence. E2F1 hits are 8 windows — candidate level;
  after CpG matching + cluster-stratified test the pooled E2F1 signal is only
  nominal (CMH p=0.013, FDR 0.093).
- 1v1 design (one young, one aged individual): group labels indicate presence
  per individual, not group biology; "shared" events may include germline
  polymorphism or recurrent caller artifacts.
- The called-join form is recovered for 143/143 events from sample BNDs within
  200 bp, but coordinates between caller and SURVIVOR merge can differ by up to
  the CIPOS window.
