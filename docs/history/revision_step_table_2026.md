# Revision analyses

Every analysis added or redone for the revision. Each step has a **script** (`scripts/`, the tested code), a **SLURM file** (`slurm/`), an **executed notebook** (`notebooks/`, shows the outputs) and writes to `results/<step>/` and `figures/<step>/`. The project-wide map, including the original analyses, is `../README.md`.

## Run

```bash
bash run_all.sh            # all steps on SLURM, in dependency order
bash run_all.sh outputs    # only figures, report, deck, panels page, notebooks, PDF audit
DRY=1 bash run_all.sh      # print the sbatch commands
```

A single light step: `sbatch -J name slurm/run_py.sbatch scripts/<step>.py` (set `ENV=deck` for steps 15 and 99).

Shared code: `analysis/_shared/common.py` (paths, metadata loader, unit table, BH) and `analysis/_shared/style.py` (font, palettes, editable-PDF saving).

## Steps

| step | script(s) | SLURM | notebook | results | reviewer comments |
|---|---|---|---|---|---|
| 01 metadata, Extended Data Table 1, age | `01_metadata_covariates.py` | run_py | `01` | `results/01_metadata` | R1.1–1.4, R1.10, R1.18, R3 |
| 02 per-cell UPR/Reactive module scores | `02_cell_module_scores.py` | `02_*.sbatch` | `02` | `results/02_cell_scores` | R1.11, R1.13 |
| 03 donor × region classification (11 schemes, consensus) | `03_donor_classification_robustness.py` | `03_*.sbatch` | `03` | `results/03_classification` | R1.8, R1.13, R3 |
| 04 sensitivity analyses, v1 comparison | `04_group_sensitivity_and_v1_comparison.py` | run_py | `04` | `results/04_group_sensitivity` | R1.2–1.4, R1.18, R3 |
| 05 DE: inputs, MAST + edgeR, pseudobulk, summary | `05a_*.py`, `05b_mast_edger.R`, `05d_edger_pseudobulk.R`, `05c_summarise_de.py` | `05a`, `05b` array, `05d` array | `05` | `results/05_de` | R1.9, R3 |
| 06 external cohorts: build, score, summary, Fullard null | `06a_*.py`, `06b_*.py`, `06c_*.py` | `06a` array, `06c` | `06` | `results/06_external` | R1.12, R2.4 |
| 07 earlier cross-modality and panel analyses (collected) | `sc_exploration/6–8` | — | `07` | `sc_exploration/results` | R1.6, R1.8, R1.11 |
| 08 composition with BH, DAM, SVZC, lymphocytes, nigral pathology | `08_composition_and_extras.py` | run_py | `08` | `results/08_composition` | R3, R2 minor, R1.10 |
| 09 UPR branch genes, HSPA5 | `09_upr_branch_hspa5.py` | `09` | `09` | `results/09_upr_branch` | R2.2 |
| 12 covariates vs groups (prediction, variance, GEE) | `12_covariates_explain_groups.py` | `12` | (report section A) | `results/12_covariates` | R1.2–1.4, R1.10, R3 |
| 13 PD vs control dilution (edgeR variants, fast MAST) | `13a_*.R`, `13c_mast_fast.R`, `13b_*.py` | `13a` array, `13c` array | (report section B) | `results/13_pd_vs_control` | R1.9 |
| 14 Fullard projection robustness | `14_fullard_projection_robustness.py` | `14` array | (report section C) | `results/14_fullard_projection` | R2.4 |
| 16 module consistency before projection; random-gene-set nulls | `16_*.py`, `16b_random_geneset_nulls.py` | `16`, `16b` arrays | (report section D) | `results/16_module_consistency` | R1.12, R2.4 |
| 17 reproducibility scorecard | `17_reproducibility_scorecard.py` | run_py | (report section E) | `results/17_reproducibility` | R1.12, R2.4 |
| 19 Braak columns (metadata v2), Xenium sources of variation | `19_braak_columns.py`, `19b_*.py` | run_py | `19` | `results/19_braak` | R1.4, R1.10, R3 |
| 20 amyloid (Thal) and the programmes: donor tests, expression vs amyloid (edgeR, camera) | `20_amyloid_thal.py`, `20b_amyloid_edger.R`, `20c_amyloid_summary.py` | run_py, `20b` array | (report section G) | `results/20_amyloid` | R1.3, R3 (co-pathology) |
| 22 amyloid DE genome-wide (regions pooled, limma-voom, donor blocking) + volcano and GSEA prerank | `22_amyloid_de_limma.R`, `22b_amyloid_de_plots.py` | `22` array, run_py | (report section G) | `results/20_amyloid/limma` | R1.3 |
| 23 amyloid genes vs Reactive-program genes (modules, AR2/M1 markers, program DEGs, genome-wide correlation, leading edge) | `23_amyloid_vs_reactive_genes.py` | run_py (128 GB) | (report section G) | `results/20_amyloid` | R1.3 |
| 24 LB Braak stage contrasts: control LB evaluation, PD Braak 3 vs 4–5 and vs LB-0 controls (composition, donor groups, program scores), limma-voom DE, top genes + GSEA prerank (Hallmark, program modules), figure F31 | `24_braak_stage_contrasts.py`, `24b_braak_stage_de.R`, `24d_braak_stage_genes.py`, `24c_braak_stage_figure.py` | run_py, `24b` array | (report section F) | `results/24_braak_stage` | R1.4 |
| 26 Xenium panel sufficiency: per-population classifiers (all genes vs panel vs random sets; nuclei or donors held out), per-sample fraction recovery, panel-only module scores, marker coverage; snRNA-seq → Xenium transfer (classifier; Harmony integration + kNN) vs the independent Xenium annotation; figure F32 | `26a_panel_sufficiency_snrna.py`, `26b_panel_transfer_xenium.py`, `26c_panel_sufficiency_figure.py` | run_py | (Response Figure 7) | `results/26_panel_sufficiency` | R1.6 |
| 29 annotation quality and benchmark (astrocytes, microglia): silhouette, clusterboot-style stability (20 × 80% subsamples, Leiden), donor presence, reference benchmark vs Martirosyan PD nigra atlas and Siletti striatum (label transfer, signature scoring both ways); figure F35 | `29a_cluster_stability.py`, `29b_reference_benchmark.py`, `29c_annotation_benchmark_figure.py` | run_py | (Response Figure 21) | `results/29_annotation_benchmark` | R1.11 |
| 21 ventricle niche: could caudate UPR/MH_HSP calls come from ventricle-adjacent tissue? (snRNA ventricle content; Xenium lateral-ventricle vs grey matter) | `21_ventricle_niche.py` | run_py (96 GB) | (report section H) | `results/21_ventricle` | R1.8, R2 minor 2 |
| 27 spatial multipanel for R1.7 (Response Figure 9): whole-section map + ROI per sample; cell class, microglia and astrocyte subtypes, marker genes; five candidate sample/gene sets | `27a_spatial_prepare.py` (cache, 120 GB), `27_spatial_multipanel.py` | `sbatch --mem=120G -J s27a slurm/run_py.sbatch analysis/14_spatial_maps_and_domains/27a_spatial_prepare.py`, then `sbatch -J s27 slurm/run_py.sbatch analysis/14_spatial_maps_and_domains/27_spatial_multipanel.py` (not in `run_all.sh`) | — | `results/27_spatial_multipanel`, `figures/27_spatial_multipanel` | R1.7 |
| 28 batch vs donor biology in the snRNA-seq subtype frequencies (within-Batch ranges, Batch and brain-bank tests, cross-Batch donors, donor concentration) | `28_batch_vs_donor_composition.py` | run_py | — | `results/28_batch_checks`, `figures/28_batch_checks` | R1.8 |
| 10 report figures F01–F22 | `10_report_figures.py` | run_py | — | `figures/10_report` | all |
| 11 HTML report | `11_build_report_html.py` | run_py | — | `reports/REVISION_REPORT.html` | all |
| 15 highlights deck (PDF/PPTX) | `15_build_deck.py` | run_py (`ENV=deck`) | — | `reports/revision_highlights.*` | — |
| 18 response panels page | `18_build_response_panels_html.py` (+ template) | run_py | — | `reports/response_panels.html` | all |
| 25 assembled Response Figures (Google Doc numbering; panels placed as vector, letters A, B, … continuous; composition in `SPEC`) | `25_assemble_response_figures.py` | run_py (`ENV=deck`) | — | `figures/response_figures/` | all |
| 99 PDF audit (editable text, manuscript font) | `99_check_figure_pdfs.py` | run_py (`ENV=deck`) | — | `results/99_figure_checks` | — |

Step numbers 07, 11 and 18 have no computation of their own; 05/13 depend on 03, 14/16 on 06a, the outputs (10, 11, 15, 18, notebooks, 99) on everything.

## Records

- `reports/REVISION_REPORT.md` / `.html`: results by reviewer comment.
- `reports/CHANGELOG.md`: every change relative to the original workflow.
- Original code as submitted: `../_snapshot_original_code_2026-10-13/`.
- Logs: `logs/`.
