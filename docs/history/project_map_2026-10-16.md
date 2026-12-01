# PD striatum — glial multicellular programs (Barba-Reyes, Marco Salas et al.; preprint doi:10.21203/rs.3.rs-9520754/v1)

This folder holds the code for the whole project. The original submission analyses live in `sc_exploration/`, `st_exploration/` and `ngs_exploration/`; everything added for the revision lives in `revision/`. This file is the map: it lists every analysis in the order it has to run, from data to figures, and says which analyses the revision replaced.

## Where things are

| path | content |
|---|---|
| `Human_Samples_Combined_Metadata_v2.xlsx` | Donor metadata, 110 donors (`In original 56-donor cohort` = study cohort). Provenance: `Metadata_consolidation_methods.pdf`. Use `LBD Braak` / `NFT Braak`; the legacy `Braak Stage` column is deprecated. Older sheets: `_deprecated_metadata/`. |
| `/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/` | Data: snRNA-seq glia objects (`complete_glia_with_patient_groups.h5ad`, `Glia_OBS_1125_v2.csv`), Xenium objects, snRNA Hotspot modules (`modules_sc/`), Fullard multi-region atlas (`multiregion_sc/`), external datasets (`external_validation/`). |
| `sc_exploration/` | snRNA-seq downstream notebooks of the original submission, plus scripts 6–8 (panel and cross-modality checks). SLURM logs in `sc_exploration/logs/`. `sc_exploration/juanma_original_code/` holds Juanma's original preprocessing/subclustering/analysis notebooks as received. |
| `st_exploration/PD_striatal_xenium/` | Xenium analysis repository (git; public as github.com/Moldia/PD_striatal_xenium). Its own README describes notebooks 1–6. |
| `st_exploration/dep_spatial/` | Superseded earlier versions of the Xenium sample-representation notebooks. Do not use. |
| `ngs_exploration/` | Exploratory scoring of the programs in bulk RNA-seq (GSE68719); not in the manuscript. |
| `xenium_panel/` | Final 366-gene Xenium panel. |
| `revision/` | All revision analyses: `scripts/` → `results/` → `figures/`, executed `notebooks/`, `reports/`, `slurm/`. One command re-runs everything (`run_all.sh`). See `docs/history/revision_step_table_2026.md`. |
| `_snapshot_original_code_2026-10-13/` | Read-only copy of all code as submitted (with md5 list). |

Environments: `~/miniconda3/envs/rapids_singlecell` (Python: scanpy, patpy), `~/.local/share/mamba/envs/mast_rev` (R: MAST, edgeR, lme4), `~/.local/share/mamba/envs/deck_rev` (pymupdf, python-pptx), `st_exploration/PD_striatal_xenium/env/*.yml` (NicheCompass, patpy).

## Analysis pipeline (run in this order)

Status: **current** = used as is · **revised** = replaced by the revision analysis named in the last column · **support** = checks cited in the rebuttal · **external** = code not in this folder.

| # | step | code | manuscript | status / revision replacement |
|---|---|---|---|---|
| 1 | snRNA-seq: QC, doublets, glial subclustering and annotation, plus Juanma's downstream notebooks (CLR composition, DEG, KEGG PD, Hotspot scores, pySCENIC, LIANA, Braak) | `sc_exploration/juanma_original_code/` (received 2026-10-16, unmodified; see its README). Cell Ranger, whole-dataset Harmony/annotation and the Hotspot run itself are not included | Fig. 1B–D, 2, 3, Ext. Fig. 3 | partly external |
| 2 | Xenium: format, QC, clustering, annotation, interneurons | `st_exploration/PD_striatal_xenium/notebooks/1_formatting_and_clustering/1_1–1_3` | Fig. 1E, Ext. Fig. 2 | current |
| 3 | Xenium Hotspot modules | `…/2_module_analysis_hotspot/2_Hotspots_analysis_all_cells.ipynb` | Ext. Fig. 3 | current |
| 4 | Spatial domains (NicheCompass) and refinement | `…/notebooks/3_NicheCompass.py`, `…/nf-core/`, `…/4_integration_of_analysis/3_1–3_3` | Fig. 1F–G | current |
| 5 | Xenium cell-type DEG, DEG by domain, scCODA, astro/microglia subclustering, Moran's I | `…/4_integration_of_analysis/3_Cell type_specific DEG`, `7_`, `8_`, `9_`; `…/5_1` | Fig. 2B–C/I, 3B–C/I | current (Moran's I scope reworded) |
| 6 | Xenium donor groups (GloScope sample representation) | `…/5_patient_representation_&_visualization/5_0_sample_rep_patpy.ipynb` | Fig. 4A–C | current; sources-of-variation panel revised → `revision/scripts/19b` |
| 7 | Xenium group DE and module DEG | `…/5_1`, `…/5_2` | Fig. 4D–E | current |
| 8 | snRNA donor groups (AR1/AR2 > 10%) | `analysis/06_donor_stratification/0_patient_stratification.ipynb` | Fig. 4F, Ext. Fig. 5 | revised → `revision/scripts/03` (donor × region, 11 schemes, consensus) |
| 9 | Group-vs-PD DE (Wilcoxon), tiers, Venn/UpSet, GO | `analysis/07_differential_expression/1_deg_between_patient_groups-Copy1.ipynb` | Fig. 2F–G, 3H, 4G–I, Ext. Fig. 6 | revised → `revision/scripts/05*`, `13*` (pseudobulk, MAST with donor effect) |
| 10 | Composition PD vs control (CLR + MWU) | Juanma (email 2026-01-28) | Fig. 2D, 3D | revised → `revision/scripts/08` (BH stated) |
| 11 | Braak LB staging, LB density correlation | Juanma | Fig. 1D, 5A–B, Ext. Fig. 5B | revised → `revision/scripts/19` (LBD Braak; legacy column deprecated) |
| 12 | Multi-region projection (Fullard) | `analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb` | Fig. 5C–G | revised → `revision/scripts/06*`, `14`, `16*`, `17` (m22, coherence before projection, random-gene-set nulls) |
| 13 | snRNA vs Xenium module matching | `analysis/05_gene_modules/2_module_matching_sc_st.ipynb` | Ext. Fig. 3 | current |
| 14 | Cell-type matching to Siletti / Martirosyan | `sc_exploration/4_match_celltypes_with_*.ipynb` | — | support (R1.11) |
| 15 | Caudate vs putamen DEG (controls) | `analysis/07_differential_expression/5_deg_striatum_vs_caudate.ipynb` | — | support |
| 16 | Xenium panel sufficiency, silhouettes, signature concordance, composition divergence | `sc_exploration/6*_run.py`, `7_*`, `8*` (+ `.sbatch`) | — | support (R1.6, R1.8) → collected in `revision/notebooks/07` |
| 17 | snRNA vs Xenium subtype frequency cross-validation | `st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/6_1_*.ipynb` | — | support (R1.8) |
| 18 | Revision analyses 01–19 (metadata, classification, DE, external cohorts, Braak, figures, report) | `revision/` (`bash run_all.sh`) | rebuttal, revised figures | current |

Exploratory and not used in the paper: `sc_exploration/prior_tests/`, `ngs_exploration/`, `st_exploration/PD_striatal_xenium/notebooks/other_analysis/`, `st_exploration/dep_spatial/`.

## Re-running

- Original Xenium steps 2–7: open the notebooks in order (environment per notebook header).
- Original snRNA notebooks 8–17: run in the order of the table; scripts 6–8 via their `.sbatch` from inside `sc_exploration/`.
- Revision (all analyses that the rebuttal cites): `bash run_all.sh` submits every step to SLURM with dependencies; `bash run_all.sh outputs` redraws only figures, report, deck, notebooks and the PDF audit.

## Figure conventions

All revision figures use `analysis/_shared/style.py`:
- **Font:** Arial, embedded from `revision/env/fonts/` (not installed system-wide on the cluster).
- **Editable PDFs:** text saved as text (`pdf.fonttype = 42`), so Illustrator opens labels as words.
- **Colours:** the manuscript palettes, copied verbatim from the original notebooks (subpopulations, populations, donor groups, PD vs control, spatial groups, Fullard regions).
- **Colormaps:** diverging `RdYlBu_r`, sequential `Purples`.

New plotting code should call `apply_style()` and `save_figure()`. `analysis/16_figures_tables_reports/99_check_figure_pdfs.py <folder>` audits PDFs for non-editable (Type 3 or outlined) text and for fonts other than Arial.
