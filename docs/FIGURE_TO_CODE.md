# Figure-to-code map (final revised manuscript)

Panel numbering follows the final revised manuscript: Main Figures 1–6, Extended Data (ED) Figures 1–10 and Supplementary Tables 1–21. Response Figures (RF) 1–32 are those of the point-by-point response to the reviewers. Each panel was matched to the figure file written by the code and traced to the save call in the script.

## How to read this

- **Code** paths are paths in this repository (`analysis/<folder>/<file>`). Items in the Xenium repository (github.com/Moldia/PD_striatal_xenium) are prefixed `[Xenium repo]`.
- **†** after a script name: a copy of the script is also in the Xenium repository, in the matching `notebooks/<topic>/` folder (19b, 21, 26a, 26b, 26c, 27, 27a, 32a, 32c, 44a, 44b, 45, 48, 49a, 49b, 50a, 50b, 53, 56, 60, 63, 64, plus `common.py`, `style.py`).
- **Output file stem**: file under `figures/<step>/` (`.pdf` + `.png`), unless stated otherwise. "orig" = panel from the first analysis round, drawn by the notebook named and kept in the figure files; it is not redrawn by a numbered step.
- **Upstream**: steps (by number) that must run first. Base objects are written in short form:
  - `GLIA_H5AD` = `complete_glia_with_patient_groups.h5ad`, written by `analysis/06_donor_stratification/0_patient_stratification.ipynb` from the QC, clustering and annotation notebooks (`analysis/01_…`, `analysis/03_…`). The object assembly is in `analysis/01_qc_and_object_assembly/loompy_to_anndata.ipynb`. Cell Ranger, the whole-dataset Harmony and the glia extraction are not in any repo.
  - `XEN_DOM` = Xenium AnnData with cell types, Hotspot module scores and NicheCompass domains. The chain is `[Xenium repo] notebooks/1_formatting_and_clustering/1_1 → 1_2 → 1_3` → `2_module_analysis_hotspot/2_Hotspots_analysis_all_cells.ipynb` → `notebooks/3_NicheCompass.py` / `nf-core/` → `4_integration_of_analysis/3_1_domain_annotation_&_annotation_refinement.ipynb`.
  - `XEN_SREP` = GloScope objects (`adata_annotated_for_sample_representation.h5ad`, `adata_srep.h5ad`, `adata_sample.h5ad`), written by `[Xenium repo] notebooks/5_patient_representation_&_visualization/5_0_sample_rep_patpy.ipynb`.
  - `META` = `Human_Samples_Combined_Metadata_v3.xlsx`, written by `analysis/02_donor_metadata/35a_th_metadata.py` on top of the metadata consolidation in `genetics_uk_import/ (restricted, not public) …` (restricted; not in the public repo).
  - `NEUR_MAST` = `inputs/neuronal_mast/MAST_DEGs_neuronal_types.xlsx`, the collaborator's neuronal MAST results. There is no code for it in either repo.
- **Confidence**:
  - **confirmed**: the output file is traced to its save call, and its content matches the panel in the final figure.
  - **likely**: the code that produces the content exists, but there is no save call for the exact panel, or the match was made by content only.
  - **unknown**: no producing code was found.

---

## Main Figure 1. Study design and cellular diversity

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| 1A | Study-design schematic | none (drawn by hand) | Illustrator | – | unknown |
| 1B | snRNA-seq UMAP of glial/non-neuronal classes + class frequencies by condition and region | `analysis/03_subclustering_and_annotation/49b_fig1bc_figure.py`† | `49_fig1bc/F50_fig1b_A_stacked` | 49a (UMAP from `GLIA_H5AD` X_pca) | confirmed |
| 1C | Per class: subpopulations, nuclei/cells, % CN/Pu and LB Braak, snRNA-seq and Xenium | `analysis/03_subclustering_and_annotation/48_fig1d_summary.py`† | `48_fig1d/F49_fig1d_A_original_layout` | 35a (META v3); `GLIA_OBS`; `XEN_DOM` (or `scratch/xenium_obs_min.parquet`) | confirmed |
| 1D | Marker dot plot per cell class | `analysis/03_subclustering_and_annotation/49b_fig1bc_figure.py`† | `49_fig1bc/F51_fig1c_dotplot` | 49a | confirmed |
| 1E | Xenium cell-class composition per replicate | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (crosstabs of the same object; no save call) | orig | `XEN_DOM` | likely |
| 1F | NicheCompass domain composition per replicate (sorted by WM) | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (cell 24, `domain_x_replicate` sorted by WM) | orig | `XEN_DOM` (NicheCompass: `notebooks/3_NicheCompass.py`, `nf-core/`) | likely |
| 1G | Spatial maps (cell class, domains) of four sections | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (`sc.pl.spatial` by domain) | orig | `XEN_DOM` | likely |
| 1H | Cell-class composition of each domain + domain size | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (cells 27/35) | orig | `XEN_DOM` | likely |

## Main Figure 2. Astrocytes

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| 2A left | snRNA-seq astrocyte subtype UMAP | `analysis/03_subclustering_and_annotation/Astrocytes_Clustering_pipeline.ipynb` (+ `Astrocytes_Annotation_pipeline.ipynb` labels) | orig | `QC_full_pipeline.ipynb`; `GLIA_H5AD` | likely |
| 2A middle | % of each subtype per sample, Pu vs CN (box plots; Wilcoxon signed-rank on CLR, BH) | `analysis/04_composition/65_fig2a_3a_region_composition.py` | `65_fig2a_3a_region/F72_fig2a_astro_region_composition` | `GLIA_OBS`, `common.load_metadata` (META) | confirmed |
| 2A right | Astrocyte marker dot plot (z clipped ±2) | `analysis/03_subclustering_and_annotation/51_fig2a_3a_marker_dotplots.py` | `51_fig2a_3a_dotplots/F2A_marker_dotplot_astrocytes` (vertical version) | `GLIA_H5AD` (X); marker genes of ST3 | confirmed |
| 2B | Section D4-CN: domains (top) and astrocyte subtypes (bottom) | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (domains) + `9_subclustering_Astros_microglia.ipynb` (`sc.pl.spatial` of subtypes) | orig | `XEN_DOM` | likely |
| 2C | Astrocyte subtype fraction per domain + domain size | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (cell 28 pattern: subtype × domain normalised by domain totals) | orig | `XEN_DOM` | likely |
| 2D | % astrocyte subtypes in Xenium GM, Pu/CN, control vs PD (box plots; MWU on CLR, BH) | `analysis/04_composition/64_fig2d_3d_xenium_gm_composition.py`† | `64_fig2d_3d/F71_fig2d_astro_gm_composition` | `XEN_DOM` | confirmed |
| 2E | Pu: river plot PD vs control + KEGG PD score ridgelines | river plot: **no code found**; KEGG ridgeline: `analysis/08_pathways_and_regulons/Astrocytes_Parkinson.ipynb`; the q values (asterisk) are from `analysis/04_composition/08_composition_and_extras.py` (`results/08_composition/composition_clr_mwu_bh.csv`) | orig | 03 (for 08) | unknown (river) / likely (KEGG) |
| 2F | Same as 2E for CN | as 2E | orig | as 2E | unknown (river) / likely (KEGG) |
| 2G | Hotspot module heatmap (astrocyte subtypes), lead genes, processes | **no code found** for the Hotspot run or the original heatmap (Juanma's `Astrocytes_Hotspot_Analysis.ipynb` only tests precomputed scores). A regenerable equivalent exists but is not placed: `analysis/05_gene_modules/52_fig2e_3e_module_heatmaps.py` → `52_fig2e_3e_modules/F2E_module_heatmap_astrocytes` (from 02b) | orig | modules in `DATA/modules_sc/` | unknown |
| 2H | Donor-level PD DEGs expressed by AR1 and AR2 (dot plot) | `analysis/07_differential_expression/35_fig2_3_manuscript_panels.py` | `35_fig2_3_panels/F2H_dotplot_astrocytes` | 34 ← 05b/05e/05f (MAST_RE) ← 05a ← 03 | confirmed |

## Main Figure 3. Microglia

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| 3A left | Microglia subtype UMAP | `analysis/03_subclustering_and_annotation/Microglia_Clustering_pipeline.ipynb` (+ `Microglia_Annotation_pipeline.ipynb`) | orig | `GLIA_H5AD` | likely |
| 3A middle | % of each subtype per sample, Pu vs CN (box plots) | `analysis/04_composition/65_fig2a_3a_region_composition.py` | `65_fig2a_3a_region/F72_fig3a_micro_region_composition` | `GLIA_OBS`, META | confirmed |
| 3A right | Microglia/PM marker dot plot | `analysis/03_subclustering_and_annotation/51_fig2a_3a_marker_dotplots.py` | `51_fig2a_3a_dotplots/F3A_marker_dotplot_microglia_swapped` (horizontal version) | `GLIA_H5AD` | confirmed |
| 3B | D4-CN: microglia subtypes and domains | `[Xenium repo] notebooks/4_integration_of_analysis/9_subclustering_Astros_microglia.ipynb` (`sc.pl.spatial(…, color='anno_micro')`) + `3_3_plotting_PD.ipynb` | orig | `XEN_DOM` | likely |
| 3C | Microglia subtype fraction per domain | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (same pattern as 2C) | orig | `XEN_DOM` | likely |
| 3D | % microglia subtypes in Xenium GM, control vs PD (box plots) | `analysis/04_composition/64_fig2d_3d_xenium_gm_composition.py`† | `64_fig2d_3d/F71_fig3d_micro_gm_composition` | `XEN_DOM` | confirmed |
| 3E | Pu: river plot + KEGG PD ridgelines | river: **no code found**; KEGG: `analysis/08_pathways_and_regulons/Microglia_Parkinson.ipynb`; q values: `analysis/04_composition/08_composition_and_extras.py` | orig | 03 | unknown (river) / likely (KEGG) |
| 3F | Same for CN | as 3E | orig | as 3E | unknown (river) / likely (KEGG) |
| 3G | Hotspot module heatmap (microglia) | **no code found** (equivalent, not placed: `analysis/05_gene_modules/52_fig2e_3e_module_heatmaps.py` → `F3E_module_heatmap_microglia`) | orig | `DATA/modules_sc/` | unknown |
| 3H | Donor-level PD DEGs across microglial subtypes (dot plot) | `analysis/07_differential_expression/35_fig2_3_manuscript_panels.py` | `35_fig2_3_panels/F3H_dotplot_microglia` | 34 ← 05b/05e/05f ← 05a ← 03 | confirmed |

## Main Figure 4. Multicellular programs

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| 4A | GloScope sample UMAP (GM), coloured by spatial donor group | `[Xenium repo] notebooks/5_patient_representation_&_visualization/5_0_sample_rep_patpy.ipynb` (`plt.savefig(…'figures/umap_leiden.pdf')`) | `umap_leiden.pdf` (lustre `figures/`) | `XEN_DOM` → 5_0 (patpy GloScope, Leiden res 0.9) | likely |
| 4B | Xenium replicates per spatial group by PD status and sex | `analysis/06_donor_stratification/53_fig4bef_figure.py`† | `53_fig4bef/F57_fig4b_spatial_groups` | 27a (`replicates.csv`), 45 (tests), META | confirmed |
| 4C | Glia (astro/micro/oligodendroglia) composition per Xenium replicate in GM, by spatial group | **no plotting code found**; per-replicate counts in `[Xenium repo] notebooks/5_…/5_2_module_deg_analysis.ipynb` (`Supplementary_table_3.csv` crosstab) | orig | `XEN_SREP` | unknown |
| 4D | Pearson correlation of subpopulation abundances across replicates (GM) | **no code found** | orig | `XEN_SREP` | unknown |
| 4E | Marker genes per spatial donor group (logFC matrixplot) | `[Xenium repo] notebooks/5_…/5_0_sample_rep_patpy.ipynb` (`rank_genes_groups_matrixplot` → `figures/deg_genes_by_group.pdf`) | `deg_genes_by_group.pdf` | 5_0 (`adata_sample`) | likely |
| 4F | snRNA-seq composition (astro, micro, oligo, OPC) per donor × region sample by consensus group | `analysis/06_donor_stratification/53_fig4bef_figure.py`† | `53_fig4bef/F59_fig4f_composition` | 03 (consensus), `GLIA_OBS`, META | confirmed |
| 4G | AR2 vs AR1 fraction of 100 classified samples, coloured by consensus group | `analysis/06_donor_stratification/53_fig4bef_figure.py`† | `53_fig4bef/F58_fig4e_consensus` | 03 | confirmed |
| 4H | MOFAcell 13-view model: R² per factor × cell type, associations, covariates | **not in either repo**: collaborator's 13-view MOFAcell (glia + 7 neuronal views). Only `inputs/neuronal_mast/MOFA_factor_weights.xlsx` is present. In-house 7-view model `36a–36d` is a different model (F2/F3 swapped). | collaborator | collaborator pseudobulks (DecontX etc.) | unknown |
| 4I | Leading-gene weights F2, F3, F9, F10 by cell type | collaborator 13-view MOFA (no code) | collaborator | – | unknown |
| 4J | Spearman correlation of factor sample scores | collaborator 13-view MOFA (no code) | collaborator | – | unknown |
| 4K | Shared top-100 genes per cell-type pair (F2/F3) | collaborator 13-view MOFA (no code) | collaborator | – | unknown |
| 4L | F2 and F3 weights, microglia vs astrocytes | collaborator 13-view MOFA (no code) | collaborator | – | unknown |
| 4M | Shared top-100 genes and Hallmark NES correlation, F2 vs F3 | collaborator 13-view MOFA (no code) | collaborator | – | unknown |

## Main Figure 5. Differential expression in donor groups

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| 5A | Up/down DEGs per non-neuronal type, PD / UPR-high / Reactive, by \|log2FC\| tier | `analysis/07_differential_expression/58_fig5abc_deg_glia_neurons.py` | `58_fig5abc/F65_fig5a_deg_counts_nonneuronal` | 28_fig4_de_programs ← 05b/05e/05f (MAST_RE) ← 05a ← 03; 32d + 05b (vascular/immune); 58a + 05b (lymphocytes, EpCs) | confirmed |
| 5B | Venn diagrams PD/UPR-high/Reactive in astro, micro, oligo, OPC + GO call-outs | `analysis/07_differential_expression/58_fig5abc_deg_glia_neurons.py` | `58_fig5abc/F66_fig5b_venn_go` | as 5A; GO BP 2023 library (`~/.cache/gseapy`) | confirmed |
| 5C | UpSet plots of shared DEGs across cell types incl. neurons (PD, Reactive, UPR-high) | `analysis/07_differential_expression/58_fig5abc_deg_glia_neurons.py` | `58_fig5abc/F67_fig5c_upset_PD`, `F67_fig5c_upset_Reactive`, `F67_fig5c_upset_UPR` | as 5A + `NEUR_MAST` (neuronal rows; collaborator, no code) | confirmed (glia) / neuron inputs: no code |

## Main Figure 6. Lewy body stage, regions and cohorts

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| 6A | Donor group of samples per LB Braak stage, PD and control | `analysis/11_neuropathology_and_clinical/19_braak_columns.py` | `19_braak/F23c_fig6a_lb_braak_pd_vs_control` | 03, META | confirmed |
| 6B | Mean CLR abundance of astro/micro/oligo/OPC subtypes across LB Braak stages | `analysis/13_multiregion_and_external_cohorts/52_fig6bc_figure.py` | `52_fig6bc/F55_fig6b_braak_clr` | 19 | confirmed |
| 6C | Prashant atlas schematic + donor × region heatmap (astro/micro programs), donor group, disease, Braak | heatmap: `analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb` (`heatmap_programs.pdf`; categories Micro_UPR+/Micro_Reac+/Both+); atlas UMAP inset: same notebook (`full_multiregion_umap*.pdf`); brain cartoon drawn by hand. (Revision replacements `52_fig6bc/F56_fig6c_multiregion_schematic` and `54_fig6f/F60_fig6f_fullard_donor_heatmap` are **not** placed) | orig (`heatmap_programs.pdf`) | `GLIA_H5AD`; `multiregion_sc/adata_multiregion_prashant.h5ad` → `{astro,micro}_with_modules.h5ad` | likely |
| 6D | Module scores control vs PD per region, Prashant atlas (4 modules) | `analysis/16_figures_tables_reports/10_report_figures.py` (top half) | `10_report/F21_fullard_regions_pd_and_donor_consistency` | 16 ← 06a (FULLARD objects from `3_…`) | confirmed |
| 6E | UPR vs Reactive Spearman ρ (raw / technical / +age,sex / PD only) in this study, Prashant, Menon vs random sets | `analysis/06_donor_stratification/40b_separation_figures.py`† | `40_upr_reactive_covariates/F42_separation_after_covariates` | 40 ← 16, 14, 30c_menon2026_copathology (← 30b_menon ← 30a_menon; 33_menon_counts_cache) | confirmed |
| 6F | Mean cross-region correlation of donor scores vs 100 random sets, Prashant and Menon | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F22_fullard_region_consistency_vs_random` | 16b ← 16 ← 06a; Menon via 30a–30c_menon | confirmed |
| 6G | PD − control Cohen's d per program by region class, 9 datasets, random-effects pooling | `analysis/04_composition/34d_forest_figure.py` | `34_integrated/Fig_B_region_celltype_forest` | 34c ← 16 ← 06a, 33_menon_counts_cache | confirmed |

---

## Extended Data Figure 1. QC, metadata, age

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED1A | Nuclei per donor by QC outcome | QC flags: `analysis/01_qc_and_object_assembly/QC_full_pipeline.ipynb`. The per-donor bar plot itself (with donor codes) has no plotting code. | orig | raw snRNA-seq object (not in repo) | likely |
| ED1B | Donors with each clinical/neuropathological variable, per brain bank | `analysis/02_donor_metadata/55_response_fig1_metadata_assembly.py`, which runs `genetics_uk_import/ (restricted, not public) reports_uk/metadata_consolidation/code/build_response_figure.py` (restricted folder; **not in the public repo**) | `response_figures/Response_Figure_01_metadata_assembly` (not present in the folder today) | `build_combined_metadata.py`, `normalize_staging_columns.py`, `apply_braak_corrections.py` (genetics_uk_import) | likely |
| ED1C | Age at death, control vs PD | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F01_age_by_condition` | 01 ← 35a (META) | confirmed |

## Extended Data Figure 2. Xenium characterisation

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED2A | Xenium UMAP by cell type | `[Xenium repo] notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb` (`sc.pl.umap(…,'cell type')`; annotation in `1_formatting_and_clustering/1_2_PD_processing_annotation_Xenium.ipynb`) | orig | 1_1 → 1_2 | likely |
| ED2B | Xenium UMAP by sex, region, PD status | `[Xenium repo] notebooks/1_formatting_and_clustering/1_2_PD_processing_annotation_Xenium.ipynb` (`sc.pl.umap(…,['region','sample'])`) | orig | 1_1 → 1_2 | likely |
| ED2C | Top-3 DEG dot plot per Xenium cell type | `[Xenium repo] notebooks/5_…/5_1_Differential_gene_expression_and_composition.ipynb` (`level_2_spatial_dotplot_3genes.pdf`) | `level_2_spatial_dotplot_3genes.pdf` | `XEN_DOM` | likely |
| ED2D | Xenium UMAP by subpopulation | `[Xenium repo] notebooks/1_formatting_and_clustering/1_3_Subclustering_PD_interneurons.ipynb` (`extended_annotation.pdf`) + `4_integration_of_analysis/9_subclustering_Astros_microglia.ipynb` | `extended_annotation.pdf` | 1_2 → 1_3, 9 | likely |
| ED2E | Top-3 DEG dot plots per non-neuronal subpopulation | `[Xenium repo] notebooks/5_…/5_1_Differential_gene_expression_and_composition.ipynb` (loop of `rank_genes_groups_dotplot` per `level_3`) | per-lineage dot plot PDFs | `XEN_DOM` | likely |
| ED2F | Top-3 DEG dot plots of interneuron and MSN subpopulations | same notebook as ED2E (interneuron subclusters from `1_3_…interneurons.ipynb`) | per-lineage dot plot PDFs | 1_3, `XEN_DOM` | likely |

## Extended Data Figure 3. Gene modules

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED3A | Xenium Hotspot modules (gene local-correlation z) | `[Xenium repo] notebooks/2_module_analysis_hotspot/2_Hotspots_analysis_all_cells.ipynb` (`local_correlations.pdf`) | `local_correlations.pdf` | 1_2 | likely |
| ED3B | Stacked violins of Xenium module scores per subpopulation | `[Xenium repo] notebooks/5_…/5_1_Differential_gene_expression_and_composition.ipynb` (`violin_by_module_level_2_st.pdf`) | `violin_by_module_level_2_st.pdf` | 2_Hotspots, `XEN_DOM` | likely |
| ED3C | Gene overlap Xenium vs snRNA-seq modules (astro, micro) | `analysis/05_gene_modules/2_module_matching_sc_st.ipynb` | heatmap PDFs (cwd) | `GLIA_H5AD`, `modules_st/modules_all_annotation.xlsx`, `DATA/modules_sc` | likely |
| ED3D | Standardised PD − control module-score difference per cell type (donor-level MWU, BH) | `analysis/05_gene_modules/56_ed3d_xenium_modules_pd_vs_control.py`† | `56_ed3d/F62_ed3d_xenium_modules_pd_vs_control` | `XEN_DOM` (obsm module_scores) | confirmed |
| ED3E | snRNA-seq Hotspot modules × subpopulations with AUROC boxes | `analysis/05_gene_modules/02b_hotspot_modules_by_subpopulation.py` | `02_cell_scores/F36_hotspot_modules` | `GLIA_H5AD`, `DATA/modules_sc` (Hotspot run: no code) | confirmed |
| ED3F | GM astrocytes: Moran's I of all genes by CTRL/ND/PD + top-10 genes | `[Xenium repo] notebooks/other_analysis/dep4_3_svg_analysis.ipynb` (squidpy `spatial_autocorr(mode='moran')`; the notebook outputs contain brain-bank IDs) | orig | `XEN_DOM` | likely |
| ED3G | Same for GM microglia | as ED3F | orig | `XEN_DOM` | likely |

## Extended Data Figure 4. Spatial maps

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED4A | Six CN sections (C3C, B2C, B10C, C6C, B8C, C8C), whole section + ROI, cell class, subtypes, six markers | `analysis/14_spatial_maps_and_domains/27_spatial_multipanel.py`† (full page, all six sections) | `27_spatial_multipanel/A_one_per_group_best` | 27a ← `XEN_DOM`, `adata_sample.h5ad` (5_0) | confirmed |

## Extended Data Figure 5. Robustness and benchmarking of subpopulations

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED5A | Silhouette per major class and per nucleus (astro, micro) | `analysis/03_subclustering_and_annotation/29c_annotation_benchmark_figure.py` (panel a) | `29_annotation_benchmark/F35_annotation_benchmark` | 29d, 29a | confirmed |
| ED5B | Best Jaccard per subpopulation over 20 × 80% subsamples | `analysis/03_subclustering_and_annotation/29c_annotation_benchmark_figure.py` (b) | `29_annotation_benchmark/F35_annotation_benchmark` | 29a | confirmed |
| ED5C | Donor-held-out classifier F1 + donor presence | `analysis/03_subclustering_and_annotation/29c_annotation_benchmark_figure.py` (c) | `29_annotation_benchmark/F35_annotation_benchmark` | 29a | confirmed |
| ED5D | Label transfer from Martirosyan SN atlas | `analysis/03_subclustering_and_annotation/29c_annotation_benchmark_figure.py` (d) | `29_annotation_benchmark/F35_annotation_benchmark` | 29b (`published_datasets/adata_martirosyan.h5ad`) | confirmed |
| ED5E | Menon Pu / Xu Pu / Smajić clusters → our subpopulations | `analysis/13_multiregion_and_external_cohorts/29g_external_benchmark_figure.py` (top) | `29_annotation_benchmark/F37_external_benchmark` | 29e ← 29b, 06a; Menon: 30a_menon, 33_menon_counts_cache | confirmed |
| ED5F | Per-donor fraction of AR1/AR2/MH-HSP/M1/DAM in Menon Pu | `analysis/13_multiregion_and_external_cohorts/29g_external_benchmark_figure.py` (bottom) | `29_annotation_benchmark/F37_external_benchmark` | 29f ← 29e | confirmed |
| ED5G | Shared top-200 genes per astro × micro subpopulation pair | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` (panel C) | `30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists` | 30b ← 30a_state_rank_lists; `scratch/getlibs.py` gene sets | confirmed |
| ED5H | Wilcoxon z scatter MH-HSP vs AR1, M1 vs AR2 | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` (panel E) | as ED5G | 30a, 30b | confirmed |
| ED5I | Subpopulation fractions by donor group (O/R/U), Kruskal–Wallis | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F12_states_by_group` | 08 ← 03 | confirmed |

## Extended Data Figure 6. UPR genes, KEGG PD pathway, vascular and immune cells

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED6A | UPR sensor/branch/heat-shock dot plot across glial subpopulations | `analysis/08_pathways_and_regulons/09b_upr_dotplots.py` | `09_upr_branch/F41_upr_dotplot_subpopulations` | 09 ← 03 | confirmed |
| ED6B | KEGG hsa05012 genes per functional block + % astro/micro expressing | `analysis/08_pathways_and_regulons/43b_kegg_pd_figure.py` (panel A) | `43_kegg_pd/F46_kegg_pd` | 43 ← `scratch/getlibs.py` (gene sets) | confirmed |
| ED6C | Cohen's d per KEGG block, AR1/AR2/DAM/MH-HSP/M1 | `analysis/08_pathways_and_regulons/43b_kegg_pd_figure.py` (panel B) | `43_kegg_pd/F46_kegg_pd` | 43 | confirmed |
| ED6D | Lymphocytes: markers, UMAP, subtype % PD vs control (box plots) | `analysis/12_vascular_immune_and_ventricle/57_ed6_vascular_immune_subtypes.py` | `57_ed6/F64_ed6_lymphocyte_subtypes` | `GLIA_H5AD` (counts via `common.glia_counts`), META | confirmed |
| ED6E | Vascular cells + fibroblasts: markers, UMAP, subtype % (box plots) | `analysis/12_vascular_immune_and_ventricle/57_ed6_vascular_immune_subtypes.py` | `57_ed6/F63_ed6_vascular_subtypes` | as ED6D | confirmed |
| ED6F | Fraction of vascular, fibroblast, PVM, lymphocyte nuclei, PD vs control | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† (panel A) | `32_vascular_immune/Response_Figure_26_vascular_immune` | 32b ← 05a; 03 | confirmed |
| ED6G | Xenium fraction of endothelial+pericytes, macrophages, lymphocytes | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† (B) | as ED6F | 32a ← 27a | confirmed |
| ED6H | Lymphocytes and macrophages within 20 µm of a vessel (Xenium) | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† (D) | as ED6F | 32a ← 27a | confirmed |
| ED6I | Hallmark GSEA in UPR-high / Reactive donors, vascular/immune types | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† (F) | as ED6F | 32e ← 32d + 05b (MAST array); 32b | confirmed |
| ED6J | DEG counts per vascular/immune type (MAST RE) | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† (E) | as ED6F | 32e ← 32d + 05b | confirmed |
| ED6K | Spearman ρ vascular/immune changes vs astro/micro programs | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† (G) | as ED6F | 32e; 30b (`donor_group_stouffer_z.csv`) | confirmed |

## Extended Data Figure 7. Donor stratification

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED7A | Xenium sample UMAP coloured by mean HILPDA, HSPA1A, condition | `[Xenium repo] notebooks/5_…/5_0_sample_rep_patpy.ipynb` (cell 49 `umap_{gene}.pdf`; `umap_groups.pdf`) | `umap_HILPDA.pdf`, `umap_HSPA1A.pdf`, `umap_groups.pdf` | 5_0 | likely |
| ED7B | Gini index of each non-neuronal subpopulation across domains | `[Xenium repo] notebooks/5_…/5_1_Differential_gene_expression_and_composition.ipynb` (`gini_index_non_neuronal.pdf`) | `gini_index_non_neuronal.pdf` | `XEN_DOM` | likely |
| ED7C | Glia composition per Xenium sample in WM by spatial group | **no plotting code found** (same layout as 4C) | orig | `XEN_DOM`, 5_0 groups | unknown |
| ED7D | log2FC of heat-shock/UPR and reactive genes per neuronal class (Xenium) | `analysis/06_donor_stratification/44b_xenium_neurons_summary.py`† (panel F) | `44_xenium_neurons/F48_xenium_neurons` | 44a ← `XEN_SREP`; 27a | confirmed |
| ED7E | log2FC all neurons vs neurons > 30 µm from non-neuronal cells | `analysis/06_donor_stratification/44b_xenium_neurons_summary.py`† (G) | as ED7D | 44a, 27a | confirmed |
| ED7F | GloScope with all cells / without neurons / neurons only | `analysis/06_donor_stratification/44b_xenium_neurons_summary.py`† (H) | as ED7D | 44a (GloScope modes) | confirmed |
| ED7G | Classification schemes S0–S8 and consensus rule | `analysis/06_donor_stratification/30_classification_schemes_figure.py` | `30_classification/F34_classification_schemes` | 03 ← 02, 01 | confirmed |
| ED7H | OR (95% CI) of UPR-high/Reactive in PD vs control per scheme and exclusion | `analysis/06_donor_stratification/30_classification_schemes_figure.py` | `30_classification/F33_pd_enrichment_by_group` | 03, 04, META | confirmed |
| ED7I | Group per sample per scheme + consensus (square heatmap) | `analysis/06_donor_stratification/03c_units_heatmap_square.py` | `03_classification/F69_units_x_schemes_square` | 03 | confirmed |
| ED7J | Spatial donor group CN vs Pu of the same donor (κ, permutation) | `analysis/06_donor_stratification/40b_separation_figures.py`† | `40_upr_reactive_covariates/F43_xenium_region_concordance` | 27a | confirmed |
| ED7K | snRNA-seq vs Xenium subpopulation fractions per donor | `analysis/16_figures_tables_reports/10_report_figures.py` (placed: scatter plots with ρ per subtype) | `10_report/F06_snrna_vs_xenium_frequencies` | `DATA/subtype_proportions_subject_pooled_crossvalidation.csv` ← `[Xenium repo] notebooks/6_snRNAseq_vs_xenium/6_1_glia_subtype_crossvalidation_sc_vs_xenium.ipynb` | confirmed |

## Extended Data Figure 8. Covariates, LB stage, amyloid, TH, nigral pathology

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED8A | CV AUC of covariate models predicting the groups | `analysis/16_figures_tables_reports/10_report_figures.py` (panel a) | `10_report/F14_covariates_do_not_explain_groups` | 12 ← 03, 02; 04; META | confirmed |
| ED8B | Drop-one partial R² of covariates | `analysis/16_figures_tables_reports/10_report_figures.py` (b) | as ED8A | 12 | confirmed |
| ED8C | GEE OR PD vs control, progressively adjusted | `analysis/16_figures_tables_reports/10_report_figures.py` (c) | as ED8A | 12, 03 | confirmed |
| ED8D | Age at death of PD donors per group | `analysis/16_figures_tables_reports/10_report_figures.py` (d) | as ED8A | 01, 03 | confirmed |
| ED8E | Donor UPR score, male vs female PD donors | `analysis/11_neuropathology_and_clinical/42_sex_upr_figure.py` (top right) | `42_sex_upr/F45_sex_upr` | 32_sex_upr_external ← 06a, 14, 20, 30b/30c_menon, 31; 03 | confirmed |
| ED8F | kNN prediction of metadata from GloScope | `analysis/06_donor_stratification/19b_xenium_sources_of_variation_v2.py`† (a) | `19_braak/F24_xenium_sources_of_variation_v2` | `XEN_SREP` (5_0), META | confirmed |
| ED8G | LB / NFT Braak per spatial group | `analysis/06_donor_stratification/19b_xenium_sources_of_variation_v2.py`† (b) | as ED8F | as ED8F | confirmed |
| ED8H | Donor CLR of A0, MH, PDAO-2, MOL-F and module scores by stage | `analysis/11_neuropathology_and_clinical/24c_braak_stage_figure.py` (crop of panels C, F) | `24_braak_stage/F31_braak_stage_contrasts` | 24 ← 02, 03; 24b (R, limma) ← 05a; 24d | confirmed |
| ED8I | GSEA stage 4–5 vs 3 (Hallmark + program modules) | `analysis/11_neuropathology_and_clinical/24c_braak_stage_figure.py` (panel G) | as ED8H | 24d ← 24b | confirmed |
| ED8J | Thal phase per donor by group; fraction Thal 0 | `analysis/11_neuropathology_and_clinical/20_amyloid_thal.py` (panels a, b) | `20_amyloid/F25_thal_by_group` | 03, META | confirmed |
| ED8K | AR2 and M1 fraction vs Thal phase | `analysis/11_neuropathology_and_clinical/20_amyloid_thal.py` (panel d) | as ED8J | 03 | confirmed |
| ED8L | Fraction of Aβ-associated genes per Reactive definition / UPR module | `analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py` (panel c) | `20_amyloid/F30_amyloid_vs_reactive_genes` | 22 (R, limma-voom) ← 05a, 20; 05d | confirmed |
| ED8M | Moderated t (Aβ+ vs Aβ−) vs log2FC Reactive vs Homeostatic | `analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py` (panel a) | as ED8L | 22, 05d | confirmed |
| ED8N | TH+ area CN/Pu, PD vs control | `analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py` (a) | `35_th/F36_th_vs_glia` | 35a (TH quantification, META v3); 03 | confirmed |
| ED8O | Putamen TH+ vs SN depigmentation | `analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py` (b) | as ED8N | 35a | confirmed |
| ED8P | TH+ vs LB density | `analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py` (c) | as ED8N | 35a | confirmed |
| ED8Q | TH+ by donor group (PD) | `analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py` (d) | as ED8N | 35a, 03 | confirmed |
| ED8R | TH vs subpopulation CLR and program scores (Spearman / partial) | `analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py` (e) | as ED8N | 35a, 03, 02 | confirmed |
| ED8S | SN depigmentation, control vs PD | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` (a) | `35_th/F37_nigral_pathology_panels` | 01, 03, 04, 08 | confirmed |
| ED8T | SN depigmentation by group | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` (b) | as ED8S | as ED8S | confirmed |
| ED8U | NFT Braak by group | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` (c) | as ED8S | as ED8S | confirmed |
| ED8V | Disease duration by group | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` (d) | as ED8S | as ED8S | confirmed |
| ED8W | Age at onset by group | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` (e) | as ED8S | as ED8S | confirmed |
| ED8X | Subpopulation vs SN depigmentation, LB stage, LB density (PD) | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` (f) | as ED8S | 08 (`state_vs_nigral_pathology.csv`) | confirmed |

## Extended Data Figure 9. DE models, astro–micro concordance, communication, regulons

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED9A | DEG counts per cell type × region, 3 models (edgeR pseudobulk, MAST RE, MAST fixed) | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F07_de_counts` | 05c ← 05b, 05d, 05e/05f ← 05a ← 03 | confirmed |
| ED9B | Up/down DEGs per neuronal type (MAST RE), by FC tier | `analysis/07_differential_expression/58_fig5abc_deg_glia_neurons.py` | `58_fig5abc/F65_fig5a_deg_counts_neurons` | `NEUR_MAST` (collaborator; no code) | confirmed (plot) / neuronal DE: no code |
| ED9C | Donor-level effect sizes astro vs micro, UPR-high and Reactive vs other | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` (panel G) | `30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists` | 30b ← 05b/05f (MAST_RE) | confirmed |
| ED9D | Spearman ρ of gene-wise donor-program effects, astro vs micro | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` (panel F) | as ED9C | 30b | confirmed |
| ED9E | High-confidence LIANA interactions, PD donors | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (A) | `31_cell_communication/Response_Figure_25_cell_communication` | 31a (liana env) ← 03; `common.glia_counts` | confirmed |
| ED9F | Same, control donors | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (B) | as ED9E | 31a | confirmed |
| ED9G | PD − control difference | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (C) | as ED9E | 31a | confirmed |
| ED9H | Key-state interactions, UPR-high donors | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (D) | as ED9E | 31a | confirmed |
| ED9I | Same, Reactive donors | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (E) | as ED9E | 31a | confirmed |
| ED9J | Same, other donors | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (F) | as ED9E | 31a | confirmed |
| ED9K | Donor-level re-scoring of interactions | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` (H) | as ED9E | 31b ← 31a, 05a | confirmed |
| ED9L | SCENIC regulon AUC per astro/micro subpopulation | `analysis/08_pathways_and_regulons/61d_regulon_analysis.py` (panel A) | `61_regulons/F70_regulons` | 61c ← 61b ← 61a (pySCENIC 0.12.1 apptainer; cisTarget hg38 v10) | confirmed |
| ED9M | Regulons shared by the response subpopulations (Cohen's d) | `analysis/08_pathways_and_regulons/61d_regulon_analysis.py` (panel B) | as ED9L | 61a–61c | confirmed |

## Extended Data Figure 10. Multi-region atlas and independent cohorts

| Panel | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ED10A | Module gene co-variation in Prashant pseudobulks vs random sets | `analysis/16_figures_tables_reports/10_report_figures.py` (a) | `10_report/F16_fullard_projection_robustness` | 14 ← FULLARD objects (`3_…`) | confirmed |
| ED10B | Per-gene PD vs control t (donor-clustered) | `analysis/16_figures_tables_reports/10_report_figures.py` (b) | as ED10A | 14 | confirmed |
| ED10C | Label transfer to Prashant: AR1/AR2/MH-HSP/M1 per donor | `analysis/16_figures_tables_reports/10_report_figures.py` (c) | as ED10A | 14 (label transfer, `common.glia_counts` reference) | confirmed |
| ED10D | Cross-region correlation of transferred fractions vs shuffled null | `analysis/16_figures_tables_reports/10_report_figures.py` (d) | as ED10A | 14 | confirmed |
| ED10E | Microglia UPR m9 / Reactive m5 gene correlation (metacells), 8 datasets | `analysis/16_figures_tables_reports/10_report_figures.py` (`fig_module_heatmaps(measured_only=True)`) | `10_report/F17b_module_consistency_Microglia_measured_genes` | 16 ← 06a, 33_menon_counts_cache | confirmed |
| ED10F | Same for astrocytes (UPR m1 / Reactive m3) | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F17b_module_consistency_Astrocytes_measured_genes` | 16 | confirmed |
| ED10G | Cohen's d male − female of donor scores, this study + 5 cohorts | `analysis/11_neuropathology_and_clinical/42_sex_upr_figure.py` (bottom panel) | `42_sex_upr/F45_sex_upr` | 32_sex_upr_external | confirmed |
| ED10H | Menon: ρ of donor scores vs MMSE, UPDRS off, duration, dementia | `analysis/11_neuropathology_and_clinical/46b_clinical_figure.py` (A) | `46_menon_clinical/F47_clinical_meaning` | 46 ← 30c_menon ← 30b_menon ← 30a_menon | confirmed |
| ED10I | Micro UPR vs MMSE; astro Reactive vs UPDRS off (Menon Pu) | `analysis/11_neuropathology_and_clinical/46b_clinical_figure.py` (B, C) | as ED10H | 46 | confirmed |
| ED10J | UPR scores in SN, PD without dementia vs PDD (Wang) / LBD (Kamath) | `analysis/11_neuropathology_and_clinical/46b_clinical_figure.py` (D) | as ED10H | 29 ← 06a | confirmed |

---

## Supplementary Tables 1–21

All are written by `analysis/16_figures_tables_reports/62_extended_data_tables_revision.py` into `deliverables/Supplementary_Tables_revision/` (stem `Supplementary_Table_NN_<name>.xlsx`, plus `Supplementary_Tables_index.xlsx` and `README.md`). Tables 2–12 are copied from `deliverables/Extended_Data_Tables/`, which is built by scripts 33 / 33b / 33c.

| Table | Content (short) | Code | Output file stem | Upstream steps | Confidence |
|---|---|---|---|---|---|
| ST1 | Study cohort (60 donors incl. N1–N4; clinical/neuropathology, groups, TH, genetics) | 62 `table1()` | `Supplementary_Table_01_Study_cohort` | 01 (`extended_data_table1_donors.csv`), 03 + 47_classification_table (`donor_group_classification_revision.csv`), 39a (`donor_genetics.csv`), 50b† (`fig1g_domain_pct_per_sample.csv`), 35a (META v3); genetics_uk_import metadata consolidation (restricted) | confirmed |
| ST2 | Population proportions | 33_reorganise_extended_data_tables.py → 62 (copy of the original 72-sheet workbook `deliverables/source/Extended_Data_Tables_original.xlsx`) | `Supplementary_Table_02_Population_proportions` | original producer **not found** | unknown |
| ST3 | Astrocyte subpopulation markers | 33 → 62 (copy) | `Supplementary_Table_03_Astrocyte_subpopulation_markers` | original: `analysis/03_subclustering_and_annotation/Astrocytes_Annotation_pipeline.ipynb` (`Supplementary_Table_Markers.xlsx`) | likely |
| ST4 | Astrocyte Hotspot gene modules | 33 → 62 (copy) | `Supplementary_Table_04_Astrocyte_gene_modules` | original Hotspot run: **no code** | unknown |
| ST5 | Astrocyte KEGG PD score (Pu, CN) | 33 → 62 (copy) | `Supplementary_Table_05_Astrocyte_KEGG_PD_score` | original: `analysis/08_pathways_and_regulons/Astrocytes_Parkinson.ipynb` (notebook shows CN only; Pu block not reproduced) | likely |
| ST6 | Microglia subpopulation markers | 33 → 62 (copy) | `Supplementary_Table_06_Microglia_subpopulation_markers` | original: `…/Microglia_Annotation_pipeline.ipynb` (`Supplementary_Table_Markers_Microglia.xlsx`) | likely |
| ST7 | Microglia Hotspot gene modules | 33 → 62 (copy) | `Supplementary_Table_07_Microglia_gene_modules` | original Hotspot run: **no code** | unknown |
| ST8 | Microglia KEGG PD score | 33 → 62 (copy) | `Supplementary_Table_08_Microglia_KEGG_PD_score` | original: `…/Microglia_Parkinson.ipynb` | likely |
| ST9 | Astrocyte–microglia ranked-gene comparison | `analysis/16_figures_tables_reports/33b_new_extended_data_tables.py` → 62 | `Supplementary_Table_09_Astrocyte_microglia_ranked_comparison` | 30a_state_rank_lists, 30b_astro_microglia_correspondence | confirmed |
| ST10 | Cell–cell communication (LIANA) | 33b → 62 | `Supplementary_Table_10_Cell_cell_communication` | 31a, 31b | confirmed |
| ST11 | Vascular and immune alterations | 33b → 62 | `Supplementary_Table_11_Vascular_immune_alterations` | 32a†, 32b, 32e (← 32d + 05b) | confirmed |
| ST12 | Clinical correlates of donor groups; Menon clinical tests | `analysis/02_donor_metadata/33c_clinical_extended_data_table.py` → 62 | `Supplementary_Table_12_Clinical_correlates_donor_groups` | 12, 29, 46, 46c (← 01, 04) | confirmed |
| ST13 | Donor-group classification (all schemes, consensus) | 62 `table13()` | `Supplementary_Table_13_Donor_group_classification` | 03, 47_classification_table, 30 (`pd_enrichment_by_group.csv`) | confirmed |
| ST14 | Compositional analysis (BH within and across 56 tests; snRNA region; Xenium GM) | 62 `table14()` | `Supplementary_Table_14_Compositional_analysis` | 08, 64†, 65 | confirmed |
| ST15 | Differential expression (glia, non-neuronal, 9 neuronal types; tiers; Venn/UpSet) | 62 `table15()` | `Supplementary_Table_15_Differential_expression` | 58 ← 28_fig4_de ← 05b/05e/05f; 32d, 58a; `NEUR_MAST` (collaborator, no code) | confirmed (neuronal sheets: no code) |
| ST16 | Multicellular factor analysis (MOFAcell) | 62 `table16()` | `Supplementary_Table_16_Multicellular_factor_analysis` | 36a → 36b → 36c (in-house 7-view model, liana env) | confirmed (code) — **model differs from Fig. 4H–M** (see Gaps) |
| ST17 | SCENIC regulons | 62 `table17()` | `Supplementary_Table_17_Regulons` | 61a–61d (`DATA/scenic_revision/*/consensus_regulons.csv`) | confirmed |
| ST18 | External validation and benchmarking | 62 `table18()` | `Supplementary_Table_18_External_validation_benchmarking` | 16, 16b, 16c, 17, 14, 31, 30c_menon, 29, 29a/29b/29e, 59b; sheet `Coupling_without_shared_genes` reads `coupling_unique_genes_all.csv`, which **no script writes** | confirmed (one input without producer) |
| ST19 | Xenium 366-gene panel | 62 `table19()` | `Supplementary_Table_19_Xenium_gene_panel` | `xenium_panel/Z3DREH_hBrain_366g_gene_panel_FINAL_LIST.xlsx` (vendor/design file, no analysis code) | confirmed |
| ST20 | Neuropathology correlates (LB stage, Braak 4–5 vs 3 DEGs, Thal, TH, LB density, sex, genetics) | 62 `table20()` | `Supplementary_Table_20_Neuropathology_correlates` | 24/24b/24d, 19, 20/20c/22, 35b/35e (← 35d R), 08, 32_sex_upr_external, 14, 39a | confirmed |
| ST21 | GO BP enrichment of DEG-overlap categories | 62 `table21()` | `Supplementary_Table_21_GO_enrichment_DEG_overlaps` | 28_fig4_de (`go_bp_venn_categories_mast_re.csv`), 58, 58c | confirmed |

---

## Response Figures 1–32 (point-by-point response)

Document numbering (final PBP) vs. assembled files `figures/response_figures/Response_Figure_NN_*` (`analysis/16_figures_tables_reports/25_assemble_response_figures.py`, `SPEC`):

- doc RF1–15 = file 01–15. File 14 exists in two versions; the doc uses `14_module_consistency_measured_genes`.
- file 16 (`16_menon2026`, 30e) is **not** used in the doc.
- doc RF16–21 = file 17–22.
- doc RF22 (neuronal summary) has no file.
- doc RF23–27 = file 23–27.
- doc RF28 (snRNA-seq neurons) has no file.
- doc RF29–32 = file 28–31.

Several PBP images were assembled earlier, or by hand, than the current files (RF10, RF16, RF17); see Gaps.

| RF | Panels | Content (short) | Code | Output file stem (panel source) | Upstream steps | Confidence |
|---|---|---|---|---|---|---|
| RF1 | A–C | Donor metadata assembly (sources; before/after; by bank) | `analysis/02_donor_metadata/55_response_fig1_metadata_assembly.py` running `genetics_uk_import/ (restricted, not public) reports_uk/metadata_consolidation/code/build_response_figure.py` (restricted, not public) | `Response_Figure_01_metadata_assembly` (missing from the folder) | genetics_uk_import consolidation scripts | likely |
| RF2 | – | Age at death, control vs PD | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_02_age_by_condition` (`10_report/F01_age_by_condition`) | 01 | confirmed |
| RF3 | A–C | Covariate models: CV AUC, partial R², GEE OR | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_03_covariates_do_not_explain_groups` (`F14` a–c) | 12, 03, 04 | confirmed |
| RF3 | D | Age at death per donor group | `analysis/16_figures_tables_reports/10_report_figures.py` (`F14` panel d; script 25 clips d, so the PBP image was assembled differently) | `10_report/F14_covariates_do_not_explain_groups` | 01, 03 | likely |
| RF4 | A–C | Thal per group; fraction Thal 0; AR2/M1 vs Thal | `analysis/11_neuropathology_and_clinical/20_amyloid_thal.py` → 25 | `Response_Figure_04_amyloid_copathology` (`20_amyloid/F25_thal_by_group`) | 03 | confirmed |
| RF4 | D–E | Aβ+ vs Aβ− volcano (limma-voom); GSEA | `analysis/11_neuropathology_and_clinical/22b_amyloid_de_plots.py` | `20_amyloid/F28_amyloid_volcano`, `F29_amyloid_gsea` | 22 (R) ← 05a, 20 | confirmed |
| RF4 | F–G | Moderated t vs Reactive log2FC; overlap fractions | `analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py` | `20_amyloid/F30_amyloid_vs_reactive_genes` | 22, 05d | confirmed |
| RF5 | A–D | LB Braak staging of PD and control donors, CLR by stage | `analysis/11_neuropathology_and_clinical/19_braak_columns.py` → 25 | `Response_Figure_05_lb_braak_staging` (`19_braak/F23b_lb_braak_response`) | 03, META | confirmed |
| RF6 | A–G | Stage 3 vs 4–5 contrasts (groups, CLR, donor values, DE, GSEA) | `analysis/11_neuropathology_and_clinical/24c_braak_stage_figure.py` → 25 | `Response_Figure_06_braak_stage_contrasts` (`24_braak_stage/F31_braak_stage_contrasts`) | 24, 24b (R), 24d | confirmed |
| RF7 | A–F | Xenium panel sufficiency (classifiers, module AUROC, markers, sn→Xe transfer) | `analysis/15_snRNAseq_vs_xenium/26c_panel_sufficiency_figure.py`† → 25 | `Response_Figure_07_xenium_panel_sufficiency` (`26_panel_sufficiency/F32_panel_sufficiency`) | 26a† (panel genes from `analysis/15_snRNAseq_vs_xenium/6_xenium_panel_sufficiency_run.py` `common_genes.csv`), 26b† | confirmed |
| RF8 | – | Six CN sections, ROI, subtypes, markers | `analysis/14_spatial_maps_and_domains/27_spatial_multipanel.py`† → 25 | `Response_Figure_08_spatial_overview` (`27_spatial_multipanel/A_one_per_group_best`) | 27a | confirmed |
| RF9 | A | sn vs Xe subpopulation-fraction ρ (independent annotation vs transferred labels) | `analysis/15_snRNAseq_vs_xenium/63_xenium_snrna_frequency_agreement.py`† → 25 | `Response_Figure_09_snrna_vs_xenium_and_concordance` (`63_xenium_snrna_frequency/F63_xenium_snrna_frequency_spearman`) | 26b†; `[Xenium repo] notebooks/6_snRNAseq_vs_xenium/6_1_glia_subtype_crossvalidation_sc_vs_xenium.ipynb` (pooled CSV) | confirmed |
| RF9 | B | Pu vs CN group of same donor; astro vs micro classification | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F04_region_and_celltype_concordance` | 03 | confirmed |
| RF10 | A | DEG counts, 3 models | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F07_de_counts` | 05c ← 05b/05d/05e/05f | likely (PBP image is the older, pre-counts-fix export) |
| RF10 | B | Fate of original Wilcoxon PD DEGs in MAST RE | `analysis/07_differential_expression/13e_fate_original_degs_mast.py` | `13_pd_vs_control/F15b_fate_original_degs_mast` | 13d (R), 05b/05f; `DATA/DEGs/*_0226.csv` (original lists, no producer in repo) | confirmed |
| RF10 | C | DEG overlap with subtype markers (donor-level) | `analysis/07_differential_expression/34_fig2_3_deg_marker_overlap.py` | `34_fig2_3_overlap/F35_deg_marker_overlap` | 05b/05f | likely (older export in PBP) |
| RF10 | D | DEG counts by FC tier | `analysis/07_differential_expression/28_fig4_de_programs.py` | `28_fig4_de/F33g_deg_counts` | 05b/05e/05f, 05d | likely (older export) |
| RF10 | E | Venn PD/UPR/Reactive per cell type | `analysis/07_differential_expression/28_fig4_de_programs.py` | `28_fig4_de/F33h_venn` | as D | likely (PBP astro n = 172 vs current 1,088) |
| RF10 | F | Compact marker-overlap bars | `analysis/07_differential_expression/35_fig2_3_manuscript_panels.py` | `35_fig2_3_panels/F2FG_overlap_{Astrocytes,Microglia}_{Putamen,Caudate}` | 34 | likely |
| RF11 | A–B | GloScope kNN prediction; LB/NFT Braak per spatial group | `analysis/06_donor_stratification/19b_xenium_sources_of_variation_v2.py`† → 25 | `Response_Figure_11_xenium_sources_of_variation` (`19_braak/F24_…_v2`) | `XEN_SREP`, META | confirmed |
| RF11 | C–G | TH+ area and its correlates | `analysis/11_neuropathology_and_clinical/35b_th_vs_glia.py` | `35_th/F36_th_vs_glia` | 35a, 03 | confirmed |
| RF11 | H–M | SN depigmentation, NFT, duration, onset, states vs pathology | `analysis/11_neuropathology_and_clinical/35c_nigral_pathology_panels.py` | `35_th/F37_nigral_pathology_panels` | 01, 03, 04, 08 | confirmed |
| RF12 | A–D | Silhouette, Jaccard, donor F1, Martirosyan transfer | `analysis/03_subclustering_and_annotation/29c_annotation_benchmark_figure.py` → 25 | `Response_Figure_12_annotation_benchmark` (`29_annotation_benchmark/F35_annotation_benchmark` a–d) | 29a, 29b, 29d | confirmed |
| RF12 | E–F | External clusters → our states; Menon per-donor fractions | `analysis/13_multiregion_and_external_cohorts/29g_external_benchmark_figure.py` | `29_annotation_benchmark/F37_external_benchmark` | 29e, 29f | confirmed |
| RF12 | H–L | BICAN/HMBA basal-ganglia astrocytes | `analysis/03_subclustering_and_annotation/59c_bican_astro_figure.py` | `59_bican_astro/F59_bican_astro_benchmark` | 59b ← 59a (BICAN download, CC BY-NC), 29b | confirmed |
| RF13 | – | Hotspot modules × subpopulations with AUROC | `analysis/05_gene_modules/02b_hotspot_modules_by_subpopulation.py` → 25 | `Response_Figure_13_hotspot_modules` (`02_cell_scores/F36_hotspot_modules`) | `DATA/modules_sc` | confirmed |
| RF14 | A–B | Module gene correlation (metacells) in 8 datasets, micro / astro | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_14_module_consistency_measured_genes` (`10_report/F17b_*_measured_genes`) | 16 ← 06a, 33_menon_counts_cache | confirmed |
| RF15 | A | Reproducibility scorecard, 8 datasets | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 (34f writes a Menon-inclusive copy to `34_integrated/`) | `Response_Figure_15_reproducibility` (`10_report/F19_reproducibility_scorecard`) | 17 ← 16, 16b | confirmed |
| RF15 | B | Why Reactive is weaker (genes expressed, upper tail, Prashant per region) | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F18_reactive_deep_dive` | 16, 16b | confirmed |
| RF16 | A | Classification schemes S0–S8 | `analysis/06_donor_stratification/30_classification_schemes_figure.py` | `30_classification/F34_classification_schemes` (file `Response_Figure_17_classification_robustness`, there as B) | 03 | confirmed |
| RF16 | B | OR per scheme / exclusions | `analysis/06_donor_stratification/30_classification_schemes_figure.py` | `30_classification/F33_pd_enrichment_by_group` | 03, 04 | confirmed |
| RF16 | C | Group per sample per scheme (wide heatmap) | `analysis/06_donor_stratification/03_donor_classification_robustness.py` / `03b_units_heatmap.py` | `03_classification/units_x_schemes_heatmap` | 03 | confirmed |
| RF16 | D | log2FC UPR-high vs Reactive (edgeR) per cell type × region | `analysis/16_figures_tables_reports/10_report_figures.py` (re-run by `analysis/_checks/run_f08.py`) | `10_report/F08_upr_vs_reactive_logfc` | 05d ← 05a | confirmed |
| RF17 | A–E | MOFAcell 13-view: R²/associations, shared genes, factor correlation, leading genes F2/F3/F9/F10 and F1/F4–F8 | **collaborator code, not in either repo**. File `Response_Figure_18_multicellular_programs` still holds the in-house 7-view model (`36d_mofacell_figure.py` → `36_mofacell/F39_mofacell`), which the PBP replaced | collaborator | – | unknown |
| RF17 | F | Astro vs micro module scores per dataset | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F20_multicellular_coupling` | 16, 16b | confirmed |
| RF17 | G–H | Top-200 overlap astro × micro states; Wilcoxon z scatter | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` | `30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists` (C, E) | 30a, 30b | confirmed |
| RF17 | I–J | Donor-program effect correlations; scatter | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` | same file (F, G) | 30b ← MAST_RE | confirmed |
| RF17 | K–L | GSEA shared AR1 & MH-HSP / AR2 & M1 | `analysis/09_astrocyte_microglia_coupling/30c_correspondence_figures.py` | `30_astro_microglia_unbiased/Response_Figure_24_astro_microglia_pathways` (D, E) | 30b; `scratch/getlibs.py` | confirmed |
| RF18 | A–H | LIANA landscape, key-state interactions, AR2–M1 dot plot (G), donor-level re-scoring | `analysis/09_astrocyte_microglia_coupling/31c_liana_figure.py` → 25 | `Response_Figure_19_cell_communication` (`31_cell_communication/Response_Figure_25_cell_communication`) | 31a, 31b | confirmed |
| RF19 | A–G | Vascular/immune: sn fractions, Xe fractions, state–vessel distance, 20 µm proximity, DEG counts, GSEA, correlations | `analysis/12_vascular_immune_and_ventricle/32c_vascular_immune_figure.py`† → 25 | `Response_Figure_20_vascular_immune` (`32_vascular_immune/Response_Figure_26_vascular_immune`) | 32a†, 32b, 32e, 30b | confirmed |
| RF20 | A–E | Genetics per bank, carriers, GBA1 probability, onset, APOE | `analysis/11_neuropathology_and_clinical/39b_genetics_figure.py` → 25 | `Response_Figure_21_genetics_carriers` (`39_genetics/F40_genetics_carriers`) | 39a ← 04; unpublished WGS/NBA/LRRK2 files in `genetics_uk_import/` (restricted) | confirmed |
| RF21 | A–B | UPR-related genes across glial subpopulations / all populations | `analysis/08_pathways_and_regulons/09b_upr_dotplots.py` → 25 | `Response_Figure_22_upr_branch_hspa5` (`09_upr_branch/F41_upr_dotplot_{subpopulations,populations}`) | 09 | confirmed |
| RF22 | A–D | Neuronal summary: DEGs per neuronal type, R² glia vs neurons, F-weights vs log2FC, CHAT+ direction check | **no code in either repo** (collaborator neuronal MAST + 13-view MOFA; only `inputs/neuronal_mast/*.xlsx/csv`) | collaborator | – | unknown |
| RF23 | A–D | Projection-free validation in Prashant atlas | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_23_projection_free_validation` (`10_report/F16_fullard_projection_robustness`) | 14 | confirmed |
| RF23 | E | UPR vs Reactive correlations, raw/corrected, 3 cohorts | `analysis/06_donor_stratification/40b_separation_figures.py`† | `40_upr_reactive_covariates/F42_separation_after_covariates` | 40 ← 16, 14, 30c_menon | confirmed |
| RF24 | A–B | Prashant module scores per region; donor × region heatmap | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_24_multiregion_atlas` (`10_report/F21_fullard_regions_pd_and_donor_consistency`) | 16 ← 06a | confirmed |
| RF24 | C | Cross-region consistency vs random sets (Prashant, Menon) | `analysis/16_figures_tables_reports/10_report_figures.py` | `10_report/F22_fullard_region_consistency_vs_random` | 16b | confirmed |
| RF24 | D | Xenium CN vs Pu group agreement | `analysis/06_donor_stratification/40b_separation_figures.py`† | `40_upr_reactive_covariates/F43_xenium_region_concordance` | 27a | confirmed |
| RF24 | E | Region-class meta-analysis forest | `analysis/04_composition/34d_forest_figure.py` | `34_integrated/Fig_B_region_celltype_forest` | 34c ← 16 | confirmed |
| RF25 | – | Subpopulation fractions by donor group | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_25_states_by_group` (`10_report/F12_states_by_group`) | 08 | confirmed |
| RF26 | A–F | SVZCs (CN): fraction, groups, module scores, DEG counts, log2FC vs all astro | `analysis/12_vascular_immune_and_ventricle/41b_svzc_summary.py` → 25 | `Response_Figure_26_svzc` (`41_svzc/F44_svzc`) | 41a ← 02, 03; 05b/05d (41 array) | confirmed |
| RF27 | A–C | Sex: male fraction per scheme; donor UPR by sex; Cohen's d in 5 cohorts | `analysis/11_neuropathology_and_clinical/42_sex_upr_figure.py` → 25 | `Response_Figure_27_sex_upr` (`42_sex_upr/F45_sex_upr`) | 32_sex_upr_external, 03, 20 | confirmed |
| RF28 | A–E | snRNA-seq neurons: DEGs, overlap ORs, Jaccard, F2/F3 weights vs log2FC, fgsea | **no code in either repo** (collaborator; inputs `inputs/neuronal_mast/`) | collaborator | – | unknown |
| RF29 | A–H | Neurons in Xenium spatial groups (composition, DE, heat-shock genes, > 30 µm control, GloScope without neurons) | `analysis/06_donor_stratification/44b_xenium_neurons_summary.py`† → 25 | `Response_Figure_28_xenium_neurons` (`44_xenium_neurons/F48_xenium_neurons`) | 44a†, 27a† | confirmed |
| RF30 | – | Compositional volcano, 56 tests | `analysis/16_figures_tables_reports/10_report_figures.py` → 25 | `Response_Figure_29_composition_volcano` (`10_report/F11_composition_volcano`) | 08 | confirmed |
| RF31 | A–D | Menon clinical correlations; MMSE/UPDRS scatter; SN dementia (Wang, Kamath) | `analysis/11_neuropathology_and_clinical/46b_clinical_figure.py` → 25 | `Response_Figure_30_clinical_meaning` (`46_menon_clinical/F47_clinical_meaning`) | 46 ← 30c_menon; 29 ← 06a | confirmed |
| RF32 | A–C | KEGG PD blocks; Cohen's d per block; % expressing DA-synapse / familial genes | `analysis/08_pathways_and_regulons/43b_kegg_pd_figure.py` → 25 | `Response_Figure_31_kegg_pd` (`43_kegg_pd/F46_kegg_pd`) | 43 | confirmed |

---

## Gaps

### A. Panels with no code in either repo

1. **Fig. 4H–M** (six panels) and **RF17 A–E**: the collaborator's 13-view MOFAcell model (glia + seven neuronal views). Only `inputs/neuronal_mast/MOFA_factor_weights.xlsx` is present. The in-house 7-view model (`36a–36d`, `F39_mofacell`, Supplementary Table 16) is a different model (factor numbering swapped). Edit instructions F2/F12/E2 ask for this code to be added to the release.
2. **Neuronal MAST DE** (collaborator): it feeds Fig. 5C (neuronal rows of the UpSets), ED9B, Supplementary Tables 15 and 21 (neuronal sheets) and the whole of **RF22** and **RF28**. The inputs are `inputs/neuronal_mast/*`. Neuronal subclustering (MSN-M/S, interneuron types) is also not in the snRNA-seq code.
3. **Hand-drawn schematics**: Fig. 1A, and the brain cartoon of Fig. 6C (its atlas UMAP inset comes from `analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb`).
4. **Original panels whose plotting code was not kept**:
   - **River plots of Fig. 2E/2F and 3E/3F**: no Sankey/alluvial code anywhere. The KEGG ridgelines come from Juanma's `*_Parkinson.ipynb`. Those notebooks only cover CN in PD donors, so the Pu half is not reproduced.
   - **Fig. 4C, 4D and ED7C** (Xenium per-replicate glia composition and the subpopulation correlation matrix).
   - **Hotspot module heatmaps Fig. 2G / 3G**: the snRNA-seq Hotspot run is not in any repo. `analysis/05_gene_modules/52_fig2e_3e_module_heatmaps.py` draws an equivalent figure, which is not placed.
   - **ED1A per-donor QC bar plot**: the QC flags are in Juanma's `QC_full_pipeline.ipynb`; the per-donor plot is not.
   - The Xenium original panels (Fig. 1E–H, 2B/C, 3B/C, 4A/4E, ED2, ED3A–C/F/G, ED7A/B) map to notebooks that compute and show these plots inline, mostly without save calls. Their confidence is therefore "likely".
5. **Supplementary Tables 2, 4 and 7**: original producers not found. Table 2 (population proportions) has no notebook. Tables 4 and 7 come from the snRNA-seq Hotspot run, which is not included. Tables 3, 5, 6 and 8 map to Juanma's annotation and KEGG notebooks; tables 2–8 are copied unchanged from the original 72-sheet workbook.
6. **Inputs without a producing script**:
   - `results/16_module_consistency/coupling_unique_genes_all.csv` (read by ST18).
   - `results/30_menon2026/donor_metadata.csv` (Menon Supplementary Table 1, placed by hand).
   - `results/30_astro_microglia_unbiased/gene_sets/*.json`, written by `analysis/_checks/getlibs.py` (not a pipeline step).
   - `DATA/DEGs/*_0226.csv`: the original Wilcoxon DEG lists, read by 13e (RF10B).
   - `deliverables/source/Extended_Data_Tables_original.xlsx`.
7. **Restricted inputs that cannot go public**: `genetics_uk_import/ (restricted, not public) ` is excluded from the snRNA-seq repo, yet three outputs depend on it:
   - ED1B / RF1: script 55 executes `build_response_figure.py` from that folder.
   - RF20: the genetics files.
   - ST1: the metadata consolidation.

   `Response_Figure_01_metadata_assembly` is also missing from `figures/response_figures/`.
