# analysis/

Every file of the analysis, by folder, in the order of the paper. **Origin**:
- `first round`: notebooks of the analysis before peer review;
- `revision`: numbered steps added or redone during the revision;
- `exploratory`: early trials, not used in the paper.

**Paper** lists the panels each file makes (from `docs/FIGURE_TO_CODE.md`; RF = Response Figure, ST = Supplementary Table). **Status** is explained in `docs/ANALYSIS_CATALOGUE.md`.

## [01_qc_and_object_assembly](01_qc_and_object_assembly/)

Quality control of the nuclei and assembly of the snRNA-seq objects; audits of the input objects.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `38a_glia_counts_audit.py` | revision | Audit layers['counts'] vs X-derived counts per population; write rebuilt oligo counts | — | infrastructure |
| `38c_oligo_old_vs_new.py` | revision | Old (layer counts) vs new (X-rebuilt) results comparison | — | infrastructure |
| `38d_obs_sex_alignment.py` | revision | Y-gene check: obs vs X alignment per nucleus/donor | — | infrastructure |
| `QC_full_pipeline.ipynb` | first round | Nucleus QC: metrics, Scrublet doublets, thresholds, counts–genes deviation, marker-contamination flags | ED1A | upstream (makes the input objects); manuscript |
| `loompy_to_anndata.ipynb` | first round | Converts the loom files to h5ad and combines glia, neurons and a reference object; the only record of how the combined snRNA-seq object was assembled | — | upstream (makes the input objects) |
| `process_to_anndata.ipynb` | exploratory | Combining objects and first astrocyte clustering trials | — | additional (exploratory) |

## [02_donor_metadata](02_donor_metadata/)

Donor metadata, cohort description and covariates.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `01_metadata_covariates.ipynb` | revision | Executed notebook showing the results of step 01 | — | results display |
| `01_metadata_covariates.py` | revision | Donor metadata table (ED Table 1 basis), age stats, PD vs control covariate tests | — | manuscript |
| `33c_clinical_extended_data_table.py` | revision | ED Table 12 clinical/pathological correlates of donor groups | ST12 | manuscript |
| `35a_th_metadata.py` | revision | Consolidate striatal TH IHC into donor metadata (creates metadata v3) | — | manuscript |
| `36_pmi_age_check.py` | revision | Could PMI/age explain Reactive PD association differences across cohorts? | — | additional |
| `55_response_fig1_metadata_assembly.py` | revision | Re-render Response Figure 1 (metadata assembly) by running imported build_response_figure.py with path/font substitutions | ED1B, RF1 A–C | response-only |

## [03_subclustering_and_annotation](03_subclustering_and_annotation/)

Subclustering and annotation of glial and non-neuronal cells; annotation quality and reference benchmarks.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `29a_cluster_stability.py` | revision | Silhouette, subsampling stability (Jaccard), Leiden ARI, donor presence of astro/micro subpopulations | — | manuscript |
| `29b_reference_benchmark.py` | revision | Benchmark vs Martirosyan 2024 and Siletti 2023: signatures both ways + label transfer | — | manuscript |
| `29c_annotation_benchmark_figure.py` | revision | Figure F35 annotation quality and benchmark | ED5A, ED5B, ED5C, ED5D, RF12 A–D | manuscript |
| `29d_class_silhouette.py` | revision | Silhouette of major cell classes in stored PC space | — | manuscript |
| `48_fig1d_summary.py` | revision | Fig 1D redrawn with LBD Braak: populations x cells x region x stage, snRNA and Xenium | 1C | manuscript |
| `49a_fig1bc_prepare.py` | revision | Recompute glia UMAP from X_pca; per-population gene stats | — | manuscript |
| `49b_fig1bc_figure.py` | revision | Fig 1B UMAP + frequencies, Fig 1C marker dot plot | 1B, 1D | manuscript |
| `4_match_celltypes_with_martirosyan.ipynb` | first round | Similarity of the subpopulations to the Martirosyan substantia nigra atlas | — | additional |
| `4_match_celltypes_with_siletti.ipynb` | first round | Similarity of the subpopulations to the Siletti non-neuronal atlas | — | additional |
| `51_fig2a_3a_marker_dotplots.py` | revision | Fig 2A/3A marker heatmaps redrawn as dot plots (original curated marker lists) | 2A right, 3A right | additional |
| `59a_bican_astro_download.py` | revision | Download BICAN/HMBA basal ganglia human raw h5ad + metadata; extract astrocytes | — | response-only |
| `59b_bican_astro_benchmark.py` | revision | Our astrocyte subpopulations vs BICAN clusters/subgroups (signatures, label transfer) | — | response-only |
| `59c_bican_astro_figure.py` | revision | Figure F59 BICAN astrocyte benchmark | RF12 H–L | response-only |
| `Astrocytes_Annotation_pipeline.ipynb` | first round | Astrocyte markers (pairwise Wilcoxon) and cluster → A0/AR1/AR2/WMA/ARP/SVZC/EC labels | 2A left | upstream (makes the input objects); manuscript |
| `Astrocytes_Clustering_pipeline.ipynb` | first round | Astrocyte HVGs, PCA, Harmony (batch), Louvain with re-splits, PAGA | 2A left | upstream (makes the input objects); manuscript |
| `Microglia_Annotation_pipeline.ipynb` | first round | Microglia markers and cluster → MH/MH_HSP/M1/DAM/PM labels, dendrogram | 3A left | upstream (makes the input objects); manuscript |
| `Microglia_Clustering_pipeline.ipynb` | first round | Microglia HVGs, PCA, Harmony (batch), Louvain, PAGA | 3A left | upstream (makes the input objects); manuscript |

## [04_composition](04_composition/)

Subpopulation abundance: PD vs control, caudate vs putamen, batch vs donor.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `08_composition_and_extras.ipynb` | revision | Executed notebook showing the results of step 08 | — | results display |
| `08_composition_and_extras.py` | revision | CLR+MWU composition with BH; states by donor group (DAM); SVZC; lymphocytes; states vs nigral pathology | 2E, 3E | manuscript |
| `28_batch_vs_donor_composition.py` | revision | Batch vs donor biology in snRNA subtype frequencies (R1.8) | — | response-only |
| `34a_state_fractions_by_region.py` | revision | State-level PD effect (Cohen d) by region: this study, Fullard/Menon transferred states | — | additional |
| `34b_overview_figure.py` | revision | Cohort overview figure (nine cohorts, regions, donors, metadata) | — | additional |
| `34c_region_celltype_effects.py` | revision | PD effect by region class: per-dataset d, random-effects pooled, PD x region interaction | — | manuscript |
| `34d_forest_figure.py` | revision | Fig B forest: PD effect by region class, cell type, programme | 6G, RF24 E | manuscript |
| `34e_state_forest_figure.py` | revision | Fig C: PD difference in state fractions by region | — | additional |
| `64_fig2d_3d_xenium_gm_composition.py` | revision | Fig 2D/3D: Xenium grey-matter subpopulation composition PD vs control (box plots, MWU on CLR) | 2D, 3D | manuscript |
| `65_fig2a_3a_region_composition.py` | revision | Fig 2A right / 3A right: snRNA subtype composition by region (box plots, paired Wilcoxon on CLR) | 2A middle, 3A middle | manuscript |
| `Astrocytes_Compositional_Analysis_CLR.ipynb` | first round | Astrocyte CLR composition, PD vs control and sex per region | — | first round; redone in step 08 |
| `Microglia_Compositional_Analysis_CLR.ipynb` | first round | Microglia CLR composition, PD vs control per region | — | first round; redone in step 08 |

## [05_gene_modules](05_gene_modules/)

Hotspot gene modules (UPR, Reactive) and their per-cell scores, in snRNA-seq and Xenium.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `02_cell_module_scores.ipynb` | revision | Executed notebook showing the results of step 02 | — | results display |
| `02_cell_module_scores.py` | revision | Per-nucleus UPR/Reactive Hotspot module scores (astro, micro) with scanpy score_genes | — | manuscript |
| `02b_hotspot_modules_by_subpopulation.py` | revision | All Hotspot modules x astro/micro subpopulations: z-scored mean score + one-vs-rest AUROC (R1.11) | ED3E, RF13 – | manuscript |
| `2_module_matching_sc_st.ipynb` | first round | Gene overlap between snRNA-seq and Xenium Hotspot modules | ED3C | manuscript |
| `52_fig2e_3e_module_heatmaps.py` | revision | F36 Hotspot modules redrawn in the layout of published Fig 2E/3E | 2G, 3G | additional |
| `56_ed3d_xenium_modules_pd_vs_control.py` | revision | ED3D: Xenium Hotspot module scores PD vs control per donor (not per cell) | ED3D | manuscript |
| `Astrocytes_Hotspot_Analysis.ipynb` | first round | Tests of precomputed Hotspot module scores between astrocyte subpopulations | 2G | manuscript |

## [06_donor_stratification](06_donor_stratification/)

Donor × region groups (UPR-high, Reactive, Homeostatic) in snRNA-seq and spatial donor groups in Xenium; robustness and covariates.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `03_donor_classification_robustness.ipynb` | revision | Executed notebook showing the results of step 03 | — | results display |
| `03_donor_classification_robustness.py` | revision | Donor x region classification UPR/Reactive/Other under 11 schemes + consensus final_group | RF16 C | manuscript |
| `03b_units_heatmap.py` | revision | Redraw step-03 units x schemes heatmap as vector (no recomputation) | RF16 C | manuscript |
| `03c_units_heatmap_square.py` | revision | Square version of units x schemes heatmap (F69) with condition/region strips | ED7I | manuscript |
| `04_group_sensitivity_and_v1_comparison.py` | revision | Sensitivity of group claims to flagged donors; donor-level groups; v1 vs revised labels; covariates by group | — | manuscript |
| `04_group_sensitivity_v1.ipynb` | revision | Executed notebook showing the results of step 04 | — | results display |
| `0_patient_stratification.ipynb` | first round | First donor groups (AR1/AR2 > 10% of astrocytes) and composition plots; writes `complete_glia_with_patient_groups.h5ad`, the input of all numbered steps | — | upstream (makes the input objects) |
| `12_covariates_explain_groups.py` | revision | Do covariates explain donor groups: univariate, variance partition/LMM, prediction AUC, GEE, technical QC | — | manuscript |
| `19b_xenium_sources_of_variation_v2.py` | revision | Xenium GloScope sources-of-variation kNN benchmark with metadata v2; spatial group vs stage | ED8F, ED8G, RF11 A–B | manuscript |
| `30_classification_schemes_figure.py` | revision | PD enrichment per programme per scheme (F33) + schematic of classification schemes (F34) | ED7G, ED7H, RF16 A, RF16 B | manuscript |
| `40_upr_reactive_covariates.py` | revision | UPR-Reactive separation after technical covariates (+ random-set null); Fullard LT fractions | — | manuscript |
| `40b_separation_figures.py` | revision | F42 separation after covariates; F43 Xenium caudate vs putamen spatial-group concordance | 6E, ED7J, RF23 E, RF24 D | manuscript |
| `44a_xenium_neurons_prepare.py` | revision | Xenium neurons: per-replicate counts/pseudobulks; GloScope with/without neurons (modes) | — | manuscript |
| `44b_xenium_neurons_summary.py` | revision | Neurons in Xenium spatial donor groups: composition, expression, GloScope comparison (F48) | ED7D, ED7E, ED7F, RF29 A–H | manuscript |
| `45_spatial_group_pd_enrichment.py` | revision | PD vs control imbalance across 4 Xenium spatial donor groups (chi2, Fisher, donor permutation, GEE) | — | manuscript |
| `47_classification_table.py` | revision | One table of donor-group classification (snRNA consensus + S0 + donor label + Xenium spatial group) | — | manuscript |
| `53_fig4bef_figure.py` | revision | Fig 4B Xenium spatial groups by PD/sex; 4E consensus classification; 4F composition by group | 4B, 4F, 4G | manuscript |
| `patpy_sc-astros.ipynb` | exploratory | GloScope trial on astrocytes | — | additional (exploratory) |
| `patpy_sc-compositional.ipynb` | exploratory | GloScope / compositional representation trial | — | additional (exploratory) |
| `patpy_sc.ipynb` | exploratory | GloScope sample representation trial on snRNA-seq | — | additional (exploratory) |

## [07_differential_expression](07_differential_expression/)

Differential expression: PD vs control and donor groups (MAST with donor random effect, edgeR pseudobulk; original Wilcoxon).

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `05_de_mast_pseudobulk.ipynb` | revision | Executed notebook showing the results of step 05 | — | results display |
| `05a_prepare_de_inputs.py` | revision | Build MAST/edgeR inputs per cell type x region (capped cells, pseudobulk, covariates) | — | manuscript |
| `05b_mast_edger.R` | revision | Covariate-aware DE: MAST fixed + MAST donor x region RE + edgeR pseudobulk (PD_vs_Control, UPR_vs_Other, Reactive_vs_Other) | — | manuscript |
| `05c_summarise_de.py` | revision | Summarise DE: DEG counts per method, method concordance, PD DEG partition | — | manuscript |
| `05d_edger_pseudobulk.R` | revision | edgeR QL pseudobulk DE only (fast, separate from MAST) | — | manuscript |
| `05e_mast_chunk.R` | revision | Chunked MAST_RE (gene chunks) + whole MAST_fixed for datasets exceeding 24 h | — | manuscript |
| `05f_mast_merge_chunks.py` | revision | Merge 05e MAST_RE chunks, BH over all genes | — | manuscript |
| `05g_edger_diagnostics.R` | revision | Why edgeR finds no DEGs: BCV, prior df, p-value enrichment per dataset | — | additional |
| `13a_pd_vs_control_edger_variants.R` | revision | edgeR PD-vs-control variants V1-V6 (dilution question) + BCV | — | manuscript |
| `13b_pd_vs_control_summary.py` | revision | Summarise PD-vs-control dilution; fate of original Wilcoxon DEGs (edgeR) | — | manuscript |
| `13c_mast_fast.R` | revision | Fast MAST PD-vs-control (capped cells) as quick answer while 05b runs | — | superseded |
| `13d_mast_variants.R` | revision | PD-vs-control variants V2-V6 refitted with MAST fixed + RE | — | response-only |
| `13e_fate_original_degs_mast.py` | revision | Fate of original Wilcoxon PD DEGs in MAST models (Response Fig 10B) | RF10 B | response-only |
| `1_deg_between_patient_groups-Copy1.ipynb` | first round | Group vs PD Wilcoxon DE, tiers, Venn/UpSet, GO | — | first round; redone in step 05, 13 |
| `28_fig4_de_programs.py` | revision | Old Fig 4G-I / ED6 redone with donor-level MAST_RE (regions combined): DEG tiers, Venn, GO, UpSet | RF10 D, RF10 E | manuscript |
| `34_fig2_3_deg_marker_overlap.py` | revision | Overlap of donor-level DEGs (MAST_RE) with subpopulation marker sheets (Fig 2F-G/3F-G, 2H/3H) | RF10 C | manuscript |
| `35_fig2_3_manuscript_panels.py` | revision | Manuscript Fig 2F-G/3F-G overlap bars and 2H/3H dot plots on donor-level DEGs | 2H, 3H, RF10 F | manuscript |
| `58_fig5abc_deg_glia_neurons.py` | revision | Fig 5A-C: DEG counts (non-neuronal + neurons), glial Venn + GO call-outs, UpSets; neuronal Venn (ED11A) | 5B, 5C, ED9B | manuscript |
| `58a_prepare_mast_inputs_lymph_epcs.py` | revision | MAST inputs for Lymphocytes and EpCs (as 32d) | — | manuscript |
| `58c_go_dotplots_neurons.py` | revision | GO BP dot plots for Venn categories: glia (ED9C) and neurons (ED11D) | — | manuscript |
| `5_deg_striatum_vs_caudate.ipynb` | first round | Caudate vs putamen DE in controls | — | additional |
| `Astrocytes_DEA_scanpy_Region.ipynb` | first round | Astrocyte PD vs control Wilcoxon DE (cell level) and overlap with markers | — | first round; redone in step 05, 13 |
| `Microglia_DEA_scanpy_Region.ipynb` | first round | Microglia PD vs control Wilcoxon DE and overlap with markers | — | first round; redone in step 05, 13 |

## [08_pathways_and_regulons](08_pathways_and_regulons/)

What the programs are: KEGG Parkinson's disease pathway, UPR branches, reactivity gene sets, transcription-factor regulons.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `09_upr_branch_hspa5.ipynb` | revision | Executed notebook showing the results of step 09 | — | results display |
| `09_upr_branch_hspa5.py` | revision | UPR branch / HSPA5 / heat-shock gene expression per subpopulation and donor group | — | manuscript |
| `09b_upr_dotplots.py` | revision | Dot plots of UPR-related genes for all glial subpopulations and populations | ED6A, RF21 A–B | manuscript |
| `35a_reactivity_genesets.py` | revision | Alternative reactivity gene sets (Hotspot, donor-group DEGs, state markers, Hallmark, curated) | — | additional |
| `35b_score_genesets.py` | revision | Score 35a gene sets on pseudobulk z per dataset (as 16) | — | additional |
| `35c_alt_reactivity_analysis.py` | revision | Do alternative reactivity sets track PD externally? effects, pooled, vs primary | — | additional |
| `35d_alt_reactivity_figures.py` | revision | Fig D heatmap / Fig E marker strength vs external PD effect | — | additional |
| `43_kegg_pd_categories.py` | revision | KEGG Parkinson disease set split into blocks; cell- and donor-level scores per state | — | manuscript |
| `43b_kegg_pd_figure.py` | revision | Figure F46 KEGG PD | ED6B, ED6C, RF32 A–C | manuscript |
| `61a_scenic_prepare.py` | revision | SCENIC step 1: counts/cells per lineage (astro, micro, oligodendroglia), GRN subsample | — | manuscript |
| `61b_scenic_grn_ctx.py` | revision | SCENIC step 2: GRNBoost2 + cisTarget per lineage x seed | — | manuscript |
| `61c_scenic_consensus_aucell.py` | revision | SCENIC step 3: consensus regulons (>=2/3 seeds) + AUCell | — | manuscript |
| `61d_regulon_analysis.py` | revision | SCENIC step 4: regulon tests (nuclei + sample level), figure F70 | ED9L, ED9M | manuscript |
| `Astrocytes_GRNs_Analysis.ipynb` | first round | pySCENIC regulons in astrocytes | — | additional |
| `Astrocytes_Parkinson.ipynb` | first round | KEGG Parkinson's disease gene-set score by astrocyte subpopulation | 2E | manuscript |
| `Microglia_Parkinson.ipynb` | first round | KEGG Parkinson's disease gene-set score by microglia subpopulation | 3E | manuscript |

## [09_astrocyte_microglia_coupling](09_astrocyte_microglia_coupling/)

Correspondence of astrocyte and microglia states and their ligand–receptor communication.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `30a_state_rank_lists.py` | revision | Genome-wide ranked gene lists per astro/micro subpopulation (Wilcoxon + donor-paired pseudobulk) | — | manuscript |
| `30b_astro_microglia_correspondence.py` | revision | Astro-micro correspondence: Spearman, top-N overlap, RRHO, pre-ranked GSEA; donor-group contrasts | — | manuscript |
| `30c_correspondence_figures.py` | revision | Response Figures 23/24: ranked-list correspondence and pathway-level GSEA | ED5G, ED5H, ED9C, ED9D, RF17 G–H, RF17 I–J, RF17 K–L | manuscript |
| `31a_liana_expanded.py` | revision | LIANA rank_aggregate on all 36 subpopulations per condition / donor group (capped cells) | — | manuscript |
| `31b_interaction_differential.py` | revision | Donor x region re-scoring of LIANA-prioritised interactions; covariate-adjusted OLS per contrast | — | manuscript |
| `31c_liana_figure.py` | revision | Response Figure 25 cell-cell communication | ED9E, ED9F, ED9G, ED9H, ED9I, ED9J, ED9K, RF18 A–H | manuscript |
| `Glia_LIANA.ipynb` | first round | LIANA astrocyte × microglia communication (its specificity filter was inverted; see docs/KNOWN_ISSUES.md) | — | first round; redone in step 31a–c |
| `liana_deg_Reactivity.ipynb` | exploratory | LIANA + pyDESeq2 by Reactive group | — | additional (exploratory) |
| `liana_deg_UPR.ipynb` | exploratory | LIANA + pyDESeq2 by UPR group | — | additional (exploratory) |
| `liana_deg_conditions.ipynb` | exploratory | LIANA + pyDESeq2 + decoupler by condition | — | additional (exploratory) |

## [10_multicellular_factors](10_multicellular_factors/)

Multicellular factor analysis (MOFAcell) across cell types.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `36a_mofacell_pseudobulk.py` | revision | Pseudobulk views per population for MOFAcell | — | manuscript |
| `36b_mofacell_run.py` | revision | MOFAcell (liana-py + muon MOFA2) fit; 3 robustness refits via args | — | manuscript |
| `36c_mofacell_analysis.py` | revision | MOFAcell factors vs programs/covariates; gene sharing across views; GSEA | — | manuscript |
| `36d_mofacell_figure.py` | revision | Figure F39 MOFAcell | RF17 A–E | manuscript |

## [11_neuropathology_and_clinical](11_neuropathology_and_clinical/)

Lewy body Braak stage, amyloid, TH innervation, nigral pathology, genetics, sex and clinical scores.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `19_braak_columns.py` | revision | Legacy Braak vs LBD/NFT Braak; snRNA composition vs LBD Braak; groups vs stage | 6A, RF5 A–D | manuscript |
| `19_braak_columns_metadata_v2.ipynb` | revision | Executed notebook showing the results of step 19 | — | results display |
| `20_amyloid_thal.py` | revision | Donor-level amyloid (Thal) vs donor groups; states/scores vs Thal | ED8J, ED8K, RF4 A–C | manuscript |
| `20b_amyloid_edger.R` | revision | edgeR QL + camera: amyloid+ vs amyloid- PD donors per cell type x region | — | superseded |
| `20c_amyloid_summary.py` | revision | Summarise 20b: DEG counts and gene-set shifts with amyloid | — | superseded |
| `22_amyloid_de_limma.R` | revision | limma-voom amyloid DE, regions pooled, donor blocking | — | manuscript |
| `22b_amyloid_de_plots.py` | revision | Volcano + GSEA prerank (Hallmark, modules) for amyloid limma DE | RF4 D–E | response-only |
| `23_amyloid_vs_reactive_genes.py` | revision | Amyloid-associated genes vs Reactive program definitions (modules, AR2/M1 markers, program DEGs) | ED8L, ED8M, RF4 F–G | manuscript |
| `24_braak_stage_contrasts.py` | revision | LB Braak stage table; composition/groups/program scores PD Braak 3 vs 4-5 vs controls | — | manuscript |
| `24b_braak_stage_de.R` | revision | limma-voom PD Braak 4-5 vs 3 per cell type (+camera) | — | manuscript |
| `24c_braak_stage_figure.py` | revision | Figure F31 LB Braak stage contrasts | ED8H, ED8I, RF6 A–G | manuscript |
| `24d_braak_stage_genes.py` | revision | Top genes + GSEA prerank for Braak 4-5 vs 3 | — | manuscript |
| `32_sex_upr_external.py` | revision | Is UPR male-biased in external cohorts? donor-level score by sex (+label-transfer fractions) | — | response-only |
| `35b_th_vs_glia.py` | revision | Striatal TH loss vs LB density/stage and glial state abundance | ED8N, ED8O, ED8P, ED8Q, ED8R, RF11 C–G | response-only |
| `35c_nigral_pathology_panels.py` | revision | Nigral pathology panels (SN depigmentation, NFT, duration, onset by group; states vs nigral) | ED8S, ED8T, ED8U, ED8V, ED8W, ED8X, RF11 H–M | manuscript |
| `35d_th_de.R` | revision | limma-voom TH depletion vs pseudobulk expression (4 cell types) | — | response-only |
| `35e_th_de_summary.py` | revision | Summary + Hallmark GSEA of TH-depletion DE (F38) | — | response-only |
| `39a_genetics_carrier.py` | revision | GBA1/LRRK2/SNCA carrier status by donor group from brain-bank WGS/NBA/LRRK2 array | — | response-only |
| `39b_genetics_figure.py` | revision | Figure F40 genetics carriers | RF20 A–E | response-only |
| `42_sex_upr_figure.py` | revision | Sex and UPR-high: male fraction by scheme, UPR by sex, external Cohen d (F45) | ED8E, ED10G, RF27 A–C | response-only |
| `46_menon_clinical_scores.py` | revision | Menon PD donors: UPR/Reactive scores vs MMSE, UPDRS, duration, dementia | — | response-only |
| `46b_clinical_figure.py` | revision | Response Figure 30 clinical meaning (F47) | ED10H, ED10I, ED10J, RF31 A–D | response-only |
| `46c_donor_level_group_clinical.py` | revision | Donor-level clinical/pathology comparison between donor groups | — | manuscript |
| `Glia_Braak_association_analysis.ipynb` | first round | CLR composition vs Braak stage (legacy column; redone in step 19) | — | first round; redone in step 19, 24 |

## [12_vascular_immune_and_ventricle](12_vascular_immune_and_ventricle/)

Vascular and immune cells, distance to vessels, subventricular-zone cells and the ventricle niche.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `21_ventricle_niche.py` | revision | Ventricle-adjacent tissue vs UPR calls: snRNA EpC/SVZC content; Xenium LV vs GM domains | — | manuscript |
| `32a_xenium_vascular_proximity.py` | revision | Xenium: distance of glial states to vessels; vascular/immune fractions PD vs control | — | manuscript |
| `32b_vascular_immune_de.py` | revision | Donor-level PyDESeq2 DE + GSEA in vascular/immune cell types | — | manuscript |
| `32c_vascular_immune_figure.py` | revision | Response Figure 26 vascular and immune alterations | ED6F, ED6G, ED6H, ED6I, ED6J, ED6K, RF19 A–G | manuscript |
| `32d_prepare_mast_inputs.py` | revision | MAST inputs for vascular/immune cell types (05a format) | — | manuscript |
| `32e_vascular_immune_mast_summary.py` | revision | Summarise MAST_RE for vascular/immune: Stouffer across regions + GSEA; DESeq2 concordance | — | manuscript |
| `41a_svzc_prepare.py` | revision | SVZC (caudate) DE inputs, per-cell scores, per-sample fractions | — | manuscript |
| `41b_svzc_summary.py` | revision | SVZC composition, scores and DE summary (F44) | RF26 A–F | manuscript |
| `57_ed6_vascular_immune_subtypes.py` | revision | ED6 A-D: vascular and lymphocyte subtype UMAP, marker dot plot, abundance box plots | ED6D, ED6E | manuscript |

## [13_multiregion_and_external_cohorts](13_multiregion_and_external_cohorts/)

The programs in the multi-region atlas and in eight independent PD cohorts.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `06_external_validation.ipynb` | revision | Executed notebook showing the results of step 06 | — | results display |
| `06a_external_build_and_score.py` | revision | Build public PD datasets (Xu, Zhu, Wang, Smajic, Kamath, Martirosyan, Fullard), find astro/micro, score modules | — | manuscript |
| `06b_external_summary.py` | revision | Summarise external validation: PD vs control, UPR-Reactive anticorrelation, Fullard intra-donor consistency | — | superseded |
| `06c_fullard_consistency_null.py` | revision | Random-gene-set null for Fullard intra-donor cross-region consistency | — | superseded |
| `14_fullard_projection_robustness.py` | revision | Fullard projection checks: module coherence, per-gene PD t, label transfer of our subpopulations to Fullard | — | manuscript |
| `16_module_consistency_and_reactive.py` | revision | Module coverage/coherence/PD association per dataset on pseudobulk z (this study + 8 cohorts) | — | manuscript |
| `16b_random_geneset_nulls.py` | revision | Expression-matched random gene-set nulls for P2/P3/P6 properties | — | manuscript |
| `16c_coupling_without_shared_genes.py` | revision | Astro-micro coupling recomputed without genes shared by the paired modules | — | additional |
| `17_reproducibility_scorecard.py` | revision | Reproducibility scorecard P1-P6 per dataset | — | manuscript |
| `29_copathology_external.py` | revision | AD/dementia co-pathology in external datasets vs programmes (Xu AD arm, Wang PDD, Kamath LBD, Martirosyan CERAD) | — | response-only |
| `29e_external_state_benchmark.py` | revision | Our astro/micro states in Menon putamen, Xu, Smajic: independent clustering + label transfer + PD association | — | manuscript |
| `29f_external_upper_tail.py` | revision | Upper-tail binomial test of transferred states in external datasets | — | manuscript |
| `29g_external_benchmark_figure.py` | revision | Figure F37 external benchmark | ED5E, ED5F, RF12 E–F | manuscript |
| `30a_menon2026_obs.py` | revision | Read Menon 2026 obs only (4.5M nuclei) for inspection | — | manuscript |
| `30b_menon2026_score.py` | revision | Score UPR/Reactive modules in Menon 2026 astrocytes/microglia (raw counts, row blocks) | — | manuscript |
| `30c_menon2026_copathology.py` | revision | Menon: PD vs control and AD co-pathology vs programmes (donor-level) | — | manuscript |
| `30d_compare_with_own_cohort.py` | revision | Side-by-side score-vs-amyloid tests: own cohort vs Menon | — | additional |
| `30e_menon2026_figure.py` | revision | Menon 2026 figure (PD vs control, co-pathology, by donor group) | — | manuscript |
| `30g_menon2026_multicellular.py` | revision | Menon: astro-micro co-variation, separation, cross-region consistency | — | additional |
| `31_menon2026_label_transfer.py` | revision | Projection-free label transfer of our states to Menon putamen/SN; PD vs control and co-pathology | — | manuscript |
| `33_menon_counts_cache.py` | revision | Cache Menon astro/micro raw counts as h5ad for module-consistency pipeline | — | manuscript |
| `37_per_dataset_reactive_plots.py` | revision | Per-dataset/per-region/per-bank views of Reactive vs PD (Fig F-H) | — | additional |
| `3_match_modules_to_multiregion_pd.ipynb` | first round | Projects the modules onto the multi-region atlas; writes `multiregion_sc/*_with_modules.h5ad` | 6C | upstream (makes the input objects); manuscript |
| `52_fig6bc_figure.py` | revision | Fig 6B subtype CLR across LBD Braak; Fig 6C multiregion schematic | 6B | manuscript |
| `54_fig6f_fullard_donor_heatmap.py` | revision | Fig 6F donor x region module-score heatmaps (Fullard, Menon) | — | manuscript |

## [14_spatial_maps_and_domains](14_spatial_maps_and_domains/)

Xenium whole-section maps and tissue-domain composition.

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `27_spatial_multipanel.py` | revision | Whole-section + ROI maps of glial subtypes and markers (5 candidate sets) | ED4A, RF8 – | manuscript |
| `27a_spatial_prepare.py` | revision | Cache Xenium coordinates, labels, glial expression, replicate table (spatial donor group) | — | manuscript |
| `50a_xenium_domains_prepare.py` | revision | Light per-cell Xenium table (replicate, region, PD, population, domain, coords) | — | manuscript |
| `50b_fig1fgh_figure.py` | revision | Fig 1F spatial maps, 1G domain composition, 1H populations per domain | — | manuscript |

## [15_snRNAseq_vs_xenium](15_snRNAseq_vs_xenium/)

Can the Xenium panel resolve the snRNA-seq subpopulations, and do both modalities agree?

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `07_prior_crossmodal_panel_results.ipynb` | revision | Executed notebook showing the results of step 07 | — | results display |
| `26a_panel_sufficiency_snrna.py` | revision | Is the 366-gene Xenium panel enough? snRNA classifiers all genes vs panel vs random sets | — | manuscript |
| `26b_panel_transfer_xenium.py` | revision | snRNA->Xenium label transfer on panel genes (classifier + Harmony/kNN) vs independent Xenium annotation | — | manuscript |
| `26c_panel_sufficiency_figure.py` | revision | Figure F32 panel sufficiency | RF7 A–F | manuscript |
| `63_xenium_snrna_frequency_agreement.py` | revision | snRNA vs Xenium subtype frequencies: Spearman bars (annotation and transferred labels) | RF9 A | response-only |
| `6_xenium_panel_sufficiency.ipynb` | revision | Figures of the panel-sufficiency checks 6–8 | — | response-only |
| `6_xenium_panel_sufficiency.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6_xenium_panel_sufficiency_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6b_xenium_panel_silhouette_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6c_xenium_panel_umap.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6c_xenium_panel_umap_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6d_xenium_panel_harmony.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6d_xenium_panel_harmony_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6e_xenium_panel_harmony_extended_sweep.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6e_xenium_panel_harmony_extended_sweep.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6f_astro_independent.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6f_astro_independent_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6g_astro_independent_harmony.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `6g_astro_independent_harmony_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `7_signature_concordance.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `7_signature_concordance_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `8_composition_divergence.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `8_composition_divergence_run.py` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `8b_composition_divergence_glia.sbatch` | revision | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| `8b_composition_divergence_glia_run.py` | revision | Revised Part 8: composition divergence, restricted to true glial cell types only in BOTH | — | ? |

## [16_figures_tables_reports](16_figures_tables_reports/)

Assembly of figures, Supplementary Tables, colour maps and reports from the results (no new statistics).

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `10_report_figures.py` | revision | Summary figures F01-F22 (+F17b) for the report from step 01-17 tables | 6D, 6F, ED1C, ED5I, ED7K, ED8A, ED8B, ED8C, ED8D, ED9A, ED10A, ED10B … | manuscript |
| `11_build_report_html.py` | revision | Self-contained HTML of reports/REVISION_REPORT.md | — | infrastructure |
| `15_build_deck.py` | revision | Revision highlights deck (PDF + PPTX) | — | infrastructure |
| `18_build_response_panels_html.py` | revision | HTML page of every reviewer comment with traffic-light status and panels | — | infrastructure |
| `18_response_panels_template.html` | revision | HTML template for script 18 | — | infrastructure |
| `25_assemble_response_figures.py` | revision | Assemble Response Figures from panel PDFs (SPEC = composition/numbering) | — | infrastructure |
| `33_reorganise_extended_data_tables.py` | revision | Split original 72-sheet ED workbook into ED Tables 1-8 with legend sheets + index | ST2 | manuscript |
| `33b_new_extended_data_tables.py` | revision | ED Tables 9-11 (astro-micro correspondence, LIANA, vascular/immune) | ST9 | manuscript |
| `34f_integrated_figures.py` | revision | Re-run 10's cross-dataset figures with Menon 2026 into figures/34_integrated | — | manuscript |
| `47_figure_mockups.py` | revision | Mock-ups of main/ED figure layout (rev/orig/redo/new/stale boxes) + RESPONSE_ONLY page | — | infrastructure |
| `60_export_color_maps.py` | revision | Export manuscript colour codes (snRNA + Xenium) as xlsx/json/py | — | infrastructure |
| `62_extended_data_tables_revision.py` | revision | Build Supplementary Tables 1-21 (legend sheets, anonymised) from results + copied ED Tables 2-12 | — | manuscript |
| `99_check_figure_pdfs.py` | revision | Audit figure PDFs: embedded fonts, Type 3, non-Arial, outlined text | — | infrastructure |
| `_build_notebooks.py` | revision | Builds the executed notebooks of steps 01–09 and 19 | — | response-only |

## [17_exploratory](17_exploratory/)

Exploratory analyses not used in the paper (kept as additional analyses).

| file | origin | what it does | paper | status |
|---|---|---|---|---|
| `0_download_gse68719.ipynb` | exploratory | Downloads bulk RNA-seq GSE68719 | — | additional (exploratory) |
| `1_signature_scoring.ipynb` | exploratory | Scores the programs in bulk RNA-seq (composition confounds it; not used) | — | additional (exploratory) |
| `sccelffie.ipynb` | exploratory | scCellFie metabolic task scores | — | additional (exploratory) |

## [_shared](_shared/)

`common.py` (paths, metadata loader, donor codes, unit table, BH correction, `glia_counts()` fix for the stored counts), `style.py` (Arial, editable-PDF settings, manuscript palettes), `color_maps/` (exported colour codes).

## [_checks](_checks/)

Small check scripts used during the revision: input audits (QC columns, counts layer, sex labels, label transfer), ID and font audits, quick looks at single results, and `getlibs.py`, which downloads the gene-set libraries that several steps need.

