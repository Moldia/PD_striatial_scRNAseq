# 13_multiregion_and_external_cohorts

The programs in the multi-region atlas and in eight independent PD cohorts.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`06_external_validation.ipynb`](06_external_validation.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 06 | — | results display |
| [`06a_external_build_and_score.py`](06a_external_build_and_score.py) | revision | S. Marco Salas | Build public PD datasets (Xu, Zhu, Wang, Smajic, Kamath, Martirosyan, Fullard), find astro/micro, score modules | — | manuscript |
| [`06b_external_summary.py`](06b_external_summary.py) | revision | S. Marco Salas | Summarise external validation: PD vs control, UPR-Reactive anticorrelation, Fullard intra-donor consistency | — | superseded |
| [`06c_fullard_consistency_null.py`](06c_fullard_consistency_null.py) | revision | S. Marco Salas | Random-gene-set null for Fullard intra-donor cross-region consistency | — | superseded |
| [`14_fullard_projection_robustness.py`](14_fullard_projection_robustness.py) | revision | S. Marco Salas | Fullard projection checks: module coherence, per-gene PD t, label transfer of our subpopulations to Fullard | — | manuscript |
| [`16_module_consistency_and_reactive.py`](16_module_consistency_and_reactive.py) | revision | S. Marco Salas | Module coverage/coherence/PD association per dataset on pseudobulk z (this study + 8 cohorts) | — | manuscript |
| [`16b_random_geneset_nulls.py`](16b_random_geneset_nulls.py) | revision | S. Marco Salas | Expression-matched random gene-set nulls for P2/P3/P6 properties | — | manuscript |
| [`16c_coupling_without_shared_genes.py`](16c_coupling_without_shared_genes.py) | revision | S. Marco Salas | Astro-micro coupling recomputed without genes shared by the paired modules | — | additional |
| [`17_reproducibility_scorecard.py`](17_reproducibility_scorecard.py) | revision | S. Marco Salas | Reproducibility scorecard P1-P6 per dataset | — | manuscript |
| [`29_copathology_external.py`](29_copathology_external.py) | revision | S. Marco Salas | AD/dementia co-pathology in external datasets vs programmes (Xu AD arm, Wang PDD, Kamath LBD, Martirosyan CERAD) | — | response-only |
| [`29e_external_state_benchmark.py`](29e_external_state_benchmark.py) | revision | S. Marco Salas | Our astro/micro states in Menon putamen, Xu, Smajic: independent clustering + label transfer + PD association | — | manuscript |
| [`29f_external_upper_tail.py`](29f_external_upper_tail.py) | revision | S. Marco Salas | Upper-tail binomial test of transferred states in external datasets | — | manuscript |
| [`29g_external_benchmark_figure.py`](29g_external_benchmark_figure.py) | revision | S. Marco Salas | Figure F37 external benchmark | ED5E, ED5F, RF12 E–F | manuscript |
| [`30a_menon2026_obs.py`](30a_menon2026_obs.py) | revision | S. Marco Salas | Read Menon 2026 obs only (4.5M nuclei) for inspection | — | manuscript |
| [`30b_menon2026_score.py`](30b_menon2026_score.py) | revision | S. Marco Salas | Score UPR/Reactive modules in Menon 2026 astrocytes/microglia (raw counts, row blocks) | — | manuscript |
| [`30c_menon2026_copathology.py`](30c_menon2026_copathology.py) | revision | S. Marco Salas | Menon: PD vs control and AD co-pathology vs programmes (donor-level) | — | manuscript |
| [`30d_compare_with_own_cohort.py`](30d_compare_with_own_cohort.py) | revision | S. Marco Salas | Side-by-side score-vs-amyloid tests: own cohort vs Menon | — | additional |
| [`30e_menon2026_figure.py`](30e_menon2026_figure.py) | revision | S. Marco Salas | Menon 2026 figure (PD vs control, co-pathology, by donor group) | — | manuscript |
| [`30g_menon2026_multicellular.py`](30g_menon2026_multicellular.py) | revision | S. Marco Salas | Menon: astro-micro co-variation, separation, cross-region consistency | — | additional |
| [`31_menon2026_label_transfer.py`](31_menon2026_label_transfer.py) | revision | S. Marco Salas | Projection-free label transfer of our states to Menon putamen/SN; PD vs control and co-pathology | — | manuscript |
| [`33_menon_counts_cache.py`](33_menon_counts_cache.py) | revision | S. Marco Salas | Cache Menon astro/micro raw counts as h5ad for module-consistency pipeline | — | manuscript |
| [`37_per_dataset_reactive_plots.py`](37_per_dataset_reactive_plots.py) | revision | S. Marco Salas | Per-dataset/per-region/per-bank views of Reactive vs PD (Fig F-H) | — | additional |
| [`3_match_modules_to_multiregion_pd.ipynb`](3_match_modules_to_multiregion_pd.ipynb) | first round | S. Marco Salas | Projects the modules onto the multi-region atlas; writes `multiregion_sc/*_with_modules.h5ad` | 6C | upstream (makes the input objects); manuscript |
| [`52_fig6bc_figure.py`](52_fig6bc_figure.py) | revision | S. Marco Salas | Fig 6B subtype CLR across LBD Braak; Fig 6C multiregion schematic | 6B | manuscript |
| [`54_fig6f_fullard_donor_heatmap.py`](54_fig6f_fullard_donor_heatmap.py) | revision | S. Marco Salas | Fig 6F donor x region module-score heatmaps (Fullard, Menon) | — | manuscript |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
