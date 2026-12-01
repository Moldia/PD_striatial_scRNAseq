# 06_donor_stratification

Donor × region groups (UPR-high, Reactive, Homeostatic) in snRNA-seq and spatial donor groups in Xenium; robustness and covariates.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`03_donor_classification_robustness.ipynb`](03_donor_classification_robustness.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 03 | — | results display |
| [`03_donor_classification_robustness.py`](03_donor_classification_robustness.py) | revision | S. Marco Salas | Donor x region classification UPR/Reactive/Other under 11 schemes + consensus final_group | RF16 C | manuscript |
| [`03b_units_heatmap.py`](03b_units_heatmap.py) | revision | S. Marco Salas | Redraw step-03 units x schemes heatmap as vector (no recomputation) | RF16 C | manuscript |
| [`03c_units_heatmap_square.py`](03c_units_heatmap_square.py) | revision | S. Marco Salas | Square version of units x schemes heatmap (F69) with condition/region strips | ED7I | manuscript |
| [`04_group_sensitivity_and_v1_comparison.py`](04_group_sensitivity_and_v1_comparison.py) | revision | S. Marco Salas | Sensitivity of group claims to flagged donors; donor-level groups; v1 vs revised labels; covariates by group | — | manuscript |
| [`04_group_sensitivity_v1.ipynb`](04_group_sensitivity_v1.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 04 | — | results display |
| [`0_patient_stratification.ipynb`](0_patient_stratification.ipynb) | first round | S. Marco Salas | First donor groups (AR1/AR2 > 10% of astrocytes) and composition plots; writes `complete_glia_with_patient_groups.h5ad`, the input of all numbered steps | — | upstream (makes the input objects) |
| [`12_covariates_explain_groups.py`](12_covariates_explain_groups.py) | revision | S. Marco Salas | Do covariates explain donor groups: univariate, variance partition/LMM, prediction AUC, GEE, technical QC | — | manuscript |
| [`19b_xenium_sources_of_variation_v2.py`](19b_xenium_sources_of_variation_v2.py) | revision | S. Marco Salas | Xenium GloScope sources-of-variation kNN benchmark with metadata v2; spatial group vs stage | ED8F, ED8G, RF11 A–B | manuscript |
| [`30_classification_schemes_figure.py`](30_classification_schemes_figure.py) | revision | S. Marco Salas | PD enrichment per programme per scheme (F33) + schematic of classification schemes (F34) | ED7G, ED7H, RF16 A, RF16 B | manuscript |
| [`40_upr_reactive_covariates.py`](40_upr_reactive_covariates.py) | revision | S. Marco Salas | UPR-Reactive separation after technical covariates (+ random-set null); Fullard LT fractions | — | manuscript |
| [`40b_separation_figures.py`](40b_separation_figures.py) | revision | S. Marco Salas | F42 separation after covariates; F43 Xenium caudate vs putamen spatial-group concordance | 6E, ED7J, RF23 E, RF24 D | manuscript |
| [`44a_xenium_neurons_prepare.py`](44a_xenium_neurons_prepare.py) | revision | S. Marco Salas | Xenium neurons: per-replicate counts/pseudobulks; GloScope with/without neurons (modes) | — | manuscript |
| [`44b_xenium_neurons_summary.py`](44b_xenium_neurons_summary.py) | revision | S. Marco Salas | Neurons in Xenium spatial donor groups: composition, expression, GloScope comparison (F48) | ED7D, ED7E, ED7F, RF29 A–H | manuscript |
| [`45_spatial_group_pd_enrichment.py`](45_spatial_group_pd_enrichment.py) | revision | S. Marco Salas | PD vs control imbalance across 4 Xenium spatial donor groups (chi2, Fisher, donor permutation, GEE) | — | manuscript |
| [`47_classification_table.py`](47_classification_table.py) | revision | S. Marco Salas | One table of donor-group classification (snRNA consensus + S0 + donor label + Xenium spatial group) | — | manuscript |
| [`53_fig4bef_figure.py`](53_fig4bef_figure.py) | revision | S. Marco Salas | Fig 4B Xenium spatial groups by PD/sex; 4E consensus classification; 4F composition by group | 4B, 4F, 4G | manuscript |
| [`patpy_sc-astros.ipynb`](patpy_sc-astros.ipynb) | exploratory | S. Marco Salas | GloScope trial on astrocytes | — | additional (exploratory) |
| [`patpy_sc-compositional.ipynb`](patpy_sc-compositional.ipynb) | exploratory | S. Marco Salas | GloScope / compositional representation trial | — | additional (exploratory) |
| [`patpy_sc.ipynb`](patpy_sc.ipynb) | exploratory | S. Marco Salas | GloScope sample representation trial on snRNA-seq | — | additional (exploratory) |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
