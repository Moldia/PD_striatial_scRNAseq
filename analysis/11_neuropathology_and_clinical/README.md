# 11_neuropathology_and_clinical

Lewy body Braak stage, amyloid, TH innervation, nigral pathology, genetics, sex and clinical scores.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`19_braak_columns.py`](19_braak_columns.py) | revision | S. Marco Salas | Legacy Braak vs LBD/NFT Braak; snRNA composition vs LBD Braak; groups vs stage | 6A, RF5 A–D | manuscript |
| [`19_braak_columns_metadata_v2.ipynb`](19_braak_columns_metadata_v2.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 19 | — | results display |
| [`20_amyloid_thal.py`](20_amyloid_thal.py) | revision | S. Marco Salas | Donor-level amyloid (Thal) vs donor groups; states/scores vs Thal | ED8J, ED8K, RF4 A–C | manuscript |
| [`20b_amyloid_edger.R`](20b_amyloid_edger.R) | revision | S. Marco Salas | edgeR QL + camera: amyloid+ vs amyloid- PD donors per cell type x region | — | superseded |
| [`20c_amyloid_summary.py`](20c_amyloid_summary.py) | revision | S. Marco Salas | Summarise 20b: DEG counts and gene-set shifts with amyloid | — | superseded |
| [`22_amyloid_de_limma.R`](22_amyloid_de_limma.R) | revision | S. Marco Salas | limma-voom amyloid DE, regions pooled, donor blocking | — | manuscript |
| [`22b_amyloid_de_plots.py`](22b_amyloid_de_plots.py) | revision | S. Marco Salas | Volcano + GSEA prerank (Hallmark, modules) for amyloid limma DE | RF4 D–E | response-only |
| [`23_amyloid_vs_reactive_genes.py`](23_amyloid_vs_reactive_genes.py) | revision | S. Marco Salas | Amyloid-associated genes vs Reactive program definitions (modules, AR2/M1 markers, program DEGs) | ED8L, ED8M, RF4 F–G | manuscript |
| [`24_braak_stage_contrasts.py`](24_braak_stage_contrasts.py) | revision | S. Marco Salas | LB Braak stage table; composition/groups/program scores PD Braak 3 vs 4-5 vs controls | — | manuscript |
| [`24b_braak_stage_de.R`](24b_braak_stage_de.R) | revision | S. Marco Salas | limma-voom PD Braak 4-5 vs 3 per cell type (+camera) | — | manuscript |
| [`24c_braak_stage_figure.py`](24c_braak_stage_figure.py) | revision | S. Marco Salas | Figure F31 LB Braak stage contrasts | ED8H, ED8I, RF6 A–G | manuscript |
| [`24d_braak_stage_genes.py`](24d_braak_stage_genes.py) | revision | S. Marco Salas | Top genes + GSEA prerank for Braak 4-5 vs 3 | — | manuscript |
| [`32_sex_upr_external.py`](32_sex_upr_external.py) | revision | S. Marco Salas | Is UPR male-biased in external cohorts? donor-level score by sex (+label-transfer fractions) | — | response-only |
| [`35b_th_vs_glia.py`](35b_th_vs_glia.py) | revision | S. Marco Salas | Striatal TH loss vs LB density/stage and glial state abundance | ED8N, ED8O, ED8P, ED8Q, ED8R, RF11 C–G | response-only |
| [`35c_nigral_pathology_panels.py`](35c_nigral_pathology_panels.py) | revision | S. Marco Salas | Nigral pathology panels (SN depigmentation, NFT, duration, onset by group; states vs nigral) | ED8S, ED8T, ED8U, ED8V, ED8W, ED8X, RF11 H–M | manuscript |
| [`35d_th_de.R`](35d_th_de.R) | revision | S. Marco Salas | limma-voom TH depletion vs pseudobulk expression (4 cell types) | — | response-only |
| [`35e_th_de_summary.py`](35e_th_de_summary.py) | revision | S. Marco Salas | Summary + Hallmark GSEA of TH-depletion DE (F38) | — | response-only |
| [`39a_genetics_carrier.py`](39a_genetics_carrier.py) | revision | S. Marco Salas | GBA1/LRRK2/SNCA carrier status by donor group from brain-bank WGS/NBA/LRRK2 array | — | response-only |
| [`39b_genetics_figure.py`](39b_genetics_figure.py) | revision | S. Marco Salas | Figure F40 genetics carriers | RF20 A–E | response-only |
| [`42_sex_upr_figure.py`](42_sex_upr_figure.py) | revision | S. Marco Salas | Sex and UPR-high: male fraction by scheme, UPR by sex, external Cohen d (F45) | ED8E, ED10G, RF27 A–C | response-only |
| [`46_menon_clinical_scores.py`](46_menon_clinical_scores.py) | revision | S. Marco Salas | Menon PD donors: UPR/Reactive scores vs MMSE, UPDRS, duration, dementia | — | response-only |
| [`46b_clinical_figure.py`](46b_clinical_figure.py) | revision | S. Marco Salas | Response Figure 30 clinical meaning (F47) | ED10H, ED10I, ED10J, RF31 A–D | response-only |
| [`46c_donor_level_group_clinical.py`](46c_donor_level_group_clinical.py) | revision | S. Marco Salas | Donor-level clinical/pathology comparison between donor groups | — | manuscript |
| [`Glia_Braak_association_analysis.ipynb`](Glia_Braak_association_analysis.ipynb) | first round | J. M. Barba-Reyes | CLR composition vs Braak stage (legacy column; redone in step 19) | — | first round; redone in step 19, 24 |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
