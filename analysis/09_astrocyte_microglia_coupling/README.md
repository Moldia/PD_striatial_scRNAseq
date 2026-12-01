# 09_astrocyte_microglia_coupling

Correspondence of astrocyte and microglia states and their ligand–receptor communication.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`30a_state_rank_lists.py`](30a_state_rank_lists.py) | revision | S. Marco Salas | Genome-wide ranked gene lists per astro/micro subpopulation (Wilcoxon + donor-paired pseudobulk) | — | manuscript |
| [`30b_astro_microglia_correspondence.py`](30b_astro_microglia_correspondence.py) | revision | S. Marco Salas | Astro-micro correspondence: Spearman, top-N overlap, RRHO, pre-ranked GSEA; donor-group contrasts | — | manuscript |
| [`30c_correspondence_figures.py`](30c_correspondence_figures.py) | revision | S. Marco Salas | Response Figures 23/24: ranked-list correspondence and pathway-level GSEA | ED5G, ED5H, ED9C, ED9D, RF17 G–H, RF17 I–J, RF17 K–L | manuscript |
| [`31a_liana_expanded.py`](31a_liana_expanded.py) | revision | S. Marco Salas | LIANA rank_aggregate on all 36 subpopulations per condition / donor group (capped cells) | — | manuscript |
| [`31b_interaction_differential.py`](31b_interaction_differential.py) | revision | S. Marco Salas | Donor x region re-scoring of LIANA-prioritised interactions; covariate-adjusted OLS per contrast | — | manuscript |
| [`31c_liana_figure.py`](31c_liana_figure.py) | revision | S. Marco Salas | Response Figure 25 cell-cell communication | ED9E, ED9F, ED9G, ED9H, ED9I, ED9J, ED9K, RF18 A–H | manuscript |
| [`Glia_LIANA.ipynb`](Glia_LIANA.ipynb) | first round | J. M. Barba-Reyes | LIANA astrocyte × microglia communication (its specificity filter was inverted; see docs/KNOWN_ISSUES.md) | — | first round; redone in step 31a–c |
| [`liana_deg_Reactivity.ipynb`](liana_deg_Reactivity.ipynb) | exploratory | S. Marco Salas | LIANA + pyDESeq2 by Reactive group | — | additional (exploratory) |
| [`liana_deg_UPR.ipynb`](liana_deg_UPR.ipynb) | exploratory | S. Marco Salas | LIANA + pyDESeq2 by UPR group | — | additional (exploratory) |
| [`liana_deg_conditions.ipynb`](liana_deg_conditions.ipynb) | exploratory | S. Marco Salas | LIANA + pyDESeq2 + decoupler by condition | — | additional (exploratory) |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
