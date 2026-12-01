# 08_pathways_and_regulons

What the programs are: KEGG Parkinson's disease pathway, UPR branches, reactivity gene sets, transcription-factor regulons.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`09_upr_branch_hspa5.ipynb`](09_upr_branch_hspa5.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 09 | — | results display |
| [`09_upr_branch_hspa5.py`](09_upr_branch_hspa5.py) | revision | S. Marco Salas | UPR branch / HSPA5 / heat-shock gene expression per subpopulation and donor group | — | manuscript |
| [`09b_upr_dotplots.py`](09b_upr_dotplots.py) | revision | S. Marco Salas | Dot plots of UPR-related genes for all glial subpopulations and populations | ED6A, RF21 A–B | manuscript |
| [`35a_reactivity_genesets.py`](35a_reactivity_genesets.py) | revision | S. Marco Salas | Alternative reactivity gene sets (Hotspot, donor-group DEGs, state markers, Hallmark, curated) | — | additional |
| [`35b_score_genesets.py`](35b_score_genesets.py) | revision | S. Marco Salas | Score 35a gene sets on pseudobulk z per dataset (as 16) | — | additional |
| [`35c_alt_reactivity_analysis.py`](35c_alt_reactivity_analysis.py) | revision | S. Marco Salas | Do alternative reactivity sets track PD externally? effects, pooled, vs primary | — | additional |
| [`35d_alt_reactivity_figures.py`](35d_alt_reactivity_figures.py) | revision | S. Marco Salas | Fig D heatmap / Fig E marker strength vs external PD effect | — | additional |
| [`43_kegg_pd_categories.py`](43_kegg_pd_categories.py) | revision | S. Marco Salas | KEGG Parkinson disease set split into blocks; cell- and donor-level scores per state | — | manuscript |
| [`43b_kegg_pd_figure.py`](43b_kegg_pd_figure.py) | revision | S. Marco Salas | Figure F46 KEGG PD | ED6B, ED6C, RF32 A–C | manuscript |
| [`61a_scenic_prepare.py`](61a_scenic_prepare.py) | revision | S. Marco Salas | SCENIC step 1: counts/cells per lineage (astro, micro, oligodendroglia), GRN subsample | — | manuscript |
| [`61b_scenic_grn_ctx.py`](61b_scenic_grn_ctx.py) | revision | S. Marco Salas | SCENIC step 2: GRNBoost2 + cisTarget per lineage x seed | — | manuscript |
| [`61c_scenic_consensus_aucell.py`](61c_scenic_consensus_aucell.py) | revision | S. Marco Salas | SCENIC step 3: consensus regulons (>=2/3 seeds) + AUCell | — | manuscript |
| [`61d_regulon_analysis.py`](61d_regulon_analysis.py) | revision | S. Marco Salas | SCENIC step 4: regulon tests (nuclei + sample level), figure F70 | ED9L, ED9M | manuscript |
| [`Astrocytes_GRNs_Analysis.ipynb`](Astrocytes_GRNs_Analysis.ipynb) | first round | J. M. Barba-Reyes | pySCENIC regulons in astrocytes | — | additional |
| [`Astrocytes_Parkinson.ipynb`](Astrocytes_Parkinson.ipynb) | first round | J. M. Barba-Reyes | KEGG Parkinson's disease gene-set score by astrocyte subpopulation | 2E | manuscript |
| [`Microglia_Parkinson.ipynb`](Microglia_Parkinson.ipynb) | first round | J. M. Barba-Reyes | KEGG Parkinson's disease gene-set score by microglia subpopulation | 3E | manuscript |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
