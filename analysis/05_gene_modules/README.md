# 05_gene_modules

Hotspot gene modules (UPR, Reactive) and their per-cell scores, in snRNA-seq and Xenium.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`02_cell_module_scores.ipynb`](02_cell_module_scores.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 02 | — | results display |
| [`02_cell_module_scores.py`](02_cell_module_scores.py) | revision | S. Marco Salas | Per-nucleus UPR/Reactive Hotspot module scores (astro, micro) with scanpy score_genes | — | manuscript |
| [`02b_hotspot_modules_by_subpopulation.py`](02b_hotspot_modules_by_subpopulation.py) | revision | S. Marco Salas | All Hotspot modules x astro/micro subpopulations: z-scored mean score + one-vs-rest AUROC (R1.11) | ED3E, RF13 – | manuscript |
| [`2_module_matching_sc_st.ipynb`](2_module_matching_sc_st.ipynb) | first round | S. Marco Salas | Gene overlap between snRNA-seq and Xenium Hotspot modules | ED3C | manuscript |
| [`52_fig2e_3e_module_heatmaps.py`](52_fig2e_3e_module_heatmaps.py) | revision | S. Marco Salas | F36 Hotspot modules redrawn in the layout of published Fig 2E/3E | 2G, 3G | additional |
| [`56_ed3d_xenium_modules_pd_vs_control.py`](56_ed3d_xenium_modules_pd_vs_control.py) | revision | S. Marco Salas | ED3D: Xenium Hotspot module scores PD vs control per donor (not per cell) | ED3D | manuscript |
| [`Astrocytes_Hotspot_Analysis.ipynb`](Astrocytes_Hotspot_Analysis.ipynb) | first round | J. M. Barba-Reyes | Tests of precomputed Hotspot module scores between astrocyte subpopulations | 2G | manuscript |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
