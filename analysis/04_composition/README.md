# 04_composition

Subpopulation abundance: PD vs control, caudate vs putamen, batch vs donor.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`08_composition_and_extras.ipynb`](08_composition_and_extras.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 08 | — | results display |
| [`08_composition_and_extras.py`](08_composition_and_extras.py) | revision | S. Marco Salas | CLR+MWU composition with BH; states by donor group (DAM); SVZC; lymphocytes; states vs nigral pathology | 2E, 3E | manuscript |
| [`28_batch_vs_donor_composition.py`](28_batch_vs_donor_composition.py) | revision | S. Marco Salas | Batch vs donor biology in snRNA subtype frequencies (R1.8) | — | response-only |
| [`34a_state_fractions_by_region.py`](34a_state_fractions_by_region.py) | revision | S. Marco Salas | State-level PD effect (Cohen d) by region: this study, Fullard/Menon transferred states | — | additional |
| [`34b_overview_figure.py`](34b_overview_figure.py) | revision | S. Marco Salas | Cohort overview figure (nine cohorts, regions, donors, metadata) | — | additional |
| [`34c_region_celltype_effects.py`](34c_region_celltype_effects.py) | revision | S. Marco Salas | PD effect by region class: per-dataset d, random-effects pooled, PD x region interaction | — | manuscript |
| [`34d_forest_figure.py`](34d_forest_figure.py) | revision | S. Marco Salas | Fig B forest: PD effect by region class, cell type, programme | 6G, RF24 E | manuscript |
| [`34e_state_forest_figure.py`](34e_state_forest_figure.py) | revision | S. Marco Salas | Fig C: PD difference in state fractions by region | — | additional |
| [`64_fig2d_3d_xenium_gm_composition.py`](64_fig2d_3d_xenium_gm_composition.py) | revision | S. Marco Salas | Fig 2D/3D: Xenium grey-matter subpopulation composition PD vs control (box plots, MWU on CLR) | 2D, 3D | manuscript |
| [`65_fig2a_3a_region_composition.py`](65_fig2a_3a_region_composition.py) | revision | S. Marco Salas | Fig 2A right / 3A right: snRNA subtype composition by region (box plots, paired Wilcoxon on CLR) | 2A middle, 3A middle | manuscript |
| [`Astrocytes_Compositional_Analysis_CLR.ipynb`](Astrocytes_Compositional_Analysis_CLR.ipynb) | first round | J. M. Barba-Reyes | Astrocyte CLR composition, PD vs control and sex per region | — | first round; redone in step 08 |
| [`Microglia_Compositional_Analysis_CLR.ipynb`](Microglia_Compositional_Analysis_CLR.ipynb) | first round | J. M. Barba-Reyes | Microglia CLR composition, PD vs control per region | — | first round; redone in step 08 |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
