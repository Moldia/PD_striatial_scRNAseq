# sc_exploration

snRNA-seq analyses outside `revision/`. The folder keeps the name and layout of the project folder, because revision code refers to it: for example, step 26a reads `sc_exploration/results/xenium_panel_sufficiency/common_genes.csv`.

| file | author | what it does | paper | status |
|---|---|---|---|---|
| `juanma_original_code/` | J. M. Barba-Reyes | QC, glial subclustering and annotation, CLR composition, DEG, KEGG PD, Hotspot tests, pySCENIC, LIANA, Braak association (see its README) | Fig. 1–3, ED 3 | original; composition, DE, Braak and LIANA were redone in `revision/` (see `docs/KNOWN_ISSUES.md` item 4) |
| `0_patient_stratification.ipynb` | S. Marco Salas | Original donor groups (AR1 / AR2 > 10% of astrocytes) and composition plots. **Writes `complete_glia_with_patient_groups.h5ad`**, the input of every revision step | original Fig. 4F | groups redefined in `revision/scripts/03` (donor × region, 11 schemes, consensus) |
| `1_deg_between_patient_groups-Copy1.ipynb` | S. Marco Salas | Group vs PD Wilcoxon DE, tiers, Venn/UpSet, GO | original Fig. 2F–G, 3H, 4G–I | replaced by MAST/edgeR (`revision/05*`, `13*`); `13e` follows the original DEGs under MAST |
| `2_module_matching_sc_st.ipynb` | S. Marco Salas | Jaccard overlap between snRNA-seq and Xenium Hotspot modules | ED 3 | current |
| `3_match_modules_to_multiregion_pd.ipynb` | S. Marco Salas | Projects the modules onto the multi-region atlas; writes `multiregion_sc/*_with_modules.h5ad` | original Fig. 5C–G | redone in `revision/06*`, `14`, `16*`, `17` (module m22, consistency before projection, random-gene-set nulls) |
| `4_match_celltypes_with_{martirosyan,siletti}.ipynb` | S. Marco Salas | Cell-type similarity to two reference atlases | — | support for R1.11; extended in `revision/29b` |
| `5_deg_striatum_vs_caudate.ipynb` | S. Marco Salas | Caudate vs putamen DE in controls | — | additional |
| `6_xenium_panel_sufficiency*.{py,ipynb,sbatch}`, `6b`–`6g`, `7_*`, `8*` | S. Marco Salas | Can the 366-gene Xenium panel resolve the snRNA-seq subpopulations (classifiers, silhouettes, UMAP/Harmony sweeps, independent astrocyte clustering)? snRNA-seq vs Xenium signature concordance and composition divergence | Response (R1.6, R1.8) | revision-era support; summarised in `revision/notebooks/07_*`, extended in `revision/26*` |
| `prior_tests/` | S. Marco Salas | exploratory notebooks (see its README) | — | additional / exploratory |

Generated files (`results/`, `plots/`, `figures/`, `logs/`) are not tracked.
