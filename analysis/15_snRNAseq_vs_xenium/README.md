# 15_snRNAseq_vs_xenium

Can the Xenium panel resolve the snRNA-seq subpopulations, and do both modalities agree?

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`07_prior_crossmodal_panel_results.ipynb`](07_prior_crossmodal_panel_results.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 07 | — | results display |
| [`26a_panel_sufficiency_snrna.py`](26a_panel_sufficiency_snrna.py) | revision | S. Marco Salas | Is the 366-gene Xenium panel enough? snRNA classifiers all genes vs panel vs random sets | — | manuscript |
| [`26b_panel_transfer_xenium.py`](26b_panel_transfer_xenium.py) | revision | S. Marco Salas | snRNA->Xenium label transfer on panel genes (classifier + Harmony/kNN) vs independent Xenium annotation | — | manuscript |
| [`26c_panel_sufficiency_figure.py`](26c_panel_sufficiency_figure.py) | revision | S. Marco Salas | Figure F32 panel sufficiency | RF7 A–F | manuscript |
| [`63_xenium_snrna_frequency_agreement.py`](63_xenium_snrna_frequency_agreement.py) | revision | S. Marco Salas | snRNA vs Xenium subtype frequencies: Spearman bars (annotation and transferred labels) | RF9 A | response-only |
| [`6_xenium_panel_sufficiency.ipynb`](6_xenium_panel_sufficiency.ipynb) | revision | S. Marco Salas | Figures of the panel-sufficiency checks 6–8 | — | response-only |
| [`6_xenium_panel_sufficiency.sbatch`](6_xenium_panel_sufficiency.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6_xenium_panel_sufficiency_run.py`](6_xenium_panel_sufficiency_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6b_xenium_panel_silhouette_run.py`](6b_xenium_panel_silhouette_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6c_xenium_panel_umap.sbatch`](6c_xenium_panel_umap.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6c_xenium_panel_umap_run.py`](6c_xenium_panel_umap_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6d_xenium_panel_harmony.sbatch`](6d_xenium_panel_harmony.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6d_xenium_panel_harmony_run.py`](6d_xenium_panel_harmony_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6e_xenium_panel_harmony_extended_sweep.py`](6e_xenium_panel_harmony_extended_sweep.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6e_xenium_panel_harmony_extended_sweep.sbatch`](6e_xenium_panel_harmony_extended_sweep.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6f_astro_independent.sbatch`](6f_astro_independent.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6f_astro_independent_run.py`](6f_astro_independent_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6g_astro_independent_harmony.sbatch`](6g_astro_independent_harmony.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`6g_astro_independent_harmony_run.py`](6g_astro_independent_harmony_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`7_signature_concordance.sbatch`](7_signature_concordance.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`7_signature_concordance_run.py`](7_signature_concordance_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`8_composition_divergence.sbatch`](8_composition_divergence.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`8_composition_divergence_run.py`](8_composition_divergence_run.py) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`8b_composition_divergence_glia.sbatch`](8b_composition_divergence_glia.sbatch) | revision | S. Marco Salas | Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence) | — | response-only |
| [`8b_composition_divergence_glia_run.py`](8b_composition_divergence_glia_run.py) | revision | S. Marco Salas | Revised Part 8: composition divergence, restricted to true glial cell types only in BOTH | — | ? |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
