# 07_differential_expression

Differential expression: PD vs control and donor groups (MAST with donor random effect, edgeR pseudobulk; original Wilcoxon).

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`05_de_mast_pseudobulk.ipynb`](05_de_mast_pseudobulk.ipynb) | revision | S. Marco Salas | Executed notebook showing the results of step 05 | — | results display |
| [`05a_prepare_de_inputs.py`](05a_prepare_de_inputs.py) | revision | S. Marco Salas | Build MAST/edgeR inputs per cell type x region (capped cells, pseudobulk, covariates) | — | manuscript |
| [`05b_mast_edger.R`](05b_mast_edger.R) | revision | S. Marco Salas | Covariate-aware DE: MAST fixed + MAST donor x region RE + edgeR pseudobulk (PD_vs_Control, UPR_vs_Other, Reactive_vs_Other) | — | manuscript |
| [`05c_summarise_de.py`](05c_summarise_de.py) | revision | S. Marco Salas | Summarise DE: DEG counts per method, method concordance, PD DEG partition | — | manuscript |
| [`05d_edger_pseudobulk.R`](05d_edger_pseudobulk.R) | revision | S. Marco Salas | edgeR QL pseudobulk DE only (fast, separate from MAST) | — | manuscript |
| [`05e_mast_chunk.R`](05e_mast_chunk.R) | revision | S. Marco Salas | Chunked MAST_RE (gene chunks) + whole MAST_fixed for datasets exceeding 24 h | — | manuscript |
| [`05f_mast_merge_chunks.py`](05f_mast_merge_chunks.py) | revision | S. Marco Salas | Merge 05e MAST_RE chunks, BH over all genes | — | manuscript |
| [`05g_edger_diagnostics.R`](05g_edger_diagnostics.R) | revision | S. Marco Salas | Why edgeR finds no DEGs: BCV, prior df, p-value enrichment per dataset | — | additional |
| [`13a_pd_vs_control_edger_variants.R`](13a_pd_vs_control_edger_variants.R) | revision | S. Marco Salas | edgeR PD-vs-control variants V1-V6 (dilution question) + BCV | — | manuscript |
| [`13b_pd_vs_control_summary.py`](13b_pd_vs_control_summary.py) | revision | S. Marco Salas | Summarise PD-vs-control dilution; fate of original Wilcoxon DEGs (edgeR) | — | manuscript |
| [`13c_mast_fast.R`](13c_mast_fast.R) | revision | S. Marco Salas | Fast MAST PD-vs-control (capped cells) as quick answer while 05b runs | — | superseded |
| [`13d_mast_variants.R`](13d_mast_variants.R) | revision | S. Marco Salas | PD-vs-control variants V2-V6 refitted with MAST fixed + RE | — | response-only |
| [`13e_fate_original_degs_mast.py`](13e_fate_original_degs_mast.py) | revision | S. Marco Salas | Fate of original Wilcoxon PD DEGs in MAST models (Response Fig 10B) | RF10 B | response-only |
| [`1_deg_between_patient_groups-Copy1.ipynb`](1_deg_between_patient_groups-Copy1.ipynb) | first round | S. Marco Salas | Group vs PD Wilcoxon DE, tiers, Venn/UpSet, GO | — | first round; redone in step 05, 13 |
| [`28_fig4_de_programs.py`](28_fig4_de_programs.py) | revision | S. Marco Salas | Old Fig 4G-I / ED6 redone with donor-level MAST_RE (regions combined): DEG tiers, Venn, GO, UpSet | RF10 D, RF10 E | manuscript |
| [`34_fig2_3_deg_marker_overlap.py`](34_fig2_3_deg_marker_overlap.py) | revision | S. Marco Salas | Overlap of donor-level DEGs (MAST_RE) with subpopulation marker sheets (Fig 2F-G/3F-G, 2H/3H) | RF10 C | manuscript |
| [`35_fig2_3_manuscript_panels.py`](35_fig2_3_manuscript_panels.py) | revision | S. Marco Salas | Manuscript Fig 2F-G/3F-G overlap bars and 2H/3H dot plots on donor-level DEGs | 2H, 3H, RF10 F | manuscript |
| [`58_fig5abc_deg_glia_neurons.py`](58_fig5abc_deg_glia_neurons.py) | revision | S. Marco Salas | Fig 5A-C: DEG counts (non-neuronal + neurons), glial Venn + GO call-outs, UpSets; neuronal Venn (ED11A) | 5B, 5C, ED9B | manuscript |
| [`58a_prepare_mast_inputs_lymph_epcs.py`](58a_prepare_mast_inputs_lymph_epcs.py) | revision | S. Marco Salas | MAST inputs for Lymphocytes and EpCs (as 32d) | — | manuscript |
| [`58c_go_dotplots_neurons.py`](58c_go_dotplots_neurons.py) | revision | S. Marco Salas | GO BP dot plots for Venn categories: glia (ED9C) and neurons (ED11D) | — | manuscript |
| [`5_deg_striatum_vs_caudate.ipynb`](5_deg_striatum_vs_caudate.ipynb) | first round | S. Marco Salas | Caudate vs putamen DE in controls | — | additional |
| [`Astrocytes_DEA_scanpy_Region.ipynb`](Astrocytes_DEA_scanpy_Region.ipynb) | first round | J. M. Barba-Reyes | Astrocyte PD vs control Wilcoxon DE (cell level) and overlap with markers | — | first round; redone in step 05, 13 |
| [`Microglia_DEA_scanpy_Region.ipynb`](Microglia_DEA_scanpy_Region.ipynb) | first round | J. M. Barba-Reyes | Microglia PD vs control Wilcoxon DE and overlap with markers | — | first round; redone in step 05, 13 |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
