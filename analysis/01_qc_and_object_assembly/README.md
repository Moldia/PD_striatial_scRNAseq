# 01_qc_and_object_assembly

Quality control of the nuclei and assembly of the snRNA-seq objects; audits of the input objects.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`38a_glia_counts_audit.py`](38a_glia_counts_audit.py) | revision | S. Marco Salas | Audit layers['counts'] vs X-derived counts per population; write rebuilt oligo counts | — | infrastructure |
| [`38c_oligo_old_vs_new.py`](38c_oligo_old_vs_new.py) | revision | S. Marco Salas | Old (layer counts) vs new (X-rebuilt) results comparison | — | infrastructure |
| [`38d_obs_sex_alignment.py`](38d_obs_sex_alignment.py) | revision | S. Marco Salas | Y-gene check: obs vs X alignment per nucleus/donor | — | infrastructure |
| [`QC_full_pipeline.ipynb`](QC_full_pipeline.ipynb) | first round | J. M. Barba-Reyes | Nucleus QC: metrics, Scrublet doublets, thresholds, counts–genes deviation, marker-contamination flags | ED1A | upstream (makes the input objects); manuscript |
| [`loompy_to_anndata.ipynb`](loompy_to_anndata.ipynb) | first round | S. Marco Salas | Converts the loom files to h5ad and combines glia, neurons and a reference object; the only record of how the combined snRNA-seq object was assembled | — | upstream (makes the input objects) |
| [`process_to_anndata.ipynb`](process_to_anndata.ipynb) | exploratory | S. Marco Salas | Combining objects and first astrocyte clustering trials | — | additional (exploratory) |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
