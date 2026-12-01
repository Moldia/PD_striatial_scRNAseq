# 03_subclustering_and_annotation

Subclustering and annotation of glial and non-neuronal cells; annotation quality and reference benchmarks.

| file | origin | author | what it does | paper | status |
|---|---|---|---|---|---|
| [`29a_cluster_stability.py`](29a_cluster_stability.py) | revision | S. Marco Salas | Silhouette, subsampling stability (Jaccard), Leiden ARI, donor presence of astro/micro subpopulations | — | manuscript |
| [`29b_reference_benchmark.py`](29b_reference_benchmark.py) | revision | S. Marco Salas | Benchmark vs Martirosyan 2024 and Siletti 2023: signatures both ways + label transfer | — | manuscript |
| [`29c_annotation_benchmark_figure.py`](29c_annotation_benchmark_figure.py) | revision | S. Marco Salas | Figure F35 annotation quality and benchmark | ED5A, ED5B, ED5C, ED5D, RF12 A–D | manuscript |
| [`29d_class_silhouette.py`](29d_class_silhouette.py) | revision | S. Marco Salas | Silhouette of major cell classes in stored PC space | — | manuscript |
| [`48_fig1d_summary.py`](48_fig1d_summary.py) | revision | S. Marco Salas | Fig 1D redrawn with LBD Braak: populations x cells x region x stage, snRNA and Xenium | 1C | manuscript |
| [`49a_fig1bc_prepare.py`](49a_fig1bc_prepare.py) | revision | S. Marco Salas | Recompute glia UMAP from X_pca; per-population gene stats | — | manuscript |
| [`49b_fig1bc_figure.py`](49b_fig1bc_figure.py) | revision | S. Marco Salas | Fig 1B UMAP + frequencies, Fig 1C marker dot plot | 1B, 1D | manuscript |
| [`4_match_celltypes_with_martirosyan.ipynb`](4_match_celltypes_with_martirosyan.ipynb) | first round | S. Marco Salas | Similarity of the subpopulations to the Martirosyan substantia nigra atlas | — | additional |
| [`4_match_celltypes_with_siletti.ipynb`](4_match_celltypes_with_siletti.ipynb) | first round | S. Marco Salas | Similarity of the subpopulations to the Siletti non-neuronal atlas | — | additional |
| [`51_fig2a_3a_marker_dotplots.py`](51_fig2a_3a_marker_dotplots.py) | revision | S. Marco Salas | Fig 2A/3A marker heatmaps redrawn as dot plots (original curated marker lists) | 2A right, 3A right | additional |
| [`59a_bican_astro_download.py`](59a_bican_astro_download.py) | revision | S. Marco Salas | Download BICAN/HMBA basal ganglia human raw h5ad + metadata; extract astrocytes | — | response-only |
| [`59b_bican_astro_benchmark.py`](59b_bican_astro_benchmark.py) | revision | S. Marco Salas | Our astrocyte subpopulations vs BICAN clusters/subgroups (signatures, label transfer) | — | response-only |
| [`59c_bican_astro_figure.py`](59c_bican_astro_figure.py) | revision | S. Marco Salas | Figure F59 BICAN astrocyte benchmark | RF12 H–L | response-only |
| [`Astrocytes_Annotation_pipeline.ipynb`](Astrocytes_Annotation_pipeline.ipynb) | first round | J. M. Barba-Reyes | Astrocyte markers (pairwise Wilcoxon) and cluster → A0/AR1/AR2/WMA/ARP/SVZC/EC labels | 2A left | upstream (makes the input objects); manuscript |
| [`Astrocytes_Clustering_pipeline.ipynb`](Astrocytes_Clustering_pipeline.ipynb) | first round | J. M. Barba-Reyes | Astrocyte HVGs, PCA, Harmony (batch), Louvain with re-splits, PAGA | 2A left | upstream (makes the input objects); manuscript |
| [`Microglia_Annotation_pipeline.ipynb`](Microglia_Annotation_pipeline.ipynb) | first round | J. M. Barba-Reyes | Microglia markers and cluster → MH/MH_HSP/M1/DAM/PM labels, dendrogram | 3A left | upstream (makes the input objects); manuscript |
| [`Microglia_Clustering_pipeline.ipynb`](Microglia_Clustering_pipeline.ipynb) | first round | J. M. Barba-Reyes | Microglia HVGs, PCA, Harmony (batch), Louvain, PAGA | 3A left | upstream (makes the input objects); manuscript |

Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. Panel-by-panel map: `docs/FIGURE_TO_CODE.md`.
