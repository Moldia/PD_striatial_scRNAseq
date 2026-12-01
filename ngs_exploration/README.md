# ngs_exploration (additional analysis, not in the paper)

This folder scores the UPR and Reactive programs in bulk RNA-seq of PD and control brain tissue (GEO GSE68719).

| notebook | what it does |
|---|---|
| `0_download_gse68719.ipynb` | downloads GSE68719 and builds a sample-level AnnData |
| `1_signature_scoring.ipynb` | scores the program modules and compares PD and control |

It is kept as an additional analysis: bulk data cannot separate the glial programs from cell-type composition, so it was not used in the paper.
