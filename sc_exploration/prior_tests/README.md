# prior_tests (exploratory)

These notebooks came before the analyses in the paper. They are kept because they record decisions and one of them builds the data object. None of them is needed to reproduce a figure.

| notebook | what it does |
|---|---|
| `loompy_to_anndata.ipynb` | Converts the original loom files to h5ad and combines glia, neurons and a reference object. **This is the only record of how the combined snRNA-seq object (`adata_all_combined*.h5ad`) was assembled**; it reads files from an external drive that are not public. |
| `process_to_anndata.ipynb` | Combining and first astrocyte clustering trials. |
| `patpy_sc.ipynb`, `patpy_sc-astros.ipynb`, `patpy_sc-compositional.ipynb` | GloScope sample representation trials on snRNA-seq (the precursors of `0_patient_stratification`). |
| `liana_deg_conditions.ipynb`, `liana_deg_Reactivity.ipynb`, `liana_deg_UPR.ipynb` | LIANA + pyDESeq2 + decoupler by condition and donor group. These are early versions; the cell-communication analysis in the paper is `revision/scripts/31a–c`. |
| `sccelffie.ipynb` | scCellFie metabolic task scores. An identical copy (`sccelffie-Copy1.ipynb`) was not published. |

Outputs that showed brain-bank IDs were removed (`PROVENANCE.tsv`).
