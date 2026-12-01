# Juanma's snRNA-seq glia code (as received)

> **In this repository** the notebooks described below are in the analysis folders: QC in `analysis/01_qc_and_object_assembly/`, clustering and annotation in `analysis/03_subclustering_and_annotation/`, CLR in `analysis/04_composition/`, Hotspot in `analysis/05_gene_modules/`, DEA in `analysis/07_differential_expression/`, KEGG and GRN in `analysis/08_pathways_and_regulons/`, LIANA in `analysis/09_astrocyte_microglia_coupling/`, Braak in `analysis/11_neuropathology_and_clinical/`. They are as received, except that `Glia_Braak_association_analysis.ipynb` looks up one excluded donor ID from the private key (docs/DONOR_IDS.md), so the received zip and its MD5SUMS are not published. Paths in the text refer to the project folder.


Notebooks from Juan Manuel (Juanma) Barba-Reyes with which the original snRNA-seq analysis of astrocytes and microglia was done (project README, step 1 and the Juanma rows of steps 10–11). Received 2026-10-16, after he left the project (2026-10-01). **Stored unmodified.** Do not edit the notebooks; copy them to `revision/` or elsewhere before changing anything.

| path | content |
|---|---|
| `notebooks/` | The 15 notebooks (outputs stripped, so they only show code and Juanma's markdown). |
| `juanma_notebooks_received.zip` | The zip exactly as received. |
| `MD5SUMS.txt` | md5 of every notebook and of the zip. |

Left out of the copy: `__MACOSX/` (macOS metadata) and `.ipynb_checkpoints/` (autosaves; the three checkpoints have the same code as the final notebooks).

## Read this first

- **None of them runs as received.** Input paths are anonymised (`'/path/'`, `'path'`), and the clustering/annotation notebooks point to `data/…` files that were not sent (listed per notebook below). The objects they need are on lustre (`/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/`, e.g. `complete_glia_0925.h5ad` + `Glia_OBS_1125_v2.csv`); which file feeds which notebook has to be confirmed.
- **Not included:** Cell Ranger, building the full object, whole-dataset normalisation, Harmony and major-cell-type annotation, extraction of the glia, the Hotspot run itself, the pseudotime/latent-factor analysis (A0→AR1 / A0→AR2), and the removal/re-clustering round in the clustering notebooks. The notebooks start from objects that already exist.
- **Common start-up:** every notebook loads an `.h5ad`, restores names with `adata.obs_names = adata.obs['obs_names']` / `adata.var_names = adata.var['var_names']`, then aligns a separate `obs` CSV (subpopulation labels) to the object. The final `obs` carries `Subject`, `sample` (donor × region), `Region` (Putamen/Caudate), `Condition` (PD/Control), `Sex`, `Age`, `Batch`, `Origin`, `subpopulations`.
- **Palettes** are defined in the notebooks. Astrocytes: A0 `#FADA7A`, AR1 `#F0A04B`, AR2 `#EB5A3C`, WMAs `#6E5773`, ARPs `#75A47F`, SVZCs `#A4B465`, ECs `#ABCDCB`. Microglia: MH `#A8DADC`, MH_HSP `#F4D58D`, M1 `#C7B198`, DAM `#B5A0C9`, PM `#A3C4BC`.
- **Subpopulations.** Astrocytes: A0, AR1, AR2, WMAs, ARPs, SVZCs, ECs. Microglia: MH (homeostatic), MH_HSP, M1, DAM, PM. The notebooks do not spell out the other abbreviations.

## Pipeline order

```
QC_full_pipeline
  └─ {Astrocytes,Microglia}_Clustering_pipeline  →  {…}_Annotation_pipeline   (labels, marker tables, obs CSV)
        ├─ {…}_Compositional_Analysis_CLR      PD vs control and sex, per region
        ├─ {…}_DEA_scanpy_Region               PD vs control DEG, overlap with markers
        ├─ {…}_Parkinson                       KEGG PD score by subpopulation
        ├─ Astrocytes_Hotspot_Analysis         module scores by subpopulation
        ├─ Astrocytes_GRNs_Analysis            pySCENIC regulons
        ├─ Glia_LIANA                          ligand–receptor, AR2 ↔ M1
        └─ Glia_Braak_association_analysis     composition vs Braak stage
```

## Notebooks

### 1. Preprocessing and subclustering

**`QC_full_pipeline.ipynb`** (51 cells) — cell- and gene-level QC for the whole snRNA-seq object (needs `layers['counts']`, normalised `X`, and a `subpopulations` column).
1. Per-cell `total_counts`, `n_genes_detected`, `pct_mt`.
2. Scrublet (expected rate 0.06, 2× simulated doublets, 30 PCs, `random_state=42`).
3. Hard filter: 500 < counts < 250,000; 1,200 < genes < 15,000; MT < 10%; not predicted doublet and doublet score < 0.25 (`Pass_QC_th`).
4. Counts–genes deviation: degree-2 polynomial of log(genes) on log(counts) in passing cells; cells with absolute deviation ≥ 2,000 are dropped (`Pass_dev_th`).
5. Cell-type contamination: composite marker scores (oligo, microglia, OPC, neuron, astrocyte, vascular, and `extraBG` = NEUROD2/TMEM155/CARTPT/SLC17A7); a 2-component GMM per type sets the threshold (mean of lower component + 4 SD); a cell is `is_type_artifact` if it exceeds two types at once (oligo+OPC allowed) or has `score_extraBG > 0`.
6. `keep` = all three pass. Exports `QC_cell_metadata.csv`, `celltype_scores(_with_flags).csv`, `adata_QC_filtered.h5ad`; gene-level prevalence is read from `gene_metadata.csv` (not included).
- The flags reappear in the annotation notebook's `obs` (`Doublet_score`, `Predicted_doublet`, `Pass_dev_th`, `Type_artifact`, `counts_genes_dev`, `mt_frac`), but the notebooks do not show whether flagged cells were removed before clustering.
- ⚠ Mitochondrial genes are found with `startswith('mt-')` (lowercase). In `complete_glia_0925.h5ad` the names are `MT-ND1`, … (13 genes), so with that naming the mask is empty, `pct_mt` is 0 and the MT filter does nothing. The QC input may have been named differently; confirm.

**`Astrocytes_Clustering_pipeline.ipynb`** and **`Microglia_Clustering_pipeline.ipynb`** — subclustering of each glial type. Input `data/Astrocytes_raw_and_norm.h5ad` / `data/Microglia_normalized_and_raw.h5ad`.
1. Drop sex genes (XIST, UTY, USP9Y, LINC00278, TTTY14, NLGN4Y, PRKY).
2. 2,000 HVGs (Seurat flavor); exploratory 40-PC PCA on all genes for the variance plot; final PCA on HVGs with 15 PCs.
3. Harmony on `Batch` (`X_pca_harmony`); kNN k=15 on 15 PCs; UMAP.
4. Louvain at resolution 0.2 with iterative `restrict_to` re-splitting. Astrocytes: cluster 0 (res 0.2), then 1 (0.3), then 4 (0.2), ending with 9 clusters in `louvain3`. Microglia: only cluster 0 re-split, 6 clusters in `louvain2`.
5. PAGA on the final clusters and a PAGA-initialised UMAP.
6. Astrocytes only: clusters 2 and 6 removed as low-quality/non-astrocyte.
- The markdown mentions doublet and low-quality-subject filtering, but the code does only the sex-gene removal. The annotation notebook then works with 7 astrocyte clusters (`'0'`–`'6'`) and 5 microglia labels (clusters 0–4 of 6), so a re-clustering/renumbering round that is not in these notebooks happened in between.

**`Astrocytes_Annotation_pipeline.ipynb`** and **`Microglia_Annotation_pipeline.ipynb`** — marker genes and cluster naming. Inputs: the h5ad, `…_obs_subpopulations.csv`, `…_UMAP_coordinates.npy` (microglia also `…_X_pca_harmony.npy`).
1. All pairwise Wilcoxon tests between subpopulations (BH), one `rank_genes_groups` key per reference, in category order.
2. Markers of subpopulation X are the genes that are higher in X in every pairwise comparison that involves X (log2FC ≥ 0.5 where X is the tested group, ≤ −0.5 where X is the reference), with `p_adj < 1e-10`; ranked by |score|. Dotplots per cluster.
3. `weighted_expr_<subpop>` = fraction expressing × mean among expressing cells, added to each marker table.
4. Exports one Excel workbook with a sheet per subpopulation (`Supplementary_Table_Markers*.xlsx`), curated dotplot/matrixplot/heatmap SVGs, and the final `…_obs_subpopulations_annotated.csv`.
5. Cluster-to-label mapping. Astrocytes (`louvain3`): 0 A0, 1 SVZCs, 2 ARPs, 3 WMAs, 4 ECs, 5 AR2, 6 AR1. Microglia (`louvain2`): 0 MH, 1 M1, 2 DAM, 3 PM, 4 MH_HSP. The microglia notebook also computes a dendrogram on the Harmony space.
- The astrocyte marker workbook has sheets `A0…SVZCs` (no ECs); the DEA notebooks read it back.

### 2. Downstream analyses (per glial type)

**`Astrocytes_Compositional_Analysis_CLR.ipynb`**, **`Microglia_Compositional_Analysis_CLR.ipynb`** — composition PD vs control (and M vs F). Cells per `sample` (donor × region) and subpopulation → proportions + 1e-6 → CLR; each subpopulation tested with Mann–Whitney U (two-sided) and Welch t-test, plus Cohen's d, if both groups have ≥ 3 samples. Putamen and Caudate separately. Sorted by raw p-value; **no multiple-testing correction in the code**. Astrocyte version excludes ECs. The astrocyte notebook writes the result CSVs; the microglia one never saves them. This is the "Juanma CLR" analysis that `08` replaced.

**`Astrocytes_DEA_scanpy_Region.ipynb`**, **`Microglia_DEA_scanpy_Region.ipynb`** — PD vs control DEG in Putamen. Cell-level Wilcoxon (`rank_genes_groups`, Control as reference, no donor term); up = log2FC ≥ 0.5 and `p_adj` < 0.05, down = log2FC ≤ −0.5 and `p_adj` < 0.05. The DEGs are intersected with each subpopulation's marker sheet (markers kept when `weighted_expr_<subpop>` > 0.5) to count PD-up/PD-down genes per subpopulation (waterfall bar plot, x-axis fixed to −100…400). Astrocytes add a list of genes shared by or specific to the AR1 and AR2 overlaps. Microglia are limited to MH, MH_HSP, M1, DAM and drop markers defined against PM.

**`Astrocytes_Parkinson.ipynb`**, **`Microglia_Parkinson.ipynb`** — KEGG Parkinson's disease gene set (`KEGG_PARKINSONS_DISEASE_v2025_Hs.tsv`, MSigDB) scored with `sc.tl.score_genes` in **PD donors, Caudate only**; ridgeline per subpopulation with mean line; each subpopulation vs the rest with Wilcoxon rank-sum, log2 fold change of mean scores and BH over subpopulations (cell-level). The astrocyte notebook also draws Venn diagrams between the KEGG PD genes and latent-factor gene lists of the A0→AR1 and A0→AR2 trajectories (CSV columns `MRPL20`, `PRDM16-DT`; the analysis that produced them is not in this folder). The microglia plot title still says "astrocyte".

**`Astrocytes_Hotspot_Analysis.ipynb`** — does not run Hotspot. It loads a CSV with per-cell module scores of the astrocyte Hotspot modules (from a separate run, not included), stores them as `Module <n>` in `obs`, and tests each module between all ordered pairs of subpopulations and one-vs-rest (Wilcoxon rank-sum on cells, BH over all tests). Writes both result tables as CSV.

**`Astrocytes_GRNs_Analysis.ipynb`** — regulon inference with pySCENIC. Subsets the astrocytes to genes in `allTFs_hg38.txt` and writes an h5ad; then (as shell cells) `pyscenic grn`, `ctx` (cisTarget `.feather` ranking databases + motif annotations, `--mask_dropouts`), `aucell`. Reads the AUC matrix from the loom, stores it in `obsm['auc_mtx']` and computes mean regulon AUC per subpopulation. The notebook ends there (no plots). The `Astrocytes_GRNs.loom` is assumed to exist; its creation is not shown.

**`Glia_LIANA.ipynb`** — ligand–receptor analysis between all astrocyte and microglia subpopulations. `li.mt.rank_aggregate` on `subpopulations` (consensus resource, `expr_prop=0.3`, `min_cells=100`, Wilcoxon), keeps source ≠ target, then `lrscore > 0.8` and `specificity_rank > 0.8`. Draws a source×target interaction-count heatmap and a bidirectional dot plot of AR2 ↔ M1 pairs (mean specificity > 0.9, mean LR score > 0.8; SVG). Also exports the genes of the consensus resource.
- ⚠ In LIANA the aggregate ranks (`specificity_rank`, `magnitude_rank`) are p-value-like, i.e. lower is stronger, but the notebook sorts descending and keeps values above 0.8. Check this before reusing the AR2 ↔ M1 result.
- One cell overwrites the result with `pd.read_csv('/path/')`, so the plotted table is a saved run, not the one computed just above.

**`Glia_Braak_association_analysis.ipynb`** — composition vs Lewy-body Braak stage (Harvard donors only). Reads the Harvard metadata sheet, takes `LBD Braak` ('Not Done', '-' and missing → NaN), merges stages 1+2 into "12", keeps PD donors, controls with stage 0, and stage 12, maps stage to `Subject`. Putamen only, drops subjects `X2`/`X2P` and donors with < 100 cells; counts per donor × subpopulation (+1 pseudocount) → CLR → mean per Braak stage → heatmap (raw and row z-scored). The section is titled "Statistical test for association" but **contains no test, only the heatmap**. Replaced by `19` (LBD Braak / NFT Braak from the v2 metadata).

## Things to do with Juanma's code later

1. Decide which `data/…` file each notebook should read, and set the paths (outside this folder, in copies).
2. Confirm with Juanma (or from the objects) the open points above: QC order and the MT naming, the re-clustering after cluster removal, the origin of the latent-factor and Hotspot score files, and the LIANA ranks.
3. Original tests here are cell-level (DEG, KEGG, Hotspot) and uncorrected (CLR); the revision analyses in `revision/` already replaced the donor-aware versions (project README, steps 9–11).
