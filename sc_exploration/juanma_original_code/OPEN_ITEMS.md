# Open items — Juanma's snRNA code

Things that are missing from the received notebooks or that need confirming before we build on them. Opened 2026-10-16. Tick items off and note the answer and date. Details per notebook are in `README.md`.

## A. Missing from the package (ask Juanma, or find on lustre)

- [ ] **Input files for every notebook.** Anonymised paths (`'/path/'`, `'path'`) and `data/…` files that were not sent: `Astrocytes_raw_and_norm.h5ad`, `Microglia_normalized_and_raw.h5ad`, `Astrocytes_obs_subpopulations(.csv/_annotated.csv)`, `Microglia_obs_subpopulations(.csv/_annotated.csv)`, `*_UMAP_coordinates.npy`, `Microglia_X_pca_harmony.npy`, `Supplementary_Table_Markers*.xlsx`. Decide which lustre object each corresponds to (`complete_glia_0925.h5ad` + `Glia_OBS_1125_v2.csv`, `complete_glia_with_patient_groups.h5ad`, …).
- [ ] **Upstream code that is not in these notebooks:** Cell Ranger and object assembly, whole-dataset normalisation, Harmony and major-cell-type annotation, extraction of the glial cells (what produced `layers['counts']` and the `obs_names`/`var_names` columns).
- [ ] **Re-clustering after cluster removal.** Astrocytes: clusters 2 and 6 were removed, and the notebook says the pipeline "can be re-run"; the annotation then uses 7 clusters (`0`–`6`). Microglia: the clustering gives 6 clusters, the annotation maps only 5. The round that produced the final numbering is not shown.
- [ ] **Hotspot run** that produced the module-score CSV used in `Astrocytes_Hotspot_Analysis` (the notebook only tests the scores). Check against `modules_sc/` on lustre.
- [ ] **Latent-factor gene lists** (A0→AR1, columns `MRPL20`; A0→AR2, `PRDM16-DT`) used in the Venn diagrams of `Astrocytes_Parkinson`: which pseudotime/latent-factor method and run produced them.
- [ ] **pySCENIC inputs:** creation of `Astrocytes_GRNs.loom`, the cisTarget ranking databases and motif annotation version, `allTFs_hg38.txt`.
- [ ] **Gene-level QC table** `gene_metadata.csv` (column `expr_n_cells`) read by `QC_full_pipeline`, and the marker-score export files.
- [ ] **Microglia CLR results:** that notebook never writes its CSVs; the table behind Fig. 3D is only in the output of the run.
- [ ] **Environment:** versions of scanpy, harmony (`sc.external.pp.harmony_integrate`), scrublet, hotspot, liana, pyscenic. The stored output of one notebook points to Juanma's env (`ViaEnv`, Python 3.10).

## B. To confirm (possible problems in the code as written)

- [ ] **Mitochondrial filter in `QC_full_pipeline`:** `startswith('mt-')` is lowercase; the glia h5ad has `MT-ND1`, … (13 genes). If the QC input had the same naming, `pct_mt` was 0 and the < 10% filter removed nothing. Check how `Doublet_score`/`mt_frac` in the final `obs` were computed.
- [ ] **QC order.** The QC notebook uses `subpopulations`, so it ran on an annotated object. Were `Pass_QC_th`, `Pass_dev_th` and `Type_artifact` cells removed before clustering, or only stored as flags (they are exported in the final `obs`)?
- [ ] **Clustering markdown vs code.** The text of both clustering notebooks promises doublet and low-quality-subject filtering; the code only removes sex genes.
- [x] **LIANA filters (confirmed inverted 2026-10-19; re-derived in revision/scripts/31).**** `specificity_rank > 0.8` and descending sort. In LIANA the aggregate ranks are p-value-like (lower = stronger); verify against the documentation and re-derive the AR2 ↔ M1 pairs. One cell replaces the computed result with a saved CSV (`pd.read_csv('/path/')`): which run is plotted?
- [ ] **Braak notebook:** no statistical test despite the section title; Harvard donors only; stages 1 and 2 merged; subjects `X2`/`X2P` excluded by hand (reason?).
- [ ] **Marker rule in annotation:** `p_adj < 1e-10`, |log2FC| ≥ 0.5 in every pairwise comparison, `weighted_expr` > 0.5 later used to select markers in the DEA notebooks. Confirm these are the thresholds in the manuscript's marker table.
- [ ] **Subpopulation abbreviations** (WMAs, ARPs, SVZCs, ECs, MH_HSP, PM) are not defined in the notebooks; confirm the expansions used in the paper.
- [ ] **Copy-paste leftovers:** the microglia KEGG plot title says "astrocyte"; the astrocyte CLR excludes ECs and the microglia DEA/KEGG exclude PM, so the cell numbers must match the manuscript's.

## C. Statistics (decide how to handle)

- [ ] CLR composition: raw Mann–Whitney p-values, no correction; unit = `sample` (donor × region). Already replaced by `revision/scripts/08`.
- [ ] DEG PD vs control and KEGG/Hotspot tests are cell-level (Wilcoxon, no donor term). Already replaced for the DEG by `revision/scripts/05*`, `13*`; **KEGG PD score and Hotspot-module tests have no donor-aware replacement yet.**
- [ ] Braak composition: replaced by `revision/scripts/19`/`24*`; LIANA, pySCENIC and the KEGG/Hotspot panels have no revision counterpart.

## D. Decisions for later

- [ ] Which of these notebooks (if any) should be re-run or re-written for the revision, and which are only kept as provenance for Figshare.
- [ ] Whether to deposit the notebooks on Figshare as they are (anonymised paths) or after tidying.
