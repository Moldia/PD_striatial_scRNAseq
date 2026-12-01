# Known issues and gaps

Read this before re-running anything. Items 1–9 were found during the revision; the code in this repository already contains the fixes. Items 10–16 are parts of the paper whose code is not, or not fully, in this repository.

## Input and analysis issues (fixed in the code)

1. **`layers['counts']` in the glia object does not match `X` for oligodendrocytes, astrocytes and ependymal cells.**
   - For oligodendrocytes (≈150,000 nuclei) the stored counts belong to other nuclei: MBP and PLP1 near 0, TH, GAD1 and PECAM1 high. For astrocytes only 3.4% of rows match, and for EpCs 2.0%. `X` is correct.
   - Found 2026-10-16 and fixed 2026-10-21 (step 38). For these three populations, `common.glia_counts()` rebuilds integer counts from `X` by undoing the log-normalisation per cell; the deviation is at most 0.003. Every DE and count-based step uses it.
   - Never use `layers['counts']` of this object directly. Audit: `analysis/01_qc_and_object_assembly/38a_glia_counts_audit.py`, `docs/history/oligo_counts_audit.md`.
2. **Astrocyte label transfer was trained on those counts until 2026-11-19.** `14_fullard_projection_robustness.label_transfer()` now uses `glia_counts()`, which raised held-out accuracy from 0.33–0.51 to 0.84–0.92. It was re-run with `slurm/63*_lt_*.sbatch`.
3. **Xenium spatial-group labels.** The Leiden cluster → group mapping is 0 = Homeostatic 1, 1 = Reactive, 2 = Homeostatic 2, 3 = UPR-high, as in Xenium notebook `5_2` and steps 27a, 45 and 53. An earlier version of `19b` swapped 0 and 1; this was fixed on 2026-10-29. The tests do not depend on the labels, but group names and colours do.
4. **LIANA filter direction in the original analysis.** The original `Glia_LIANA.ipynb` kept interactions with `specificity_rank > 0.8`. In LIANA ≥ 1.0 ranks behave like p-values: low means specific. The AR2–M1 interactions shown in the submission therefore did not pass the criterion. Steps `31a–c` use rank < 0.05; Response Figure 18 shows the result.
5. **Braak stage column.** The legacy `Braak Stage` column holds the tau stage for Harvard donors but the Lewy body stage for UK Brain Bank donors. `common.load_metadata()` drops it; use `LBD Braak` / `NFT Braak`. Metadata v2 set `LBD Braak` of D10 and F2 to blank, because the reports give only a tau stage.
6. **Braak composition test counted donors twice** (step 19, fixed 2026-10-30). Units are now averaged per donor; text corrections are in `docs/history/braak_composition_text_corrections.md`.
7. **Donor C3 sex label.** C3 is recorded as female, but 78% of its nuclei are Y-positive (step `38d`). This is not corrected in the metadata. It affects the sex covariate in DE models and the sex analyses (32, 42).
8. **Classification scheme S4** uses a fixed 5% background rate, not the pooled control rate (changed 2026-10-13).
9. **MAST run time.** Full PD vs control MAST with a donor random effect takes more than 24 h per population. Use the 12-chunk version (`05e` + `05f`) and delete stale chunk files before re-running. `38b_oligo_mast_array.sbatch` sets `TMPDIR`, because nodes with a full `/tmp` fail with "cannot create R_TempDir".

The full history of changes relative to the first-round analyses is in `docs/history/CHANGELOG.md`.

## Parts of the paper without code here

10. **Cell Ranger, whole-object normalisation, Harmony and major-class annotation, glia extraction, and the Hotspot run itself** for snRNA-seq were done before the code was collected. J. M. Barba-Reyes' notebooks start from existing objects, and their paths are anonymised placeholders. See `docs/notebooks_barba_reyes.md` and `docs/notebooks_barba_reyes_open_items.md`.
11. **Neuronal MAST (collaborator).** These results feed the neuron rows of Fig. 5C, Extended Data Fig. 9B, the neuronal sheets of Supplementary Tables 15 and 21, and Response Figures 22 and 28. They enter as a workbook (`inputs/neuronal_mast/`, not public). Neither the code nor the neuronal subclustering is in this repository.
12. **Multicellular factor analysis with neurons (Fig. 4H–M, Response Figure 17A–E; 13 views)** was run by a collaborator, and its code is not included. `analysis/10_multicellular_factors/36a–d` is a different, in-house 7-view MOFAcell model of glia and non-neuronal cells. Its factor numbering differs, and it is the model in Supplementary Table 16.
13. **Original panels whose plotting code was not kept:**
    - the river plots of Fig. 2E/F and 3E/F (the KEGG ridgelines come from `analysis/08_pathways_and_regulons/*_Parkinson.ipynb`);
    - Fig. 4C/4D and Extended Data Fig. 7C (Xenium glia composition per replicate and its correlation matrix);
    - the snRNA-seq Hotspot module heatmaps of Fig. 2G/3G (the Hotspot run itself is not included; `analysis/05_gene_modules/52_fig2e_3e_module_heatmaps.py` draws an equivalent figure);
    - the per-donor QC bar plot of Extended Data Fig. 1A.

    Supplementary Tables 2, 4 and 7 were copied from the original table workbook, and their producers were not found.
14. **Unscripted inputs:**
    - `results/30_menon2026/donor_metadata.csv` (Menon et al. 2026 Supplementary Table 1, placed by hand);
    - `results/16_module_consistency/coupling_unique_genes_all.csv` (Supplementary Table 18; `16c` writes per-dataset files);
    - the original Wilcoxon DEG lists `DATA/DEGs/*_0226.csv`, which step 13e reads.
15. **Restricted metadata consolidation.** Supplementary Table 1, Extended Data Fig. 1B / Response Figure 1 and the genetics in Response Figure 20 come from the metadata consolidation of the biobank reports, kept in the project folder (`genetics_uk_import/`). That code holds report text and identifiers of donors outside the study, so it is not published. Its methods are described in the paper.
16. **Schematics** (Fig. 1A and the brain drawing in Fig. 6C) were drawn by hand.

`docs/FIGURE_TO_CODE.md` lists these gaps per panel.

## Notebooks that do not run as they are

- **J. M. Barba-Reyes' notebooks** (QC, clustering, annotation, CLR, DEA, Parkinson, Hotspot, GRN, LIANA, Braak). Their paths are placeholders (`'/path/'`), and they need intermediate files that were not sent.
- **First-round notebooks by S. Marco Salas** (for example `0_patient_stratification.ipynb`, `3_match_modules_to_multiregion_pd.ipynb`). These use absolute cluster paths; `tools/relocate_paths.sh` covers them.
- **Notebooks with stripped outputs.** These are listed in `PROVENANCE.tsv`. Their outputs were removed because they showed brain-bank IDs, so executing them is the only way to see results.
