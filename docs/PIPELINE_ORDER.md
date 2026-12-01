# Pipeline order

The analyses form one chain, from data objects to figures. Steps are named by their script (`analysis/<folder>/<step>_*.py|R`; the folder of each step is in `docs/ANALYSIS_CATALOGUE.md` and `analysis/README.md`). Each step reads the `results/` of the steps it needs. `docs/ANALYSIS_CATALOGUE.md` lists, for every script, what has to run first ("needs first").

## Stage 0: upstream objects (original analyses)

These produce the objects in `DATA/` (see `docs/DATA_AND_PATHS.md`). They are notebooks, run once, in this order:

1. **snRNA-seq object assembly and QC.** Cell Ranger and whole-object integration are not included (`docs/KNOWN_ISSUES.md`). `analysis/01_qc_and_object_assembly/loompy_to_anndata.ipynb` assembles the combined object, and `analysis/01_qc_and_object_assembly/QC_full_pipeline.ipynb` does QC.
2. **Glial subclustering and annotation.** `analysis/03_subclustering_and_annotation/*_Clustering_pipeline` → `*_Annotation_pipeline` write the `subpopulations` labels in `Glia_OBS_1125_v2.csv`.
3. **`analysis/06_donor_stratification/0_patient_stratification.ipynb`** writes `complete_glia_with_patient_groups.h5ad`, the input of every revision step.
4. **`analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb`** writes the multi-region atlas with module scores (`multiregion_sc/`).
5. **Xenium repository, notebooks 1 → 5.** These produce the Xenium objects and the spatial donor groups. Notebook `6_1` writes the snRNA-seq vs Xenium cross-validation tables that revision steps 10 and 63 read.
6. **`analysis/15_snRNAseq_vs_xenium/6_xenium_panel_sufficiency_run.py`** writes `common_genes.csv`, the Xenium panel gene list that step 26a reads.

## Stage 1: metadata

`35a_th_metadata.py` writes `Human_Samples_Combined_Metadata_v3.xlsx` (metadata v2 + striatal TH IHC). Every step that calls `common.load_metadata()` reads this file. On a clean run, execute it first, then `01_metadata_covariates.py`.

## Stage 2: `run_all.sh`

`bash run_all.sh` submits the core steps to SLURM with `afterok` dependencies. `DRY=1` prints the commands. `bash run_all.sh outputs` redraws only the figures, report, deck and notebooks, and runs the PDF audit.

```
01 ─┬─ 02 ── 03 ─┬─ 04
    │            ├─ 05a ─┬─ 05b ─┐
    │            │       ├─ 05d ─┴─ 05c
    │            │       ├─ 13a ─┐
    │            │       └─ 13c ─┴─ 13b
    │            ├─ 08, 09, 12, 19, 21, 53
    │            ├─ 20 ─┬─ 20b ── 20c
    │            │      └─ 22 ─┬─ 22b
    │            │             └─ 23
    │            ├─ 24 ── 24b ── 24d ── 24c
    │            └─ 41a ── 41 SVZC DE ── 41b
    ├─ 19b, 48
    └─ 52_fig6bc
06a ─┬─ 06b, 14
     └─ 16 ── 16b ── 17
06c, 26a ── 26b ── 26c, 44a ── 44b, 49a ── 49b, 50a ── 50b
after all of the above: 10 ── 11, 15, 18, notebooks; 25 (needs 30, 35b_th, 35c_nig, 35e, 36d, 39b) ── 99
```

## Stage 3: steps that `run_all.sh` does not cover

`run_all.sh` was written early in the revision. Steps added later were run with their own SLURM files or with the re-run drivers below. Those drivers are the record of the order actually used:

| driver | what it runs, in order |
|---|---|
| `slurm/38_oligo_rerun.sh`, `38_astro_rerun.sh` | Full re-run after the counts-layer fix (KNOWN_ISSUES 1):<br>1. DE inputs `05a`; chunked MAST `05e` → `05f`; edgeR `05d`, `05g`; `13a/c/d`; `20b`, `22`, `24b`, `35d`.<br>2. Summaries and figures: `05c`, `13b`, `13e`, `20c`, `22b`, `23`, `24c/d`, `28_fig4_de`, `30a–c`, `31a–c`, `33b`, `34`, `35`, `35a–d_alt`, `35e`, `36a–d`, `36_pmi`, `37`.<br>3. Then `02` → `12` and `16` → `16b` → `17`. |
| `slurm/63a_lt_fullard_astro.sbatch`, `63b_lt_menon.sbatch`, `63c_lt_downstream.sbatch` | Astrocyte label transfer after its fix (KNOWN_ISSUES 3): `14` → `31_menon` → `10`, `32`, `34a`, `40`, `62` |
| `slurm/metadata_v2_rerun.sbatch` | after the metadata change: `01`, `03`, `04`, `08`, `12`, `19`, `19b`, `10` |

Other steps that `run_all.sh` does not cover, with what they need first:

- **`analysis/_checks/getlibs.py`**: run once, before `30b_astro`, `32b`, `32e` and `43`.
- **`33_menon_counts_cache.py`**: needs `30a_menon2026_obs.py`; must run before `16`.
- **`27a_spatial_prepare.py`**: needs 120 GB of memory. It writes `results/27_spatial_multipanel/replicates.csv`, which `27`, `32a`, `40b`, `44b`, `45`, `47_classification_table` and `53` read.
- **`45_spatial_group_pd_enrichment.py`**: needs `27a`.
- **`02b`, `03b`, `03c`, `09b`, `29a–g`, `59a–c`, `61a–d`**: each runs on its own. The `61` steps use the pySCENIC container.
- **`32a–e`**: `32d` → MAST array → `32e`; `32a` needs `27a`.
- **`28_batch`, `30_classification`, `34a–f`, `36_pmi`, `38a/c/d`, `39a/b`, `40`, `40b`, `42`, `43/43b`, `46/46b/46c`, `47_classification_table`**: each needs the steps listed in the catalogue.
- **Figure and table builders** (`analysis/16_figures_tables_reports/` and the figure scripts in each folder; then `62` for the Supplementary Tables, `25` for the Response Figures, `99` for the audit): run last. `47_figure_mockups.py` is the panel layout of the manuscript figures, and `docs/FIGURE_TO_CODE.md` notes where the final figures depart from it.

Single light steps run with `sbatch -J <name> slurm/run_py.sbatch analysis/<folder>/<step>.py` from the repository root. Set `ENV=deck` for steps that need `deck_rev`.

## Duplicate step numbers

A few numbers are used by two unrelated scripts, for example `28_batch_vs_donor_composition` and `28_fig4_de_programs`. Duplicated numbers: 28, 30a–c, 33, 35a–d, 36, 47 and 52. They were not renamed, because results folders, logs, legends and the response refer to them by file name. Use the full file name to identify a step.
