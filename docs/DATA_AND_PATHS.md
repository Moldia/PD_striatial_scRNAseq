# Data and paths

The code reads data from two roots and writes results under the revision folder. These are the roots on the cluster where it ran:

| name in the code | value in the code | content |
|---|---|---|
| `PROJECT` (`analysis/_shared/common.py`) | `/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum` | The project folder. After `tools/relocate_paths.sh --project "$PWD"` it is the repository root. Files expected there but not in git: `Human_Samples_Combined_Metadata_v3.xlsx` (restricted), `xenium_panel/`, `TH_quantification/` (restricted) and `config/donor_codes.tsv` (restricted). |
| `REV`, `RESULTS`, `FIGURES` | the repository root (found from the location of `common.py`), `results/`, `figures/` | Every step writes to `results/<step>/` and `figures/<step>/` at the repository root (git-ignored). |
| `DATA` (`common.py`) | `/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas` | The data objects listed below. |

## Adapting the paths

`tools/relocate_paths.sh` replaces the roots in every code file of this repository (`.py`, `.R`, `.sh`, `.sbatch`, `.ipynb`):

```bash
bash tools/relocate_paths.sh --project "$PWD" --data /path/to/data
```

It also takes optional `--python`, `--rscript`, `--deck-python` and `--liana-python` arguments to replace the interpreter paths in the SLURM files. Check the result with `git diff`. The SLURM headers (partition, QoS, memory, log paths) are cluster-specific and must be edited by hand.

Beyond `common.py`, about 16 scripts hard-code `DATA` sub-paths as string literals. The relocation script replaces these as well:
- **Hotspot module lists:** 20b, 24b–d, 26a, 35d.
- **Glia and Xenium objects:** 26a/b, 29a/b, 60.
- **Published references:** 29b, 59a/b.
- **SCENIC resources:** 61b.
- **Original DEG table:** 28_fig4_de.

Seven scripts read gene-set libraries from the gseapy cache, `~/.cache/gseapy/`:
- `Enrichr.MSigDB_Hallmark_2020.gmt`, used by 22b, 24d, 35a_reactivity, 35e and 36c;
- `GO_Biological_Process_2023.pkl`, used by 28_fig4_de and 58.

Running `analysis/_checks/getlibs.py` once fills this cache. It also writes the Enrichr JSON libraries that 30b, 32b, 32e and 43 read.

## Data objects (`DATA/…`)

| file | content | produced by | public copy |
|---|---|---|---|
| `complete_glia_0925.h5ad`, `Glia_OBS_1125_v2.csv`, `Glia_PCA_coordinates_v2.npy` | snRNA-seq glia and non-neuronal nuclei with subpopulation labels | upstream: Cell Ranger → QC → subclustering (notebooks in `analysis/01_…` and `analysis/03_…`; whole-object steps not in the repository, see KNOWN_ISSUES) | figshare (Data availability) |
| `complete_glia_with_patient_groups.h5ad` (`GLIA_H5AD`, 266,769 nuclei) | the object every revision step reads (`X` = log-normalised; **use `common.glia_counts()` for raw counts**, see KNOWN_ISSUES) | `analysis/06_donor_stratification/0_patient_stratification.ipynb` | figshare |
| `adata_all_combined_final.h5ad`, `pd_scrnaseq/` | all nuclei incl. neurons (post-QC) | `analysis/01_qc_and_object_assembly/loompy_to_anndata.ipynb` | figshare |
| `modules_sc/<population>/moduleN.csv` (`MODS`) | snRNA-seq Hotspot module gene lists | Hotspot run (not in the repository; `analysis/05_gene_modules/Astrocytes_Hotspot_Analysis.ipynb` tests the scores) | Supplementary Tables |
| `DEGs/*_0226.csv`, `deg_analysis/deg_scores_populations_sc.csv` | original (submission) Wilcoxon DEG tables, used to compare old and new DE | first-round DE (`analysis/07_differential_expression/`) | — |
| `multiregion_sc/{astro,micro}_with_modules.h5ad` (`FULLARD`) | Fullard/Prashant multi-region atlas with module scores | `analysis/13_multiregion_and_external_cohorts/3_match_modules_to_multiregion_pd.ipynb` from the published atlas | atlas: Prashant et al. 2024 |
| `adata_annotated_modules_domains_with_straital_compartment.h5ad` (`XEN_DOM`), `adata_annotated_for_sample_representation.h5ad` (`XEN_SREPC`), `adata_srep.h5ad`, `adata_sample.h5ad` (`XEN_SREP`) | Xenium cells with domains and modules, grey-matter subset, GloScope representation | Xenium repository, notebooks 1–5 | Zenodo (Data availability) |
| `subtype_proportions_subject_pooled_crossvalidation.csv`, `subtype_proportion_correlation_subject_pooled.csv` | snRNA-seq vs Xenium subtype proportions (read by steps 10, 63) | Xenium repository `notebooks/6_snRNAseq_vs_xenium/6_1_…ipynb` | regenerate |
| `external_validation/<accession>/` | external datasets: Xu 2023 putamen GSE161045, Zhu 2024 PFC GSE202210, Wang 2024 SN GSE184950, Smajić 2022 midbrain GSE157783, Kamath 2022 SN GSE178265; `menon2026/menon2026_complete_rna.h5ad` (CELLxGENE) | downloaded; built by steps `06a`, `30a_menon`, `33_menon` | GEO / CELLxGENE |
| `published_datasets/adata_martirosyan.h5ad`, `…/siletti_non_neuronal.h5ad`, `…/bican_hmba_bg/` | reference atlases (Martirosyan 2024 SN, Siletti 2023, BICAN/HMBA basal ganglia astrocytes) | downloaded (`59a` for BICAN) | original publications |
| `scenic_resources/` | pySCENIC container `pyscenic_0.12.1.sif`, cisTarget hg38 v10 rankings, motifs, `allTFs_hg38.txt` | downloaded (aertslab) | aertslab resources |

## Files outside `DATA` that the code expects

| path | content | status |
|---|---|---|
| `PROJECT/Human_Samples_Combined_Metadata_v3.xlsx` | donor metadata (110 donors; `In original 56-donor cohort` marks the study cohort). Written by `analysis/02_donor_metadata/35a_th_metadata.py` from v2 + the TH IHC quantification | restricted; the cohort columns used are in Supplementary Table 1 |
| `PROJECT/TH_quantification/` | TH immunohistochemistry measurements (QuPath) | restricted |
| `PROJECT/xenium_panel/Z3DREH_hBrain_366g_gene_panel_FINAL_LIST.xlsx` | the 366-gene Xenium panel (also Supplementary Table 19) | request / Supplementary Table 19 |
| `PROJECT/config/donor_codes.tsv` | brain-bank ID → manuscript code | restricted (`docs/DONOR_IDS.md`) |
| `inputs/neuronal_mast/` | collaborator neuronal MAST results and MOFA factor weights (read by 58, 62) | not in the repository; results are in Supplementary Tables 15/21 |
| `results/30_menon2026/donor_metadata.csv` | Menon et al. 2026 Supplementary Table 1, placed by hand | from the publication |
| `envs/fonts/Arial*.ttf` | Arial for the editable PDFs (`style.py` stops if missing) | proprietary font, not redistributed; copy your own Arial TTFs there |
