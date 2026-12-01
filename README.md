# PD_striatial_scRNAseq

Code used to analyse the single-nucleus RNA-seq (snRNA-seq) data of the human striatum in Parkinson's disease (PD), for

> Munoz-Manchado A, Barba Reyes JM, Marco Salas S, González Ulloa G, Harder L, Rafati N, Chatzinikolaou M, Theis FJ, Hyman B, Serrano-Pozo A, Nilsson M. *Glial multicellular programs reveal distinct patient stratification in Parkinson's disease.* Research Square (preprint), 2026. DOI: [10.21203/rs.3.rs-9520754/v1](https://doi.org/10.21203/rs.3.rs-9520754/v1)

The spatial transcriptomics (Xenium) code is in the companion repository **[Moldia/PD_striatal_xenium](https://github.com/Moldia/PD_striatal_xenium)**.

This repository is organised by **analysis**, in the order of the paper. Each folder in `analysis/` answers one question. It holds every notebook and script for that question, whenever it was written: first-round notebooks and later scripts sit side by side, and each folder's README says what every file does, where its result appears in the paper, and its status. Scripts that also use the Xenium data are here as well, so the pipeline can run end to end from this repository.

---

## The analyses

| folder | question |
|---|---|
| [`analysis/01_qc_and_object_assembly`](analysis/01_qc_and_object_assembly/) | Quality control of the nuclei and assembly of the snRNA-seq objects; audits of the input objects |
| [`analysis/02_donor_metadata`](analysis/02_donor_metadata/) | Donor metadata, cohort description and covariates |
| [`analysis/03_subclustering_and_annotation`](analysis/03_subclustering_and_annotation/) | Subclustering and annotation of glial and non-neuronal cells; annotation quality and reference benchmarks |
| [`analysis/04_composition`](analysis/04_composition/) | Subpopulation abundance: PD vs control, caudate vs putamen, batch vs donor |
| [`analysis/05_gene_modules`](analysis/05_gene_modules/) | Hotspot gene modules (UPR, Reactive) and their per-cell scores |
| [`analysis/06_donor_stratification`](analysis/06_donor_stratification/) | Donor × region groups (UPR-high, Reactive, Homeostatic) and spatial donor groups; robustness and covariates |
| [`analysis/07_differential_expression`](analysis/07_differential_expression/) | PD vs control and donor-group differential expression |
| [`analysis/08_pathways_and_regulons`](analysis/08_pathways_and_regulons/) | KEGG Parkinson's disease pathway, UPR branches, reactivity gene sets, regulons |
| [`analysis/09_astrocyte_microglia_coupling`](analysis/09_astrocyte_microglia_coupling/) | Correspondence of astrocyte and microglia states; ligand–receptor communication |
| [`analysis/10_multicellular_factors`](analysis/10_multicellular_factors/) | Multicellular factor analysis (MOFAcell) |
| [`analysis/11_neuropathology_and_clinical`](analysis/11_neuropathology_and_clinical/) | Lewy body stage, amyloid, TH innervation, nigral pathology, genetics, sex, clinical scores |
| [`analysis/12_vascular_immune_and_ventricle`](analysis/12_vascular_immune_and_ventricle/) | Vascular and immune cells, distance to vessels, subventricular-zone cells |
| [`analysis/13_multiregion_and_external_cohorts`](analysis/13_multiregion_and_external_cohorts/) | The programs in the multi-region atlas and in eight independent PD cohorts |
| [`analysis/14_spatial_maps_and_domains`](analysis/14_spatial_maps_and_domains/) | Xenium whole-section maps and tissue-domain composition |
| [`analysis/15_snRNAseq_vs_xenium`](analysis/15_snRNAseq_vs_xenium/) | Xenium panel sufficiency and agreement between the two modalities |
| [`analysis/16_figures_tables_reports`](analysis/16_figures_tables_reports/) | Assembly of figures, Supplementary Tables, colour maps and reports |
| [`analysis/17_exploratory`](analysis/17_exploratory/) | Exploratory analyses not used in the paper |
| [`analysis/_shared`](analysis/_shared/) | `common.py` (paths, metadata loader, donor codes, shared helpers), `style.py` (fonts, palettes, editable PDFs), colour maps |
| [`analysis/_checks`](analysis/_checks/) | Small check scripts (input audits, ID and font audits, gene-set download) |

[`analysis/README.md`](analysis/README.md) lists every file of every folder in one table.

Other folders:
- [`slurm/`](slurm/) holds the SLURM job files.
- [`run_all.sh`](run_all.sh) is the driver.
- [`docs/`](docs/) holds the documentation.
- [`envs/`](envs/) holds the environments.
- [`config/`](config/) is where the private donor key goes.
- [`tools/`](tools/) holds publishing and path tools.

Every step writes its output to `results/<step>/` and `figures/<step>/` at the repository root. These folders are not tracked.

## Which code made which figure

- **[`docs/FIGURE_TO_CODE.md`](docs/FIGURE_TO_CODE.md)** maps every panel of the main and Extended Data figures, every Supplementary Table and every Response Figure to the notebook or script that draws it, with its output file and the steps it depends on.
- **[`docs/ANALYSIS_CATALOGUE.md`](docs/ANALYSIS_CATALOGUE.md)** describes every numbered script: its folder, inputs, outputs, dependencies and environment, and its **status**:
  - `manuscript`: in a figure panel or table, or needed to make one;
  - `response-only`: cited in the point-by-point response only;
  - `additional`: computed but not placed;
  - `superseded`: replaced by a later step, kept for traceability;
  - `infrastructure`: assembles figures, tables or reports.

  Nothing was dropped because it is not in the paper.
- **Step numbers** are global, for example `03_donor_classification_robustness.py` or `16_module_consistency_and_reactive.py`. Results folders, logs and the response all use these numbers, so they were kept. The first-round notebooks keep their original names. Each folder README marks which files are from the first analysis round and which were added during the revision.

## Reproducing the analyses

1. **Environments.** See [`envs/README.md`](envs/README.md). They are:
   - Python with scanpy (`rapids_singlecell`);
   - R 4.3 with MAST / edgeR / limma (`mast_rev`);
   - `liana` (LIANA, MOFAcell);
   - `deck_rev` (figure assembly);
   - `hotspot`;
   - the pySCENIC 0.12.1 container.
2. **Data.** See [`docs/DATA_AND_PATHS.md`](docs/DATA_AND_PATHS.md):
   - snRNA-seq counts and annotated objects are on figshare, and the Xenium objects on Zenodo (see the paper's Data availability statement);
   - external datasets are listed with their accessions;
   - the donor metadata sheet and the donor-code key are restricted; request them from the authors.
3. **Paths.** The code uses the absolute paths of the cluster where it ran. Run `tools/relocate_paths.sh` once to point them to your folders.
4. **Order.** See [`docs/PIPELINE_ORDER.md`](docs/PIPELINE_ORDER.md). In short:
   1. the upstream objects (folders 01, 03 and 06, and the Xenium repository);
   2. the metadata (`35a_th_metadata.py`, then `01_metadata_covariates.py`);
   3. `bash run_all.sh`;
   4. the steps that `run_all.sh` does not cover (listed in `PIPELINE_ORDER.md`, with the re-run drivers in `slurm/`);
   5. the figure and table builders in folder 16.
5. **Read [`docs/KNOWN_ISSUES.md`](docs/KNOWN_ISSUES.md) first.** It covers input problems that were found and fixed, for example the stored counts of oligodendrocytes and astrocytes and the original LIANA filter direction. It also lists the parts of the paper whose code is not in this repository.

## System requirements

- **Operating system.** Linux. The code was run on Rocky Linux 10.2 (x86-64) on an HPC cluster with the SLURM scheduler. The scripts are plain Python and R. Only `run_all.sh` and the files in `slurm/` need SLURM.
- **Software.** [`envs/README.md`](envs/README.md) describes the conda environments: short specifications in `envs/*.yml`, and full exports of the environments that ran the code in `envs/exact/*.yml`. Main versions:
  - Python 3.11.14 with scanpy 1.11.5, anndata 0.11.4 and gseapy 1.1.11;
  - R 4.3.3 with MAST 1.28.0, edgeR 4.0.16 and limma 3.58.1;
  - liana 1.7.0 and mofapy2 0.7.3 (Python 3.10);
  - hotspotsc 1.1.3;
  - pySCENIC 0.12.1 (container).

  Upstream processing used Cell Ranger 3.0.0.
- **Hardware.** No GPU or other special hardware is needed. Most steps run with 4–8 CPU cores and 32–64 GB of RAM. Steps that load the whole glial object or a large external atlas need 120–240 GB; each step's memory is set in its file in `slurm/`. Figure, table and report steps run on a desktop computer.

## Installation

```bash
git clone https://github.com/Moldia/PD_striatial_scRNAseq.git
cd PD_striatial_scRNAseq
for e in rapids_singlecell mast_rev liana hotspot deck_rev; do conda env create -f envs/exact/$e.yml; done
bash tools/relocate_paths.sh --project "$PWD" --data /path/to/data      # see docs/DATA_AND_PATHS.md
cp /path/to/donor_codes.tsv config/                                     # restricted, see docs/DONOR_IDS.md
```

Installation takes about 30–60 min, mostly for creating the conda environments. This is an estimate, not a timed value. Most steps need only `rapids_singlecell` and `mast_rev`.

## Demo

There is no separate demo dataset; this repository holds the analysis code of the study. A quick check of the core of the pipeline on the deposited data takes about 1–2 h on a cluster node:
1. **`analysis/02_donor_metadata/01_metadata_covariates.py`** builds the donor tables. It needs the restricted metadata sheet.
2. **`analysis/05_gene_modules/02_cell_module_scores.py`** computes per-nucleus UPR and Reactive scores (8 cores, 48 GB). Output: `results/02_cell_scores/glia_astro_micro_cell_scores.parquet`.
3. **`analysis/06_donor_stratification/03_donor_classification_robustness.py`** classifies every donor × region sample under 11 schemes and forms the consensus (4 cores, 64 GB). Output: `results/03_classification/`.

```bash
sbatch -J s01 slurm/run_py.sbatch analysis/02_donor_metadata/01_metadata_covariates.py
sbatch -J s02 slurm/02_cell_module_scores.sbatch
sbatch -J s03 slurm/03_donor_classification_robustness.sbatch
```

The `final_group` column of `results/03_classification/unit_classification_all_schemes.csv` should hold:
- 13 `UPR` (UPR-high);
- 16 `Reactive`;
- 67 `Other` (Homeostatic);
- 4 `Borderline`;
- 7 `Unclassified` (fewer than 30 astrocytes).

These are the group sizes of Fig. 4F.

## Instructions for use

- **On this study's data**, follow *Reproducing the analyses* above. A single step runs with `sbatch -J <name> slurm/run_py.sbatch analysis/<folder>/<step>.py`. Without SLURM, use `conda run -n rapids_singlecell python analysis/<folder>/<step>.py`, run from the repository root.
- **To score the programs in another dataset**, see `analysis/05_gene_modules/02_cell_module_scores.py` and `analysis/13_multiregion_and_external_cohorts/06a_external_build_and_score.py`. They score the module gene lists (Supplementary Tables) with `scanpy.tl.score_genes`. The second script is the template used for the eight external cohorts.
- **Imports.** Scripts import shared code from `analysis/_shared/` and other steps by module name. Each script adds the `analysis/` folders to its import path, so a script can be run from anywhere.

## Published copy and donor IDs

The analyses were developed in a private project folder. [`tools/sync_to_repos.py`](tools/sync_to_repos.py) copies the code and documentation from there, and [`tools/restructure.py`](tools/restructure.py) places it in this layout. No data, results, figures, logs or metadata sheets are copied.

The code is changed in three ways only:
- **Donor IDs.** Raw brain-bank donor IDs are kept out ([`docs/DONOR_IDS.md`](docs/DONOR_IDS.md)). A string literal holding a raw ID becomes a lookup, `raw('E8')`, through a private key file. Raw IDs in comments and text become manuscript codes. Notebook outputs that showed raw IDs were removed; the code cells are kept.
- **Paths.** Folder paths were adapted to this layout. Scripts find shared code and other steps through the `analysis/` folders, and old output locations point to the repository root.
- **Wording.** Mentions of the journal submission were replaced by neutral wording.

`PROVENANCE.tsv` lists every file with its source in the project, its md5 before and after, and each change. Two checks cover these changes:
- `tools/verify_equivalence.py` checks that the published `common.py` gives the same values as the original, and that all code parses.
- `tools/verify_layout.py` checks that every import and every referenced path resolves in this layout.

## Contact

S. Marco Salas and A. B. Muñoz-Manchado (corresponding author). Please open an issue for questions about the code.

## Citation

If you use this code, please cite the preprint:

> Munoz-Manchado A, Barba Reyes JM, Marco Salas S, González Ulloa G, Harder L, Rafati N, Chatzinikolaou M, Theis FJ, Hyman B, Serrano-Pozo A, Nilsson M. *Glial multicellular programs reveal distinct patient stratification in Parkinson's disease.* Research Square (preprint), 2026. DOI: [10.21203/rs.3.rs-9520754/v1](https://doi.org/10.21203/rs.3.rs-9520754/v1)

## License

MIT License; see [`LICENSE`](LICENSE). The license covers the code. The data are under the terms of their repositories (see the paper's Data availability statement).
