# PD_striatial_scRNAseq

Code used to analyse the single-nucleus RNA-seq (snRNA-seq) data of the human striatum in Parkinson's disease (PD), for

> Munoz-Manchado A, Barba Reyes JM, Marco Salas S, González Ulloa G, Harder L, Rafati N, Chatzinikolaou M, Theis FJ, Hyman B, Serrano-Pozo A, Nilsson M. *Glial multicellular programs reveal distinct patient stratification in Parkinson's disease.* Research Square (preprint), 2026. DOI: [10.21203/rs.3.rs-9520754/v1](https://doi.org/10.21203/rs.3.rs-9520754/v1)

The spatial transcriptomics (Xenium) code is in the companion repository **[Moldia/PD_striatal_xenium](https://github.com/Moldia/PD_striatal_xenium)**. Analyses that combine both modalities, such as snRNA-seq vs Xenium agreement or label transfer to Xenium, are in this repository. Copies of the spatial ones are also in the Xenium repository.

This repository holds the whole snRNA-seq code tree of the project:
- the original submission notebooks, by the first author and by S. Marco Salas;
- the analyses added during the revision, including checks that were not placed in the paper;
- the documentation that links every figure panel to its code.

---

## Repository map

| folder | what it holds | when it was written |
|---|---|---|
| [`sc_exploration/juanma_original_code/`](sc_exploration/juanma_original_code/) | J. M. Barba-Reyes' notebooks: QC, astrocyte and microglia subclustering and annotation, CLR composition, DEG, KEGG PD score, Hotspot module tests, pySCENIC, LIANA, Braak association. Its README gives the run order and the inputs of each notebook. | original submission |
| [`sc_exploration/`](sc_exploration/) notebooks `0`–`5` | S. Marco Salas' downstream notebooks: original donor stratification (AR1/AR2 > 10%), group DE, snRNA-seq vs Xenium module matching, projection onto the multi-region atlas, cell-type matching to Siletti / Martirosyan, caudate vs putamen DE. | original submission |
| [`sc_exploration/`](sc_exploration/) scripts `6*`–`8*` | Xenium panel sufficiency, silhouettes, signature concordance and composition divergence, written for reviewer comments R1.6 and R1.8. Revision step 26a reads their panel gene list. | revision (Aug 2026) |
| [`sc_exploration/prior_tests/`](sc_exploration/prior_tests/) | Exploratory notebooks: GloScope trials, LIANA with pyDESeq2, scCellFie. `loompy_to_anndata.ipynb` is the only record of how the combined snRNA-seq object was assembled. | exploratory |
| [`revision/`](revision/) | Every analysis added or redone for the revision: about 165 numbered scripts (`scripts/`), their SLURM files (`slurm/`), the driver `run_all.sh`, executed notebooks, reports and environment files. Start with [`revision/README.md`](revision/README.md). | revision (Oct–Dec 2026) |
| [`ngs_exploration/`](ngs_exploration/) | Program scores in bulk RNA-seq (GSE68719). Additional analysis, not in the paper. | exploratory |
| [`docs/`](docs/) | The documentation: figure→code map, analysis catalogue, data and paths, pipeline order, known issues, donor IDs. | — |
| [`envs/`](envs/) | Exact conda exports of the environments that ran the code, plus R package versions. | — |
| [`config/`](config/) | Where the private donor-code key goes (`donor_codes.tsv`, not in git); see [`docs/DONOR_IDS.md`](docs/DONOR_IDS.md). | — |
| [`tools/`](tools/) | Scripts that build this repository from the project folder, check the published copies, and adapt paths to a new machine. | — |
| `PROVENANCE.tsv` | One row per published file: its source in the project, md5 before and after publication, and what changed (see below). | — |

## Which code made which figure

- **[`docs/FIGURE_TO_CODE.md`](docs/FIGURE_TO_CODE.md)**: for every panel of the main figures and Extended Data figures, every Supplementary Table and every Response Figure, the script or notebook that draws it, its output file and the steps it depends on.
- **[`docs/ANALYSIS_CATALOGUE.md`](docs/ANALYSIS_CATALOGUE.md)**: every revision script grouped by question, with inputs, outputs, dependencies, environment and a **status**:
  - `manuscript`: in a figure panel or table, or needed to make one.
  - `response-only`: cited in the point-by-point response only.
  - `additional`: computed but not placed in the paper.
  - `superseded`: replaced by a later step, kept for traceability.
  - `infrastructure`: assembles figures, tables or reports.

  Nothing was dropped because it is not in the paper. Additional analyses stay in the repository and are labelled as such.

## Reproducing the analyses

1. **Environments.** These are listed in [`envs/README.md`](envs/README.md):
   - Python with scanpy (`rapids_singlecell`);
   - R 4.3 with MAST / edgeR / limma (`mast_rev`);
   - `liana` (LIANA, MOFAcell);
   - `deck_rev` (figure assembly);
   - `hotspot`;
   - the pySCENIC 0.12.1 container.
2. **Data.** These are listed in [`docs/DATA_AND_PATHS.md`](docs/DATA_AND_PATHS.md):
   - snRNA-seq counts and annotated objects: figshare (see the paper's Data availability statement).
   - Xenium objects: Zenodo.
   - External datasets: download links per dataset.
   - Restricted (not public): the donor metadata sheet and the donor-code key. Request them from the authors.
3. **Paths.** The code still uses the absolute paths of the cluster where it ran. Run `tools/relocate_paths.sh` once to point them to your folders; the paths are listed in [`docs/DATA_AND_PATHS.md`](docs/DATA_AND_PATHS.md).
4. **Order.** Run the steps in this order (details in [`docs/PIPELINE_ORDER.md`](docs/PIPELINE_ORDER.md)):
   1. upstream objects (original notebooks and the Xenium repository);
   2. metadata (`35a_th_metadata.py`, then `01`);
   3. `bash revision/run_all.sh`;
   4. the steps that `run_all.sh` does not cover. They are listed in `PIPELINE_ORDER.md`, with the driver scripts `revision/slurm/38_*_rerun.sh` and `63*_lt_*.sbatch`;
   5. figure and table builders.
5. **Read [`docs/KNOWN_ISSUES.md`](docs/KNOWN_ISSUES.md) first.** It lists input problems found and fixed during the revision, such as the counts layer of oligodendrocytes and astrocytes and the original LIANA filter direction. It also lists the parts of the paper whose code is not in this repository.

## System requirements

- **Operating system.** Linux. The code was run on Rocky Linux 10.2 (x86-64) on an HPC cluster with the SLURM scheduler. The scripts are plain Python and R. Only `run_all.sh` and the `revision/slurm/` files need SLURM.
- **Software.** Conda environments with pinned versions are described in [`envs/README.md`](envs/README.md). Short specifications are in `revision/env/*.yml`, and full exports of the environments that ran the code are in `envs/exact/*.yml`. Main versions:
  - Python 3.11.14 with scanpy 1.11.5, anndata 0.11.4 and gseapy 1.1.11;
  - R 4.3.3 with MAST 1.28.0, edgeR 4.0.16 and limma 3.58.1;
  - liana 1.7.0 and mofapy2 0.7.3 (Python 3.10);
  - hotspotsc 1.1.3;
  - pySCENIC 0.12.1 in its container.

  Upstream processing used Cell Ranger 3.0.0.
- **Hardware.** No GPU or other special hardware is needed. Most steps run with 4–8 CPU cores and 32–64 GB of RAM. Steps that load the whole glial object or large external atlases need 120–240 GB; each step's memory is set in its file in `revision/slurm/`. Figure, table and report steps run on a desktop computer.

## Installation

```bash
git clone https://github.com/Moldia/PD_striatial_scRNAseq.git
cd PD_striatial_scRNAseq
for e in rapids_singlecell mast_rev liana hotspot deck_rev; do conda env create -f envs/exact/$e.yml; done
bash tools/relocate_paths.sh --project "$PWD" --data /path/to/data      # see docs/DATA_AND_PATHS.md
cp /path/to/donor_codes.tsv config/                                     # restricted, see docs/DONOR_IDS.md
```

Expected install time is about 30–60 min, mostly for creating the conda environments. This is an estimate and has not been timed. Most steps need only `rapids_singlecell` and `mast_rev`.

## Demo

There is no separate demo dataset: this repository contains the analysis code of the study. A quick check of the core of the pipeline on the deposited data takes about 1–2 h on a cluster node:
1. `01_metadata_covariates.py` builds the donor tables. It needs the restricted metadata sheet.
2. `02_cell_module_scores.py` computes per-nucleus UPR and Reactive program scores. It uses 8 cores and 48 GB, and writes `revision/results/02_cell_scores/glia_astro_micro_cell_scores.parquet`.
3. `03_donor_classification_robustness.py` classifies every donor × region sample under the 11 schemes and forms the consensus. It uses 4 cores and 64 GB, and writes `revision/results/03_classification/` (`unit_classification_all_schemes.csv`, `donor_group_classification_revision.csv` and the scheme agreement tables).

```bash
cd revision
sbatch -J s01 slurm/run_py.sbatch scripts/01_metadata_covariates.py
sbatch -J s02 slurm/02_cell_module_scores.sbatch
sbatch -J s03 slurm/03_donor_classification_robustness.sbatch
```

Expected result: the `final_group` column of `03_classification/unit_classification_all_schemes.csv` holds 13 `UPR` (UPR-high), 16 `Reactive`, 67 `Other` (Homeostatic), 4 `Borderline` and 7 `Unclassified` samples. Unclassified samples have fewer than 30 astrocytes. These are the group sizes of Fig. 4F.

## Instructions for use

- **On this study's data**, follow *Reproducing the analyses* above. A single step runs with:

  ```bash
  sbatch -J <name> revision/slurm/run_py.sbatch revision/scripts/<step>.py
  ```

  Without SLURM, use `conda run -n rapids_singlecell python revision/scripts/<step>.py`.
- **To score the programs in another dataset**, see `revision/scripts/02_cell_module_scores.py` and `06a_external_build_and_score.py`. They use the module gene lists (Supplementary Tables) with `scanpy.tl.score_genes`. The second script is the template used for the eight external cohorts.

## What differs from the working copy

The project was developed in a private folder. [`tools/sync_to_repos.py`](tools/sync_to_repos.py) builds this repository from it. It copies code and documentation only: no data, results, figures, logs or metadata sheets. It changes code in one way only: **raw brain-bank donor IDs are kept out of the public repository** ([`docs/DONOR_IDS.md`](docs/DONOR_IDS.md)).
- A string literal holding a raw ID becomes a lookup, `raw('E8')`, through a private key file. The code runs unchanged when the key is present.
- Raw IDs in comments, docstrings and Markdown are replaced by the manuscript codes (A1–F6, N1–N4).
- Notebook outputs that showed raw IDs were removed. The code cells are kept.

`PROVENANCE.tsv` lists every file and what changed in it. `tools/verify_equivalence.py` checks that:
- the published `common.py` defines exactly the same values as the original;
- every substitution can be reversed;
- all code still parses.

Script numbers, file names and folder layout are the same as in the working copy. Results, logs and the paper's figure and table numbering all refer to them.

## Contact

S. Marco Salas (snRNA-seq revision, Xenium) and A. B. Muñoz-Manchado (corresponding author). Please open an issue for questions about the code.

## Citation

If you use this code, please cite the preprint:

> Munoz-Manchado A, Barba Reyes JM, Marco Salas S, González Ulloa G, Harder L, Rafati N, Chatzinikolaou M, Theis FJ, Hyman B, Serrano-Pozo A, Nilsson M. *Glial multicellular programs reveal distinct patient stratification in Parkinson's disease.* Research Square (preprint), 2026. DOI: [10.21203/rs.3.rs-9520754/v1](https://doi.org/10.21203/rs.3.rs-9520754/v1)

## License

MIT License; see [`LICENSE`](LICENSE). The license covers the code. The data are under the terms of their repositories (see the paper's Data availability statement).
