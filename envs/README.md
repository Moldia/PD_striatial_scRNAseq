# Environments

Two sets of environment files are provided:
- `revision/env/*.yml` are short specifications that list the main packages.
- `envs/exact/*.yml` are full `conda env export --no-builds` dumps of the environments that ran the code, taken on 2026-12-01. Use these to reproduce exact versions. They were exported on Linux x86-64; the `rapids_singlecell` environment also contains the CUDA/RAPIDS stack, which the analyses do not need, so on machines without a GPU drop the `rapidsai`/`nvidia` channels and packages.

| environment | used by | key versions |
|---|---|---|
| `rapids_singlecell` (Python 3.11) | almost every Python step (`slurm/run_py.sbatch` default), `sc_exploration` scripts 6–8 | scanpy 1.11.5, anndata 0.11.4, pandas 2.2.2, numpy 2.2.6, scipy 1.14.1, scikit-learn 1.5.2, statsmodels 0.14.5, harmonypy 0.2.0, gseapy 1.1.11 |
| `mast_rev` (R 4.3.3) | DE and other R steps: 05b, 05d, 05e, 05g, 13a, 13c, 13d, 20b, 22, 24b, 35d | MAST 1.28.0, edgeR 4.0.16, limma 3.58.1, lme4 1.1-37, SingleCellExperiment 1.24.0, zellkonverter 1.12.1, data.table 1.17.8, arrow 21.0.0 (Bioconductor packages installed inside the env with BiocManager) |
| `liana` (Python 3.10) | 31a, 31b (cell communication), 36a–c (MOFAcell) | liana 1.7.0, decoupler 2.1.4, mofapy2 0.7.3, muon 0.1.7, pydeseq2 0.5.2, scanpy 1.11.5 |
| `deck_rev` (Python 3.11) | figure assembly and audits: 15, 25, 47_figure_mockups, 66, 99 | pymupdf, python-pptx, matplotlib |
| `hotspot` | Hotspot module checks | hotspotsc 1.1.3, scanpy 1.11.5 |
| pySCENIC container | 61b, 61c | `aertslab/pyscenic:0.12.1` as an Apptainer image (`DATA/scenic_resources/pyscenic_0.12.1.sif`), cisTarget hg38 RefSeq r80 v10 databases |
| `gloscope.yaml`, Xenium repo `env/patpy.yml` | GloScope sample representation (original `sc_exploration/0`, Xenium notebook 5_0) | patpy |

The original-submission notebooks name their kernels in the notebook metadata (`patpy`, `patpy2`, `troutpy2`). These are earlier versions of the environments above.
