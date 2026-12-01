# Audit: raw counts layer of the glia object (step 38, 2026-10-21)

**Object:** `complete_glia_with_patient_groups.h5ad` (same in `complete_glia_0925.h5ad`).
**Finding:** `layers['counts']` is wrong for oligodendrocytes (and misassigned for astrocytes and ependymal cells), while
`X` = log1p(normalize_total(counts)) is correct for every nucleus and inverts to integer counts (max deviation 0.003).
**Fix applied:** oligodendrocyte counts rebuilt from `X` (`common.glia_counts`, `38a_glia_counts_audit.py`; file
`DATA/complete_glia_oligodendrocytes_counts_from_X.h5ad`); every oligodendrocyte analysis re-run. Astrocytes/EpCs: same
fix, approved by Sergio on 2026-10-21 (section 3); their analyses re-run as stage 2 (`slurm/38_astro_rerun.sh`). Manuscript and rebuttal text: **not changed** (section 4 lists what to update).

## 1. Layer vs X-derived counts, per population

`results/38_counts_audit/population_agreement.csv`, `population_batch_agreement.csv` (job 41865204) and
`scratch/astro_counts_rowmatch.py` (job 41865254).

| population | nuclei | identical nuclei | layer row = counts of another nucleus | gene-mean r | verdict |
|---|---|---|---|---|---|
| Oligodendrocytes | 150,541 | 0.0% | 0.0% | 0.001 | genes shifted (MBP/PLP1 ≈ 0, TH/GAD1/PECAM1 high) → **fixed** |
| Astrocytes | 40,883 | 3.4% | 74% (offset 13–21 rows) | 0.994 | rows misassigned between nuclei → **fixed (stage 2)** |
| EpCs | 6,518 | 2.0% | 22% (offset ~315 rows) | 0.881 | rows misassigned → **fixed (stage 2)** |
| OPCs | 34,828 | 99.5% | – | 0.999 | OK (batch 1: 88.8% identical) |
| Microglia, PM, Vascular, Fibroblasts, Lymphocytes | 33,999 | 99.9–100% | – | 1.000 | OK |

Lineage markers (mean counts per nucleus, all 150,541 oligodendrocytes; `marker_means.csv`):

| matrix | MBP | PLP1 | MOBP | ST18 | TH | GAD1 | PECAM1 |
|---|---|---|---|---|---|---|---|
| layer counts | 0.58 | 0.04 | 0.01 | 0.00 | 2.76 | 3.57 | 2.06 |
| rebuilt from X | 25.7 | 38.0 | 11.5 | 34.5 | 0.00 | 0.03 | 0.01 |

## 2. Oligodendrocyte results, old vs new

Old = `results/_superseded_2026-10-21_oligo_counts/` (layer counts); new = counts rebuilt from X. DEG = FDR < 0.05 and
|log2FC| > 0.25. Full tables: `results/38_counts_audit/old_vs_new_*.csv`.

_Filled in after the re-run (jobs in `logs/38_oligo_rerun_submit.txt`)._

## 3. Astrocytes and ependymal cells (fixed in stage 2)

**Evidence.** 74% of astrocyte layer rows are byte-identical to the X-derived counts of a *different* astrocyte nucleus
(typical offset 13–21 rows in object order); of these, only 59% belong to the same donor, 47% to the same sample and 44%
to the same subpopulation. The per-nucleus correlation of log counts between layer and X is no better for the nucleus
itself (median 0.52) than for a random astrocyte (0.51). X is the matrix the AR1/AR2 annotation and the Hotspot
modules come from (step 26: astro UPR m1 → AR1 AUROC 0.90 on X, 0.63 on the layer), so the layer is the misaligned one.

| Batch | astrocytes | identical | row found at another nucleus | median layer / X total | EpCs | identical | found elsewhere |
|---|---|---|---|---|---|---|---|
| 1 | 454 | 7.9% | 9.7% | 1.14 | 13 | 0% | 0% |
| 2 | 4,949 | 26.9% | 79.2% | 1.00 | 880 | 15.1% | 25.3% |
| 3 | 14,022 | 0.1% | 85.8% | 0.97 | 695 | 0% | 10.6% |
| 4 | 20,132 | 0.0% | 70.9% | 0.97 | 4,924 | 0% | 23.0% |
| 5 | 1,326 | 0.0% | 0.0% | 0.75 | 6 | 0% | 0% |

**Analyses that used astrocyte (or EpC) layer counts (all re-run in stage 2):**

- `05a` astrocyte inputs → MAST/edgeR `05b/05d/05e/05f/05g`, summaries `05c`; PD-vs-control variants `13a/13c/13d`, `13b`,
  `13e`; amyloid `20b/20c`, `22/22b`; Braak stage `24b/24c/24d`; TH `35d/35e`; Fig. 4G–I and ED Fig. 6 (`28_fig4_de_programs`);
  Fig. 2/3 DEG–marker overlaps (`34_fig2_3_deg_marker_overlap`, `35_fig2_3_manuscript_panels` dot plots); report
  table R1.9 (astrocytes 41 / 0 UPR-vs-Other DEGs etc.) and Response Figures built on them.
- `16_module_consistency_and_reactive` (this-study astrocyte counts) → `16b`, `17` scorecard.
- `23_amyloid_vs_reactive_genes` (AR2-vs-rest markers from layer counts).
- `30a_state_rank_lists` (astrocyte state rankings, R1.15) → `30b/30c`, ED Table 9.
- `31a/31b/31c` LIANA (astrocyte and EpC senders/receivers, incl. SPP1–CD44 M1→AR2) → ED Table 10.
- `36a–d` MOFAcell (astrocyte view; EpCs not a view).
- `02_cell_module_scores` `n_counts`/`n_genes` QC columns only (scores use X). `26a` loads the layer but does not use it.
- Not affected: microglia, OPC, vascular/immune analyses (`32b/32d/32e`), all Xenium analyses, all analyses on X.

Decision (Sergio, 2026-10-21): "Yes, extend the counts-from-X fix and the re-runs to astrocytes and EpCs too."
`common.COUNTS_FROM_X_POPULATIONS` = Oligodendrocytes, Astrocytes, EpCs; old-vs-new astrocyte numbers in section 2.

## 3b. Are the cell annotations (obs) aligned with X? Y-gene check (38d)

`analysis/01_qc_and_object_assembly/38d_obs_sex_alignment.py` (job 41948112); tables `results/38_counts_audit/sex_alignment_{by_population_batch,by_donor,by_sample}.csv`;
summary `scratch/38d_summary.py`. XIST and UTY are not in this object (removed upstream), so the check is one-sided. A
nucleus is Y+ if any of RPS4Y1, DDX3Y, KDM5D, EIF1AY, ZFY, PCDH11Y, TBL1Y or TMSB4Y is detected in X, and the Y+ rate is
compared with the donor's sex (metadata v3; the obs `Sex` column agrees with it for 100% of nuclei).

**Result: obs is aligned with X.** There is no population- or batch-specific misalignment like the one in the counts layer.

| | female donors (n = 15, C3 excluded) | male donors (n = 40) |
|---|---|---|
| Y+ nuclei, per donor | 1.3–3.4% | 54–85% (median 74%) |
| Y+ nuclei, per population (pooled) | 0.8% (lymphocytes) – 5.4% (OPCs) | – |

- No male sample × population (≥ 20 nuclei) falls below 44% Y+. Female rates are at the level of ambient RNA and doublets;
  OPCs are the highest (5.4%; up to 25% in small samples of F5 and F2).
- **The check is sensitive to misassignment (positive control).** On the astrocyte `layers['counts']`, 22 of 103 astrocyte
  samples change sex call: male samples drop to 0–5% Y+ (C10, D4, D1, B6) and female samples rise to 74–82% (D10, F6).
  Female astrocytes overall are 12.8% Y+ in the layer vs 2.1% in X.

**Exception (needs Sergio): donor C3 (C3) is recorded female but its nuclei are male.** 78% of C3's 4,275 nuclei are
Y+, across every population (astrocytes 85–90%, OPCs 88–91%, oligodendrocytes 71–72%, microglia 56–71%) and in both
samples (125 and 126). That is the male level, and it is uniform, so this is not an annotation-row shift. Either the
recorded sex of C3 is wrong, or samples 125/126 come from another (male) donor. The obs `Sex` column also says female,
so the mismatch is upstream of the object (metadata or sample tracking).
- **Stakes:** C3 is a control in group Other in both regions, so no UPR/Reactive call depends on it.
- **What it affects:** the sex covariate of every DE model (05, 13, 20, 22, 24, 35d) and the sex analyses (male bias of UPR, step 32).
- **If it is a sample swap:** all of C3's donor metadata (diagnosis, age < 60 flag, pathology) would be in question.
- **To resolve:** check sex in the C3 sample records and in any genotype data, and check the Xenium sections of C3,
  if present, against a Y-gene panel probe.

## 4. Manuscript / rebuttal statements to revisit (not edited)

_Filled in after the re-run._
