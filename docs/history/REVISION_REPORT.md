# Revision report: analyses and results by reviewer comment

_Last updated: 2026-10-14 (metadata v2: `Human_Samples_Combined_Metadata_v2.xlsx`; legacy `Braak Stage` column deprecated, see deep dive F). All analyses live in `revision/` (scripts → executed notebooks → results). Changes to the original workflow are listed in `reports/CHANGELOG.md`; the original code is frozen in `_snapshot_original_code_2026-10-13/`._

**Status:** ✅ done · 🟡 partly done or needs a decision · ⏳ running · ⬜ not started · ✍️ text only

**Conventions.**
- Analysis unit = **donor × region** (putamen and caudate treated independently): 107 units from 56 donors. Units with fewer than 30 astrocytes are "unclassifiable".
- Cohort = all 56 donors. Flagged donors are used only in sensitivity analyses:
  - incidental-LBD controls: C2 (F2 no longer flagged: its LBD Braak was set to blank in metadata v2);
  - DBS/pallidotomy: A2, A5, B7, C5, C7;
  - infection/sepsis: D4, D9, E4, E5, E6;
  - age < 60: C3, C6, C9, D5, E10.
- Multiple testing: Benjamini–Hochberg (BH).
- **snRNA donor groups were redefined** (notebook 03) as the consensus of 7 astrocyte-based schemes. Of 107 units, 96 are classified: 13 UPR, 16 Reactive, 67 Other, plus 4 borderline. The other 7 can't be classified, so they get no label.
  - The new groups reproduce the v1 labels for **53 of 54** classifiable donors. The one change is E6: it has 0 astrocytes in putamen and is positive for both programmes in caudate, so it is now Unclassified.
  - Xenium groups (GloScope) are unchanged.

## Where everything is
| notebook (`revision/notebooks/`) | content | comments |
|---|---|---|
| `01_metadata_covariates` | Extended Data Table 1; age; PD vs control covariates | R1.1–1.4, R1.10, R1.18 |
| `02_cell_module_scores` | per-cell UPR/Reactive module scores; module specificity (AUROC) | R1.11, R1.13, R2.4 |
| `03_donor_classification_robustness` | 11 classification schemes, consensus, co-occurrence, region and astro–micro concordance | R1.8, R1.13, R3, R2.4a |
| `04_group_sensitivity_v1` | sensitivity analyses, v1 comparison, covariates by group | R1.2–1.4, R1.18, R3, R2 minor 4 |
| `05_de_mast_pseudobulk` | MAST (fixed and random effect) and edgeR pseudobulk DE | R1.9, R3 P22, R1.13, Fig. 4 |
| `06_external_validation` | 6 public datasets + Fullard; technical regression; random-gene-set null | R1.12, R2.4a/b |
| `07_prior_crossmodal_panel_results` | earlier snRNA-vs-Xenium and panel analyses (`sc_exploration/6–8`) | R1.6, R1.8, R1.11 |
| `08_composition_and_extras` | composition with BH; DAM/SVZC/lymphocytes; nigral pathology vs glial states | R3, R2 minor 1/2, R3 minor, R1.10 |
| `09_upr_branch_hspa5` | UPR-branch genes and HSPA5 per subpopulation | R2.2 |
| `19_braak_columns_metadata_v2` | metadata v2: legacy Braak Stage vs LBD/NFT Braak; composition and groups across stages; Xenium sources of variation | R1.4, R1.10, R3 |

---

## Headline results for the rebuttal
1. **The donor stratification is robust.** Eleven independent schemes give the same groups. The revised groups match v1 for 53/54 donors, and putamen and caudate of the same donor agree (UPR 5/5, Reactive 4/6). snRNA-seq and Xenium subtype frequencies agree in the same donors (AR1 ρ = 0.85, AR2 0.72, MH_HSP 0.93).
2. **Stratification, not case–control averaging, carries the signal (strongest new result).**
   - Covariate-aware pseudobulk (age, sex, PMI, brain bank; donor × region as the sample) finds **no PD-vs-control DEGs** in any glial type or region (0 everywhere except 16 genes in putamen OPCs).
   - **UPR vs Other** gives 530–2,693 DEGs in microglia, oligodendrocytes and OPCs. These cell types were *not* used to define the groups, so the result is not circular and shows the programme is multicellular.
3. **The two programmes are transcriptionally distinct, but they are not strictly mutually exclusive at the donor level.**
   - UPR and Reactive DEG sets overlap with Jaccard 0.003–0.04. Shared genes mostly change in opposite directions, and genome-wide log fold changes are uncorrelated (|ρ| < 0.1).
   - Units carrying both programmes are rarer than expected (0–1 observed vs 2.4–3.5 expected; p = 0.06–0.19), but this is not significant. → **Use "largely non-overlapping", not "mutually exclusive".**
4. **The UPR programme generalises; the Reactive programme does so less.**
   - UPR scores are higher in PD in **15/16** dataset × cell-type comparisons across 7 cohorts (sign test p = 5×10⁻⁴).
   - In the multiregion atlas, donor-level UPR is consistent across 5 regions well above a random-gene-set null (ρ ≈ 0.75 vs 0.39–0.44; empirical p = 0.02, the minimum possible with 50 permutations).
   - Microglial Reactive is also above the null; **astrocytic Reactive is not** (ρ 0.52 vs null 0.41, p = 0.20).
5. **Confounders do not explain the groups.**
   - Age, PMI, LBD Braak, Thal, NFT Braak, CERAD, CVD, APOE4, SN pallor, disease duration and age at onset are all unrelated to group (all BH q > 0.6).
   - PD enrichment of programme units is OR 3.9 (p = 0.011, q = 0.034), stable in direction under every exclusion (OR 2.9–5.1). It loses significance with fewer units: p = 0.07 with one unit per donor and p = 0.08 without donors < 60.
6. **Corrections the rebuttal needs.**
   - Age: controls ≥60 are *older* than PD, not younger.
   - Male bias: present but not significant at unit level (8 M / 1 F, p = 0.42).
   - Composition: no PD-vs-control composition test survives BH across all tests.
   - MH_HSP microglia are heat-shock-dominated (HSPA1A high) rather than ER-UPR (HSPA5 moderate). AR1 carries both.

![Figure A. Revised snRNA donor groups: astrocyte composition of every donor×region unit (top strip = group; PD yellow / Control blue). AR1-rich units = UPR, AR2-rich = Reactive.](../figures/10_report/F02_astro_composition_by_group.png)
*Figure A. Revised snRNA donor groups: astrocyte composition of every donor×region unit (top strip = group; PD yellow / Control blue). AR1-rich units = UPR, AR2-rich = Reactive.*

---

# Reviewer #1

### R1.1 — Comprehensive donor metadata ✅
- **Done.** Per-donor Extended Data Table 1 with anonymised IDs (A1–F6, as in the manuscript): condition, bank, age (90+ flagged), sex, PMI, regions, LBD Braak plus consensus LB category, Thal, NFT Braak, CERAD, NIA-AA, CVD, APOE, SN pallor, onset, duration, LB density, genetics flags. → `results/01_metadata/extended_data_table1_donors.csv`.
- **Coverage (metadata v2):** Thal 37/56, LBD Braak 40/56, CERAD 39/56, CVD 35/56, APOE 28/56, quantitative LB counts 14/56.
- **To do:** drop the internal flag and free-text columns before submission.

### R1.2 — Age imbalance ✅ (changes the draft answer)
- **Done.** Recomputed from the updated sheet.
- **Result.**
  - PD 77.0 ± 7.0 (median 77, 58–88, none ≥90). Control 76.5 ± 17.1 (median 82, 25–90+; 6 donors ≥90, 4 donors <60).
  - All donors: MWU p = 0.20. **Controls ≥60 vs PD: p = 0.004, with controls older** (median 88). ≥90: 6/20 vs 0/36 (p = 0.001).
  - Age vs revised group: p = 0.67. Without donors < 60: PD enrichment OR 2.9 (p = 0.08).
  - Age is a covariate in all new DE models.
- **Response.** Reverse the draft wording: controls are older, which biases *against* finding PD-enriched reactive programmes. The youngest PD donor is 58, not 60.



![Figure R1.2. Age at death by condition (dashed line 60 y).](../figures/10_report/F01_age_by_condition.png)
*Figure R1.2. Age at death by condition (dashed line 60 y).*

### R1.3 — Thal / amyloid and vascular co-pathology ✅
- **Done.**
  - Variance decomposition (Juanma; Harmony PCA, mean R² over 20 PCs): Thal 0.45%, CVD 0.27%, sex 0.28% vs subpopulation 5.4%.
  - New: co-pathology vs revised groups.
- **Result.**
  - Thal p = 0.29, CERAD 0.64, NFT Braak 0.26, CVD 0.57, APOE4 0.36 across groups (all q > 0.6).
  - PD vs control does not differ in Thal (q = 0.32), CERAD (0.26) or CVD (0.78).
  - Hypertension is recorded only in free text for NIH donors.
- **Text.** Remove "sex has no expected biological effect" from the R² paragraph.

### R1.4 — Braak distribution; LB pathology in controls ✅
- PD LBD Braak (metadata v2): stage 2 n=1, 3 n=12, 4 n=14, 5 n=2, missing 7 (D10's former stage 1 was its tau stage and is now blank). Too few early or late cases for a progression analysis; state this.
- **One control has incidental LB pathology** (C2). F2's former value equalled its tau stage and the report states no α-synuclein immunoreactivity, so it is blank in v2. Without C2, PD enrichment is OR 3.6 (p = 0.019).
- LBD Braak vs group (PD units): p = 0.72; NFT Braak p = 0.26. Add the consensus LB category (PMID 33399945) per donor to Table 1.

### R1.5 — Data availability ✍️ 🟡
Fix the figshare DOI (Juanma); upload the new Xenium slides (Sergio).

### R1.6 — Xenium panel and sufficiency 🟡 (`07`)
- **Done earlier** (`sc_exploration/6*–8*`): classifier restriction experiment, silhouettes, signature concordance.
- **Result.**
  - Microglial states stay resolvable with the panel: F1 full → panel = M1 0.69→0.58, DAM 0.76→0.66, MH_HSP 0.74→0.64, MH 0.84→0.79.
  - Oligodendroglial states lose the most (immOL-B Δ0.61).
  - For astrocyte states the donor-grouped classifier is uninformative even with all genes (AR1 F1 0.04), because AR1/AR2 are donor-restricted.
  - **The decisive evidence is cross-modality agreement in the same donors (R1.8).**
- **Panel text.**
  - Panel size: 366 = 266 (10x Human Brain) + 100 custom.
  - Selection criteria: markers by Wilcoxon + BH (adj. p < 0.05, LFC > 1), curated; DEGs from Leo's edgeR LRT (|LFC| > 1, >30% detection).
  - Send the gene list without the annotations (old nomenclature); the list is in `xenium_panel/`. The README's "~300 genes" is wrong.

![Figure R1.6. Per-subtype F1 of a donor-grouped classifier, all genes vs Xenium panel genes (earlier analysis).](../../results/xenium_panel_sufficiency/fig_per_subtype_f1.png)
*Figure R1.6. Per-subtype F1 of a donor-grouped classifier, all genes vs Xenium panel genes (earlier analysis).*

### R1.7 — Xenium annotation methods; spatial figures 🟡
- Methods truncation: text fix ✍️.
- Multipanel spatial figure (6 samples, whole section + ROI; cell class, microglia and astrocyte subtypes, markers): ⬜. Needs the sample and marker choice.

### R1.8 — 0–1 frequency range; donor/batch effects ✅
- **Result.**
  - snRNA vs Xenium frequencies in the same donors (n = 19–20): **AR1 ρ = 0.85, AR2 0.72, A0 0.83, MH_HSP 0.93, MH 0.75** (all FDR < 0.001). Per donor × region (n = 37–39): AR1 0.69, AR2 0.71.
  - Putamen vs caudate of the same donor: UPR 5/5, Reactive 4/6, Other 23/25 concordant.
  - Bootstrap of cells: 99/100 units keep their call with ≥70% confidence.
  - Subsampling: ≥95% call agreement from about 30 astrocytes.
- **Response.** Extreme frequencies are reproduced by an independent technology and by a second region of the same donor, so they are donor biology, not batch. State in the Fig. 2D legend what the error bars represent.

![Figure R1.8a. Subtype fractions in the same donors measured by snRNA-seq and Xenium.](../figures/10_report/F06_snrna_vs_xenium_frequencies.png)
*Figure R1.8a. Subtype fractions in the same donors measured by snRNA-seq and Xenium.*

![Figure R1.8b. Left: putamen vs caudate group of the same donor. Right: astrocyte vs microglia module-score call in the same unit (R1.15).](../figures/10_report/F04_region_and_celltype_concordance.png)
*Figure R1.8b. Left: putamen vs caudate group of the same donor. Right: astrocyte vs microglia module-score call in the same unit (R1.15).*

### R1.9 — Covariate-aware DE ✅ edgeR / ⏳ MAST (`05`)
- **Done.** Four cell types × two regions × three contrasts: PD vs control, UPR vs Other, Reactive vs Other. Three models:
  1. MAST hurdle `~ group + CDR + age + sex + PMI + brain bank` (primary);
  2. the same with a donor × region random effect;
  3. edgeR pseudobulk with the same covariates.
- **Result (edgeR pseudobulk, FDR < 0.05, |log2FC| > 0.25).**

![Figure R1.9a. Number of DEGs per cell type × region × contrast (covariate-aware models).](../figures/10_report/F07_de_counts.png)
*Figure R1.9a. Number of DEGs per cell type × region × contrast (covariate-aware models).*

![Figure R1.9b. UPR-vs-Other against Reactive-vs-Other log2 fold changes (edgeR pseudobulk): the programmes are orthogonal.](../figures/10_report/F08_upr_vs_reactive_logfc.png)
*Figure R1.9b. UPR-vs-Other against Reactive-vs-Other log2 fold changes (edgeR pseudobulk): the programmes are orthogonal.*

| cell type · region | PD vs Ctrl | UPR vs Other | Reactive vs Other |
|---|---|---|---|
| Astrocytes Pu / Cn | 0 / 0 | 41 / 0 | 0 / 0 |
| Microglia Pu / Cn | 0 / 0 | 530 / 580 | 8 / 2,352 |
| Oligodendrocytes Pu / Cn | 0 / 0 | 2,693 / 2,261 | 36 / 44 |
| OPCs Pu / Cn | 16 / 0 | 1,044 / 894 | 332 / 962 |

- **Interpretation.** Once age, sex, PMI and bank are modelled at donor level, PD vs control shows essentially no DE. Programme strata show strong DE in cell types that were not used to define them. This is the quantitative form of the paper's central claim.
- Few astrocyte pseudobulk DEGs: the groups are defined by astrocyte *composition* (AR1/AR2 fractions), and that composition shift is diluted in the astrocyte pseudobulk by the dominant A0 state.
- **MAST.** The fixed model inflates DEG counts (microglia Pu UPR vs Other: 3,302 vs 530 in pseudobulk), as expected from pseudoreplication. The random-effect results are still running (SLURM 41355029); they will be the primary MAST numbers.
- The original Wilcoxon lists overlap with the new results in `05/summary/method_concordance.csv`, available once MAST finishes.

### R1.10 — PD stage, covariates, nigral neuron loss ✅
- No covariate differs between revised groups (all q > 0.6; `04/covariates_by_group.csv`).
- SN pallor (nigral loss proxy): PD vs control q = 0.006.
- **SN pallor, LBD Braak and LB density vs striatal glial states (AR1, AR2, A0, MH_HSP, M1, DAM, MH; PD units):** no association (all q > 0.5; strongest MH_HSP vs SN pallor ρ = 0.29, p = 0.09). → `08/state_vs_nigral_pathology.csv`.
- **Striatal TH IHC (2026-10-20; `35b_th_vs_glia.py`, Response Figure 28):** 16 donors with TH+ area in caudate and putamen (12 sequenced: 8 PD, 4 controls). TH is lower in PD putamen (0.17% vs 1.04%, p = 0.007) and tracks SN depigmentation (ρ = −0.74, p = 0.001), so it is a valid readout of nigrostriatal degeneration in the sequenced region. Region-matched TH is not associated with any of 13 subpopulations or 4 programme scores (PD n = 14, all q > 0.6; all samples adjusted for condition n = 22, all q > 0.3), nor with the donor group (p = 0.59), nor with LB density (ρ = 0.29, p = 0.49; 4 PD donors). → `35_th/`.
- **Response.** Glial programmes are independent of local stage and of nigral loss, consistent with a systemic, donor-level response.

![Figure R1.10. Donor covariates across revised groups (PD units; Kruskal–Wallis).](../figures/10_report/F05_covariates_by_group.png)
*Figure R1.10. Donor covariates across revised groups (PD units; Kruskal–Wallis).*

### R1.11 — Subcluster criteria; benchmarking 🟡
- **Done (Juanma).** Astrocyte silhouette 0.137 (AR1 0.20, AR2 0.19; class level 0.15–0.57). Donor presence: A0 and ARPs 100%, SVZC 83%, WMA 74%, AR1 43%, AR2 52%.
- **Done earlier.** Silhouette for all 26 glial subtypes, with and without the panel/Harmony (`07`).
- **New.** Module scores, which don't use the clustering, recover the states. AUROC: astro UPR m1 → AR1 0.90; micro UPR m9 → MH_HSP 0.93; micro Reactive m5 → M1 0.88; astro Reactive m3 → AR2 0.75 (m22 0.85).
- **Note:** astro module m4, labelled "reactive" in the multiregion notebook, actually marks AR1.
- **To do ⬜:** bootstrap ARI for all subpopulations; reference mapping (HuMiCa, Siletti/Martirosyan notebooks exist).

### R1.12 — Independent datasets ✅ (`06`)
- **Datasets.**
  - Xu 2023 putamen (GSE161045; the only other PD striatum snRNA-seq).
  - The reviewer's PMIDs: Smajić 2022 midbrain (GSE157783), **Kamath 2022 SN (GSE178265; its caudate samples are controls only and include our donor D5 — cite it)**, Zhu 2024 PFC (GSE202210).
  - Wang 2024 SN (GSE184950), Martirosyan 2024 SN, Fullard 2024 5-region atlas.
- **Method.** Same module gene lists and scoring. Cell types from author labels or marker-based Leiden. Unit = donor × region.
- **Result.**

![Figure R1.12a. PD − control difference in unit-mean UPR (left) and Reactive (right) scores across 8 cohorts (○ astrocytes, □ microglia; filled = p<0.05).](../figures/10_report/F09_external_pd_differences.png)
*Figure R1.12a. PD − control difference in unit-mean UPR (left) and Reactive (right) scores across 8 cohorts (○ astrocytes, □ microglia; filled = p<0.05).*

![Figure R1.12b. Microglia: unit-mean UPR vs Reactive score per dataset.](../figures/06_external/upr_vs_reactive_Microglia.png)
*Figure R1.12b. Microglia: unit-mean UPR vs Reactive score per dataset.*

![Figure R1.12c. Astrocytes: unit-mean UPR vs Reactive score per dataset.](../figures/06_external/upr_vs_reactive_Astrocytes.png)
*Figure R1.12c. Astrocytes: unit-mean UPR vs Reactive score per dataset.*

| dataset (region) | PD/Ctrl units (astro) | ΔUPR PD−Ctrl astro / micro | ΔReactive astro / micro | ρ(UPR, Reactive) astro / micro |
|---|---|---|---|---|
| this study (striatum) | 64/36 | +0.030** / +0.037* | +0.059* / +0.068 | +0.29** / −0.01 |
| Xu 2023 (putamen) | 4/4 | +0.067 / +0.124 | −0.023 / −0.074 | −0.07 / −0.29 |
| Fullard 2024 (5 regions) | 334/95 | **+0.112*** / +0.136*** | −0.020 / +0.034 | −0.22*** / −0.14** |
| Kamath 2022 (SN + CN ctrl) | 10/12 | +0.081 / +0.141 | −0.071* / −0.084 | −0.18 / −0.52* |
| Smajić 2022 (midbrain) | 5/6 | +0.060 / +0.057 | −0.008 / +0.001 | −0.14 / +0.29 |
| Wang 2024 (SN) | 17/5 | +0.036 / +0.061 | +0.004 / +0.008 | +0.46* / −0.07 |
| Martirosyan 2024 (SN) | 15/14 | −0.004 / +0.018 | −0.016 / −0.071* | +0.55** / +0.31 |
| Zhu 2024 (PFC) | 6/6 | +0.050 / +0.023 | +0.013 / +0.113 | +0.69* / +0.42 |

(\* p < 0.05, \*\* < 0.01, \*\*\* < 0.001)

- **Interpretation.**
  - **UPR is higher in PD in 15/16 comparisons** (sign test p = 5×10⁻⁴). Significance depends on cohort size.
  - The Reactive score has no consistent PD direction.
  - UPR–Reactive anticorrelation is dataset-dependent: negative in Fullard and Kamath, positive in Wang, Martirosyan, Zhu and our astrocytes. So "mutual exclusivity" is not a reproducible score-level property.
  - In PD units, being high for both programmes is rare everywhere (0–5 observed vs 0–7 expected).

### R1.13 — Exclusivity, power, co-activation ✅ (changes wording)
- **Result.**
  - Group sizes are stable across 11 schemes (UPR 13–16, Reactive 15–24 of ~100 units).
  - Co-occurrence: 0–1 observed vs 2.4–3.5 expected (p = 0.06–0.19).
  - AR1 vs AR2 fraction: ρ = −0.15 (p = 0.14).
  - **Astrocyte UPR and Reactive scores are positively correlated across units** (ρ = 0.31, p = 0.002), i.e. partial co-activation.
  - **DE level: UPR and Reactive signatures are nearly disjoint** (Jaccard ≤ 0.04; shared genes mostly opposite in direction; genome-wide logFC ρ ≈ 0) → `05/summary/upr_vs_reactive_deg_overlap.csv`.
  - PD enrichment: OR 3.9, q = 0.034, with the full sensitivity table.
  - The 100-donor multiregion data (Fullard) is the larger cohort the reviewer asked for (R1.12).
- **Response.** The programmes are distinct transcriptional responses that rarely co-occur in the same donor. We do not claim strict mutual exclusivity, and we acknowledge partial co-activation in line with the reviewer's cross-talk argument.

![Figure R1.13a. Odds ratio of a programme (UPR/Reactive) in PD vs control units, per classification scheme (black), final consensus (green) and sensitivity subsets (grey).](../figures/10_report/F03_pd_enrichment_forest.png)
*Figure R1.13a. Odds ratio of a programme (UPR/Reactive) in PD vs control units, per classification scheme (black), final consensus (green) and sensitivity subsets (grey).*

![Figure R1.13b. Label of every unit (columns) under every scheme (rows).](../figures/03_classification/units_x_schemes_heatmap.png)
*Figure R1.13b. Label of every unit (columns) under every scheme (rows).*

![Figure R1.13c. Group sizes over the AR1 × AR2 threshold grid (red dot = original 10%/10%).](../figures/03_classification/S1_threshold_grid_group_sizes.png)
*Figure R1.13c. Group sizes over the AR1 × AR2 threshold grid (red dot = original 10%/10%).*

### R1.14 — Spatial organisation ✍️ ✅
Answered in the doc (Moran's I; modalities analysed independently).

### R1.15 — Unbiased astrocyte–microglia correspondence 🟡
- **Done (Juanma).** Joint astro + microglia module analysis.
- **New.** Per-unit astro vs microglia calls: **UPR concordant in 12/14 astro-UPR units; Reactive only 4/17.** In pseudobulk, astrocyte-defined UPR units show 530–580 microglial DEGs.
- **Done (2026-10-19):** ranked-list correlation, top-gene overlap, RRHO and GSEA astro ↔ microglia, plus donor-group contrasts (scripts 30a–c; Response Figures 23–24).
- **MOFAcell (2026-10-21, scripts 36a–d):** unsupervised factors recover UPR (AUC 0.98) and Reactive (AUC 0.94) as multicellular programs; UPR shares chaperone genes across cell types (35/100 astro–micro), Reactive shares pathways (TNF/NF-κB, JAK–STAT) but not genes (9/100). Merged Response Figure 18.

### R1.16 — Cell–cell interactions ✍️
Expanded LIANA (scripts 31a–c, Response Figure 25); original AR2–M1 rank filter was inverted and was corrected.

### R1.17, R1.19–R1.21 ✍️
Text and figure formatting only.

### R1.18 — Infection/sepsis, DBS ✅
- Flags: DBS/pallidotomy in 5 donors; infection/sepsis or pneumonia in 5.
- Removing each set keeps PD enrichment (OR 4.3, p = 0.009 in both).

### R1 minor
- Minor 1 ("ND" in Fig. 1E) ✍️.
- Minor 2 (consensus LB criteria): in Table 1 ✅.
- Minor 3 (age in Fig. 1A): data ready ✅.
- Minor 4 (striatal GM vs D1D2-rich region) ✍️.

---

# Reviewer #2

### R2.1 — Genetics ✅
- WGS/NBA data exist only for UK-BB donors (21/56). **0 carriers** of GBA1, LRRK2 G2019S or SNCA point variants, so no association test is possible.
- Other rare variants: PRKN R275W (pathogenic); LRRK2 L119P, TBK1, SETX, DNMT1, C19orf12, MAPT (uncertain).
- State as an underpowered limitation; SNCA copy-number changes were not assessed.

### R2.2 — UPR wording; HSPA5 ✅ analysis / ✍️ text (`09`)
- **Result (mean log-expression).**
  - **HSPA5/BiP is highest in AR1 (1.12)**, then M1 (0.94) and DAM (0.87).
  - **MH_HSP microglia have moderate HSPA5 (0.48) but the highest HSPA1A (2.37)**, i.e. a cytosolic heat-shock signature.
  - ATF6 transcripts are high in all microglia (1.6–1.8). XBP1 is highest in M1 (0.66).
- **Response.**
  - Add HSPA5 to the panel.
  - Call the programme "UPR/proteostatic-stress-associated".
  - Describe MH_HSP as heat-shock-responsive.
  - Add the caveat that transcript levels do not measure branch activation (post-translational; sXBP1 not resolvable).

![Figure R2.2a. UPR-branch, HSPA5 and heat-shock transcripts per glial subpopulation (z-score across subtypes).](../figures/10_report/F13_upr_branch_heatmap.png)
*Figure R2.2a. UPR-branch, HSPA5 and heat-shock transcripts per glial subpopulation (z-score across subtypes).*

![Figure R2.2b. Microglia dot plot (scaled per gene).](../figures/09_upr_branch/dotplot_Microglia_subpopulations.png)
*Figure R2.2b. Microglia dot plot (scaled per gene).*

![Figure R2.2c. Astrocyte dot plot (scaled per gene).](../figures/09_upr_branch/dotplot_Astrocytes_subpopulations.png)
*Figure R2.2c. Astrocyte dot plot (scaled per gene).*

### R2.3 — Neuronal context ⬜ (deferred)
Gabriel's neuron DEA by donor group exists in Drive (`Neurons/patient_strat_neurons_dea.pdf`). GloScope in spatial includes neurons.

### R2.4a — Anticorrelation after technical regression ✅
- **Fullard**, regressing n_counts, n_genes, PMI, RIN, bank and region:
  - **microglia ρ = −0.26 (p < 0.001), survives;**
  - **astrocytes ρ = −0.02 (p = 0.62), disappears.**
- **Our striatum:** astrocyte scores are positively correlated (+0.29), microglia uncorrelated.
- **Response.** The microglial UPR–Reactive anticorrelation is robust to technical covariates. The astrocytic one is not, which is consistent with R1.13.

### R2.4b — "Brain-wide" claim ✅ (instead of new Xenium)
- **Fullard, cross-region consistency of donor scores (median Spearman over region pairs):**
  - astro UPR 0.80;
  - micro UPR 0.81;
  - micro Reactive 0.87;
  - astro Reactive 0.56.
- **Random-gene-set null (50 matched sets):** astro UPR 0.74 vs null 0.39 (p = 0.02); micro UPR 0.77 vs 0.44 (p = 0.02); micro Reactive 0.84 vs 0.39 (p = 0.02); **astro Reactive 0.52 vs 0.41 (p = 0.20, not above null).**
- **Response.** "Brain-wide" is supported for the UPR programme in both cell types and for the microglial reactive programme. The astrocytic reactive component is not distinguishable from donor-level technical consistency. Also cite the putamen–caudate concordance.
- ⚠️ **Superseded by Deep dive E:** the astrocytic Reactive result above used module m3, of which only 27% of genes are measured in Fullard. With m22 and pseudobulk scores, all four programmes beat the random null (astro Reactive 0.68 vs 0.38). What is *not* brain-wide is the **PD association** of Reactive, not the programme itself.

![Figure R2.4. Left: cross-region donor consistency of each module vs 50 random gene sets. Right: consistency per region pair (DMNX, GPi, M1, PFC, V1).](../figures/10_report/F10_fullard_consistency_null.png)
*Figure R2.4. Left: cross-region donor consistency of each module vs 50 random gene sets. Right: consistency per region pair (DMNX, GPi, M1, PFC, V1).*

### R2 minor
- **Minor 1 (DAM):** DAM proportion is **higher in the UPR group** (median 0.24 vs 0.15 in Other; p = 0.035) and not in Reactive (p = 0.61). M1 marks Reactive, MH_HSP marks UPR (both p < 1e-4). → `08/state_proportion_by_donor_group.csv`.
- **Minor 2 (SVZCs):** no PD vs control difference (putamen p = 0.83, caudate p = 0.93). Caudate-restricted (median 12–17% of astrocytes vs ~1% in putamen). Lower in Reactive units (p = 0.002).
- **Minor 4 (sex):** UPR units in PD 8 M / 1 F (p = 0.42). In the astro-score schemes all UPR units are male (S5 p = 0.026, S5b p = 0.013). Write "male-biased", with the uncertainty.
- **Minor 5:** standardise on "UPR-high" ✍️.

![Figure R2-minor. Glial state fractions by revised group (DAM, SVZCs, etc.).](../figures/10_report/F12_states_by_group.png)
*Figure R2-minor. Glial state fractions by revised group (DAM, SVZCs, etc.).*

---

# Reviewer #3

### R3 — Formal tests for group imbalance ✅
- Group × condition χ² p = 0.014.
- Programme vs Other OR 3.9, p = 0.011, BH q = 0.034 (across the 11 scheme-specific tests).
- Full table in `03/claims_by_scheme.csv` and `04/sensitivity_claims.csv`.

### R3 — Multiple testing in composition ✅ (changes the text) (`08`)
- Redone as CLR + Mann–Whitney per region, all 56 tests.
- **No test survives BH across all tests** (minimum q = 0.13).
- With BH within population × region:
  - AR1 increased in PD putamen (q = 0.029);
  - MH decreased in PD (putamen q = 0.037, caudate q = 0.048);
  - PDAOPCs increased in PD putamen (q = 0.039);
  - endothelial cells increased in caudate (q = 0.041).
- **Response.** Report the correction family explicitly. Frame the composition shifts as heterogeneous across donors, which is the motivation for stratification.
- The original CLR notebook (email of 2026-01-28) should still be saved to the repo for provenance.

![Figure R3. Composition PD vs control (CLR + Mann–Whitney); dashed line = BH threshold across all tests (none reached).](../figures/10_report/F11_composition_volcano.png)
*Figure R3. Composition PD vs control (CLR + Mann–Whitney); dashed line = BH threshold across all tests (none reached).*

### R3 — Clinical meaning 🟡
- No association with disease duration (p = 0.26), age at onset (0.14), LBD Braak (0.72) or SN pallor (0.13).
- Motor and cognitive scores are unavailable for most donors; state this as a limitation.

### R3 minors
- **Lymphocytes:** lymphocyte fraction of glial nuclei is higher in PD (median 0.28% vs 0.14%; both regions p = 0.005; putamen 0.037; caudate 0.09). Fix the wording on p.9.
- IHC subset: 14 donors with quantitative LB counts (8 PD, 6 control).
- Speculative statements, KEGG wording, typos ✍️.
- **P22 (age/sex/PMI/bank as covariates):** done in all new DE (R1.9).

---

# Deep dives (requested 2026-10-13)

## A. Do covariates explain the groups? (R1.2–1.4, R1.10, R1.18, R3) ✅ — `analysis/06_donor_stratification/12_covariates_explain_groups.py`
![Figure D1](../figures/10_report/F14_covariates_do_not_explain_groups.png)
*Figure D1. Left: donor-grouped cross-validated AUC of covariate-only models vs permutation null. Middle: partial R² of each covariate on the programme readouts (* p<0.05). Right: covariate-adjusted odds ratio of a programme in PD (GEE, donor clusters).*

Five complementary analyses on the 96 classified donor × region units:
1. **Univariate.** 22 demographic, pathology, clinical-event and technical covariates vs group (all units and PD-only), BH-corrected. **None significant** (all q ≥ 0.06).
   - Nominally, UPR units have slightly more complex nuclei: astro median genes 4,223 vs 3,770 in Other (p = 0.04); microglia 2,872 vs 2,455 (p = 0.02).
2. **Prediction.** Can covariates alone predict group membership? Penalised logistic regression, donor-grouped 5-fold CV ×20, 200 permutations.
   - **Demographic, pathology, technical and all-covariate models: AUC 0.31–0.53, all at the null (p ≥ 0.29).**
   - Only PD status predicts group: Reactive AUC 0.65 (p = 0.01); programme vs Other 0.60 (p = 0.02).
3. **Variance partition** (OLS, drop-one partial R²; plus a mixed model with a donor random intercept).
   - The group-defining AR1/AR2 fractions are not explained by covariates: total R² 0.09/0.13 (n.s.); largest single term sex 5% on AR2 (p = 0.04).
   - **Caveat:** the astrocyte *Reactive module score* carries a brain-bank effect (16%, p = 0.0005), and the microglia Reactive score a sex effect (11%, p = 0.002). Subtype fractions are the robust readout; module scores for Reactive are noisier.
4. **Covariate-adjusted PD enrichment** (GEE logistic, donor clusters):
   - programme in PD: OR 4.2 unadjusted → **5.2 adjusted for age, sex, PMI, bank and region (p = 0.018)** → 6.9 with nuclei QC (p = 0.008);
   - Reactive OR 17 (p = 0.02); UPR alone not PD-enriched (OR 1.8, p = 0.48).
5. **Technical QC:** numbers of astrocytes, microglia and total glia per unit don't differ between groups (p > 0.3).

**Response.** Neither demographic, co-pathology, clinical-event nor technical covariates explain or predict the groups, and the PD association strengthens after adjustment. The PD enrichment is carried mainly by the Reactive group.

## B. Why is there no PD-vs-control DE? (R1.9; MAST question) ✅ — `scripts/13a/13b/13c`
![Figure D2](../figures/10_report/F15_pd_vs_control_dilution.png)
*Figure D2. Left: pseudobulk DEGs for PD vs control and for restricted contrasts (n = PD units). Right: fate of the original Wilcoxon PD DEGs in covariate-aware pseudobulk.*

- **Clarification:** the zero came from edgeR pseudobulk. MAST without a donor effect (100 cells per unit) finds 600–1,077 PD-vs-control DEGs in astrocytes and microglia.
- **MAST with a donor×region random effect (microglia caudate; other sets ⏳):** 57 DEGs, against 1,077 without the random effect.
  - All 57 are in the cell-level set; all go the same direction in pseudobulk, and 56 are nominally significant there.
  - **46/57 are FDR-significant in PD-Reactive vs control, and 0 in PD-UPR vs control.**
  - They include NFKB1, CD14, BST2, GPR65, SLC1A5, SLC38A2, SARS, LARS, PDIA3 and PDIA6, matching the manuscript's M1 description.
  - → Once donor variability is modelled, the surviving PD-vs-control signal is the Reactive minority programme. `results/13_pd_vs_control/mast_fast/`.
- **Covariates are not absorbing the signal.** PD vs control without covariates also gives ~0 DEGs everywhere, except putamen OPCs (244 → 16 with covariates).
- **Dilution.**
  - PD units without a programme ("Other") are indistinguishable from controls: 0 DEGs in all 8 cell type × region sets, π₀ ≈ 1.
  - Restricting PD to programme units recovers strong DE: PD-Reactive vs control 1,930 (microglia caudate), 637 (microglia putamen), 148/64 (OPCs); PD-UPR vs control 78/104 (microglia), 186 (oligodendrocytes caudate), with only 4–5 PD units.
- **Original Wilcoxon PD DEGs:**
  - 82–100% keep their direction in pseudobulk (99–100% in microglia), and about half of the microglial ones reach nominal p < 0.05, but 0 survive FDR;
  - their PD-vs-control effect is 20–40% of the effect in programme units (median attenuation 0.18–0.46);
  - most are recovered at FDR < 0.05 in PD-Reactive vs control (e.g. 161/278 microglial up-genes in caudate).
- **Donor-level biological CV is high (0.33–0.46),** so donor-level tests need large effects, while cell-level tests (Wilcoxon, MAST without random effect) call thousands of genes through pseudoreplication.

**Response.** The case–control signal is real (same genes, same direction) but carried by about one-third of PD donors. Treating PD as homogeneous dilutes it below donor-level significance. This is the central argument of the paper, now demonstrated.

## C. Is projecting scores into Fullard justified? (R2.4; projection concern) ✅ — `analysis/13_multiregion_and_external_cohorts/14_fullard_projection_robustness.py`
![Figure D3](../figures/10_report/F16_fullard_projection_robustness.png)
*Figure D3. a, module coherence in Fullard pseudobulks vs expression-matched random sets. b, per-gene PD-vs-control t-statistics (no score). c, label transfer from our annotated subtypes (donor-level fractions). d, cross-region consistency of donor fractions vs a shuffled-donor null.*

**How the original projection was done** (`3_match_modules_to_multiregion_pd.ipynb`):
1. Striatal Hotspot module gene lists were scored per cell with `sc.tl.score_genes` (mean expression of module genes minus expression-matched control genes).
2. Cells were called positive with a GMM threshold.
3. Donor × region fractions of positive cells were analysed.

This assumes the module genes still co-vary in the new atlas; that assumption was **not tested before**. Three checks now:
1. **Coherence (tests the assumption).** In Fullard donor × region pseudobulks, module genes co-vary far above random:
   - mean pairwise ρ: astro UPR 0.21, astro Reactive 0.34, micro UPR 0.23, micro Reactive 0.25, vs ≤ 0.05 for random sets (p = 0.005);
   - 95–100% of module genes correlate positively with the rest of their module;
   - UPR and Reactive form separate blocks (cross-block ρ: astro −0.003, micro −0.07).
2. **Per gene, no score.** Donor-clustered PD-vs-control t per gene:
   - **89% (astro) and 90% (micro) of UPR genes are higher in PD; about 60% have t > 2** (rank test vs background p < 1e-10);
   - Reactive genes are not shifted (45–53% positive).
3. **Label transfer, no gene-set assumption.** A classifier trained on our annotated subtypes predicts Fullard cells.
   - **AR1-like astrocytes are higher in PD** (donor-level q = 0.003); AR2-like are not (q = 0.33).
   - **MH_HSP-like microglia are higher in PD** (q = 0.024); M1-like are not (q = 0.28).
   - Programme-rich units: UPR 83 PD / 10 control (astro), 115 / 8 (micro).
   - AR1 vs AR2 and MH_HSP vs M1 fractions are anti-correlated (ρ = −0.19, p = 6e-5; −0.15, p = 0.005). Co-occurrence is 5 vs 7.6 and 12 vs 14.4 expected (n.s.).
   - **Cross-region donor consistency vs shuffled null (≈ 0):** AR1 0.58, AR2 0.25, MH_HSP 0.73, M1 0.76 (all p = 0.005).
   - Caveat: in held-out reference cells the classifier gets microglial states 71–76% right, astrocyte states only 33–51%. Astrocyte transfer is noisy, but the AR1 result agrees with the score and per-gene analyses.

**Response.** The projection assumption holds (the modules are coherent in Fullard), and the key conclusions (UPR up in PD and consistent across regions within a donor; programmes non-overlapping) are reproduced by two projection-free methods. The astrocytic Reactive programme is the weakest component throughout.

## D. Module consistency before projection, and why Reactive is weaker externally ✅ — `analysis/13_multiregion_and_external_cohorts/16_module_consistency_and_reactive.py`
**Which modules were used:** always the **cell-type-specific** ones. Astrocytes were scored with astrocytic modules (UPR m1, Reactive m3) and microglia with microglial modules (UPR m9, Reactive m5), in our data, every external dataset and Fullard. Alternatives were tested here: astro m22 (best AR2 marker, AUROC 0.85), astro m4, microglia m8/m15.

![Figure D4a](../figures/10_report/F17_module_consistency_Astrocytes.png)
*Figure D4a. Astrocytes: gene–gene correlation (metacells of 20 cells within donor×region) of the UPR and Reactive module genes in every dataset, genes ordered as in our striatum; grey = gene not measured. Text: mean within-module ρ, z vs 100 expression-matched random sets, cross-block ρ, % genes measured.*

![Figure D4b](../figures/10_report/F17_module_consistency_Microglia.png)
*Figure D4b. Same for microglia.*

**Consistency, checked before projecting.** In all 8 datasets and both cell types, every module is far more coherent than expression-matched random gene sets (z = 4–330), and the UPR–Reactive cross-block correlation stays near 0 (−0.07 to 0.08). The block structure seen in our striatum is preserved, so the modules are transferable units. Coherence is highest in our data, as expected for the discovery set, and lower in datasets with fewer cells or older chemistry (Martirosyan, Zhu).

![Figure D5](../figures/10_report/F18_reactive_deep_dive.png)
*Figure D5. Left: % of module genes measured per dataset. Middle: fraction of PD units above the control 90th percentile (expected 10%; * binomial p<0.05). Right: Fullard PD − control per region.*

**Why the Reactive programme is weaker outside our cohort:**
1. **Gene coverage (astrocytes).** The astrocyte Reactive module m3 is poorly measured in several datasets: Fullard 27%, Wang 38%, Kamath 47% of genes (vs 70–98% for UPR). The well-covered m22 (81–92%) restores the signal.
   - Significant PD upper-tail enrichment in 4/8 cohorts: ours 52%, **Fullard 19% (also a mean shift, p = 0.03)**, Wang 71%, Smajić 60%; Kamath, Xu, Martirosyan and Zhu are n.s.
   - → For astrocytes, use m22 (or AR2 label transfer) rather than m3 in external data.
2. **Minority signal.** Reactive affects a subset of PD donors, so mean differences are diluted. Upper-tail tests are more sensitive than the means that were shown before (F09).
3. **Microglia (your hypothesis).** The microglial Reactive module is well covered everywhere (86–96%) and coherent (z 22–86). Its PD enrichment is real but not general: significant in our striatum (m5/m8) and Zhu PFC (m5/m15), Fullard only with m15 (19%), and absent in the SN/midbrain datasets.
   - Per region in Fullard, microglial Reactive is about 0 in DMNX, M1 cortex and PFC, negative in GPi and modestly positive in V1.
   - **By contrast, UPR is raised in PD in every Fullard region for both cell types.**
   - So the data support "the UPR programme is conserved across regions and cell types"; the microglial reactive programme is context-dependent and not more conserved than the astrocytic one.

**Response.** The modules were checked for consistency before projection, and they are coherent, cell-type-specific units in all 8 datasets. The UPR programme generalises robustly. The reactive programme generalises partially: the astrocytic component appears in 4/8 cohorts once gene coverage is accounted for, and the microglial component appears in the striatum and cortex but not the SN.

## E. Which part of the effect reproduces? (property-by-property) ✅ — `analysis/13_multiregion_and_external_cohorts/16b_random_geneset_nulls.py`, `17_reproducibility_scorecard.py`
"The effect" is split into properties, each computed identically in every dataset from donor×region pseudobulk module scores (cell-type-specific modules; astrocytic Reactive = m22, because m3 is poorly measured externally). Correlation-type properties are judged against **100 expression-matched random gene sets**: random gene sets alone correlate 0.2–0.85 across samples through donor-level quality, so raw correlations are not evidence.

![Figure D6](../figures/10_report/F19_reproducibility_scorecard.png)
*Figure D6. Reproducibility scorecard. Rows: coherence; astro~micro co-variation (ρ − random-set null); UPR vs Reactive separation (ρ − null, negative = separated); PD upper tail; PD mean shift. * p<0.05.*

![Figure D7](../figures/10_report/F20_multicellular_coupling.png)
*Figure D7. Astrocyte vs microglia programme score in the same donor×region unit, per dataset (top Reactive, bottom UPR).*

![Figure D8](../figures/10_report/F21_fullard_regions_pd_and_donor_consistency.png)
*Figure D8. Fullard 5-region atlas. Top: PD vs control per region for each programme (* MWU p<0.05). Bottom: each donor's score across the 5 regions.*

![Figure D9](../figures/10_report/F22_fullard_region_consistency_vs_random.png)
*Figure D9. Within-donor consistency across the 5 regions vs random gene sets.*

| property | UPR | Reactive |
|---|---|---|
| Genes co-vary (module is a real unit) | ✅ 8/8 datasets, both cell types | ✅ 8/8, both cell types |
| Separate from the other programme (vs null) | ✅ astro 6/8, micro 7/8 (no exception goes the other way) | (same test) |
| Astro ~ micro co-vary in the same unit (vs null) | 🟡 3/8 (Fullard, Smajić, Zhu); **not in our striatum at score level** | ✅ 5/8 (ours, Fullard, Xu, Kamath, Smajić; Zhu p = 0.06) |
| Same donor consistent across 5 regions (Fullard, vs null) | ✅ astro 0.72, micro 0.79 (null ≈ 0.41–0.46) | ✅ astro 0.68, micro 0.84 (null ≈ 0.38–0.46) |
| **PD enrichment** (upper tail / mean) | ✅ **micro 8/8 tail-positive (6 significant)**; astro 5/8 | ❌/🟡 **astro 4/8 (ours, Fullard, Smajić, Wang); micro 2/8 (ours, Zhu)**; in Fullard **no region** shows a Reactive PD shift |

**What is reproduced and what is not.**
- **Reproduced for both programmes:**
  - Each exists as a coherent, separate transcriptional programme in every dataset.
  - Each is a stable donor-level trait, consistent across the 5 Fullard regions well above random gene sets (D8 bottom, D9).
  - Reactive is co-regulated between astrocytes and microglia of the same sample in most datasets (D7).
- **Not reproduced: the PD association of the Reactive programme.**
  - The UPR programme is more frequent in PD almost everywhere and in every Fullard region (D8 top).
  - The Reactive programme is just as present and as donor-consistent in Fullard, but **equally frequent in controls**: no region shows a PD shift.
  - In the substantia nigra/midbrain datasets, microglial Reactive is not PD-enriched at all; astrocytic Reactive is PD-enriched in Smajić and Wang only.
- **Earlier statements corrected:**
  1. "Astrocytic Reactive is not brain-wide" was an artefact of the m3 module (27% of its genes are measured in Fullard). With m22 it is as donor-consistent as UPR.
  2. The positive raw astrocyte UPR–Reactive correlation is global sample-level co-variation. Against random gene sets the two programmes are clearly separated.

**Possible reasons the Reactive PD association is striatum-specific:**
1. A region-specific inflammatory response to striatal dopaminergic denervation (our cohort, putamen-dominant), which nigral and cortical datasets would not capture.
2. Disease stage: Fullard is weighted to Braak 3–6 cases with the striatum not sampled; its GPi is the closest region and shows no Reactive PD shift.
3. Sample sizes: n = 4–15 PD donors in most external cohorts cannot detect a programme carried by about 25% of PD donors.

**Implication for the paper.** Present UPR as the reproducible, brain-wide, PD-associated programme. Present Reactive as a reproducible multicellular donor state whose PD association is so far specific to the striatum.

## F. Metadata v2 and the Braak columns (2026-10-14) ✅ — `analysis/11_neuropathology_and_clinical/19_braak_columns.py`, `19b_xenium_sources_of_variation_v2.py`, notebook `19`
**What changed.** The metadata sheet was replaced by `Human_Samples_Combined_Metadata_v2.xlsx` (provenance in `Metadata_consolidation_methods.pdf`); the previous sheet is archived in `_deprecated_metadata/`. Within the 56-donor cohort only two cells differ: LBD Braak of D10 (1 → blank) and F2 (2 → blank). The legacy single-value `Braak Stage` column is deprecated and is now dropped by `common.load_metadata()`; analyses use **LBD Braak** (Lewy) and **NFT Braak** (tau).

**What the legacy column encoded (cohort donors).** Harvard: equal to NFT Braak in 20/22 donors, to LBD Braak in 4/22. UK-BB: equal to LBD Braak in 9/9. So any analysis that used `Braak Stage` as a Lewy-body stage measured tau stage for the Harvard donors.

**Revision analyses.** None of the revision scripts used the legacy column. Re-run with v2 (job 41426757): 01, 03, 04, 08, 12, report figures. DE inputs (age, sex, PMI, bank) are identical, so DE/MAST were not re-run. Changed numbers: incidental-LB controls 2 → 1 (OR 3.6, p = 0.019 without it); LBD Braak coverage 42 → 40 donors; LBD Braak vs group p = 0.72; all other results unchanged.

![Figure F1](../figures/19_braak/F23_braak_columns_v2.png)
*Figure F1. a, legacy Braak Stage vs NFT and LBD Braak. b, PD donors per stage. c, revised donor groups across LBD Braak stages (PD samples). d–f, glial composition (CLR, z across stages) by LBD Braak, NFT Braak and the deprecated column; * BH q < 0.05 (Spearman, both regions).*

**snRNA composition across stages (redo of the manuscript Braak LB staging analysis, Fig. 1D/5A).** Tested with one value per donor (regions averaged; 38–40 donors), no subpopulation changes significantly with LBD Braak after BH correction (all q ≥ 0.25). The strongest trends point the expected way: homeostatic microglia (MH, ρ = −0.41, p = 0.012), A0 astrocytes (ρ = −0.38, p = 0.019) and MOL-F (ρ = −0.33) decrease, and PDAO-1/PDAO-2 (ρ = +0.33/+0.32) increase. Per region, the lowest q values are 0.14 (putamen) and 0.18 (caudate). NFT Braak and the deprecated column give no FDR hits either (lowest q 0.29 and 0.11). *Corrected 2026-10-30: the first version of this analysis pooled the caudate and putamen samples as separate units, counting most donors twice, and reported MH q = 0.007, PDAO-1/2 q = 0.01–0.02 and A0 q = 0.02.* **The manuscript Fig. 1D/5A and their text must be regenerated with LBD Braak** (the original snRNA code for these panels is not in the repository, so it cannot be confirmed which column it used). The donor groups do not differ in LBD Braak (p = 0.72) or NFT Braak (p = 0.26).

![Figure F2](../figures/19_braak/F24_xenium_sources_of_variation_v2.png)
*Figure F2. Xenium GloScope sample representation. a, kNN prediction score of each covariate with v2 metadata (legacy Braak Stage removed, LBD Braak as the relevant stage). b, spatial donor groups vs LBD and NFT Braak (one point per donor).*

**Xenium sources of variation (redo of `5_0_sample_rep_patpy.ipynb`, cells 25–31).** The sample metadata inside `adata_srep.h5ad` came from an older sheet (LBD Braak present for 32/40 samples, NFT 28/40, Thal 22/40); with v2 it is 36, 34 and 34/40. Ranking is unchanged at the top (median counts, sex, age, PMI); LBD Braak scores 0.09 and NFT Braak 0, i.e. the sample representation does not organise by Braak stage. Spatial donor groups vs LBD Braak p = 0.25, NFT p = 0.62 (18 and 17 donors). The supplementary "sources of variation" panel should be replaced by F2a.

## G. Amyloid (Thal phase) and the programmes (2026-10-14) 🟡 — `analysis/11_neuropathology_and_clinical/20_amyloid_thal.py`, `20b_amyloid_edger.R`, `20c_amyloid_summary.py`
**Observation (user).** UPR-high samples have Thal phase 0, except one donor.

**The exception, E8** (UK-BB, 82 y, male, PMI 40 h, duration 9 y): PD with **high Alzheimer's disease neuropathologic change** (NIA-AA A3 B3 C3; Thal 5, NFT Braak 6, CERAD frequent; LB Braak 3, brainstem-predominant), clinically Parkinson's disease dementia, death from end-stage PD. Only its caudate is UPR-high (AR1 45%); its putamen has no AR1, and the astrocyte module-score schemes call both regions Other (consensus agreement 0.71). It is therefore a mixed PD/AD case with a region-restricted, less robust UPR call.

**Donor level** (Thal recorded for 37/56 donors: all Harvard, 7/21 UK-BB, no NIH; 3 of 8 UPR-high donors lack Thal).
- Thal 0: UPR-high 4/5 donors, Homeostatic 14/23, **Reactive 2/9**.
- UPR vs rest: Fisher p = 0.35 (all donors), 0.33 (PD); without E8 p = 0.11 / 0.22. Not significant with 5 informative UPR donors.
- Reactive vs rest: Reactive donors are mostly amyloid-positive (7/9), Fisher p = 0.052 (all donors), 0.049 without E8; Thal across the three groups, Kruskal–Wallis p = 0.049 without E8.
- Continuous (PD donors, without E8): AR2 fraction rises with Thal (ρ = 0.42, p = 0.03) and M1 fraction too (ρ = 0.46, p = 0.02; OLS with age and bank p = 0.003); AR1 and MH_HSP do not decrease significantly (ρ = −0.17 and −0.23). None survive BH across the 11 readouts (q ≥ 0.17).

![Figure G1](../figures/20_amyloid/F25_thal_by_group.png)
*Figure G1. a, Thal phase per donor by donor group. b, fraction of donors with Thal 0. c–e, AR1, AR2 and M1 fractions vs Thal in PD donors.*

**Expression, amyloid-positive (Thal ≥ 1) vs amyloid-negative PD donors** (edgeR pseudobulk, age, sex, PMI; 22–26 samples per cell type × region; no gene reaches FDR < 0.05). Gene-set tests with `camera` (accounts for inter-gene correlation):
- UPR modules are **lower** in amyloid-positive donors: astrocytic m1 in caudate (FDR < 0.001) and putamen (0.011), microglial m9 in putamen (< 0.001); same without E8.
- Reactive modules are **higher**: microglial m5 in both regions (FDR < 0.001), astrocytic m22 in putamen (0.001); same without E8.
- **After adjusting for donor group** (UPR-high, Reactive indicators), the UPR decrease largely disappears (and the microglial m9 direction reverses), whereas the **microglial Reactive increase remains** (FDR < 0.001 both regions).

![Figure G2](../figures/20_amyloid/F26_amyloid_expression.png)
*Figure G2. camera gene-set tests, Thal ≥ 1 vs Thal 0 in PD donors: a, all; b, without E8; c, adjusted for donor group. Colour = signed −log10 FDR (red higher in amyloid-positive); * FDR < 0.05.*


**Genome-wide DE, regions pooled (step 22; `analysis/11_neuropathology_and_clinical/22_amyloid_de_limma.R`, `22b_amyloid_de_plots.py`).** limma-voom, donor blocking, all donors with a Thal phase (17 amyloid-positive vs 18–20 amyloid-free), covariates condition, region, age, sex, PMI. No gene at FDR < 0.05; 8 microglial genes at FDR < 0.1. Top genes: **microglia** S100A8, S100A9, THBD, PLA2G2C, EMP2, ST14 up, CYSLTR1 down; **OPCs** CDKN1A, SOCS3, SERPINA3, APOL4, LGALS3 up; **astrocytes** EFEMP2, RAB34, MSMO1, DHCR7 (cholesterol synthesis) up. Ranked-list enrichment (Hallmark + modules): TNF-α/NF-κB, inflammatory response, IL-6/JAK/STAT3, hypoxia, mTORC1, cholesterol homeostasis and the Reactive modules **up** in amyloid-positive donors in astrocytes, microglia and OPCs; the UPR program modules **down** in astrocytes (NES −2.7). Note: the generic Hallmark "unfolded protein response" (ER-stress) set goes up, unlike our UPR program modules, which are dominated by heat-shock/proteostasis genes.

![Figure G3](../figures/20_amyloid/F28_amyloid_volcano.png)
*Figure G3. Volcano plots, amyloid-positive vs amyloid-free donors per cell type.*

![Figure G4](../figures/20_amyloid/F29_amyloid_gsea.png)
*Figure G4. Ranked-list enrichment (NES; * FDR < 0.05).*

**Are the amyloid-associated genes the Reactive-program genes? (step 23; `analysis/11_neuropathology_and_clinical/23_amyloid_vs_reactive_genes.py`)**
- **Microglia: largely the same program.** Of 247 genes higher in amyloid-positive donors (p < 0.01), 136 (55%) are Reactive-vs-Homeostatic program DEGs (25 expected by chance; p = 1e-71), 48 are among the top 200 M1 markers (4 expected) and 26 are in module m5 (2 expected). Genome-wide, the amyloid t-statistic correlates with the Reactive-program fold change (ρ = 0.66) and not with the UPR program (ρ = −0.11). The m5 leading edge (87/111 genes) includes PIM1, SOCS3, BCL6, IL1RAP, BCL2A1, IL1B, NFKBIZ, OSM; S100A8/S100A9 and THBD are Reactive-program DEGs but not module members.
- **Astrocytes: same direction, different top genes.** The Reactive modules shift as a whole (m22: 25/37 genes in the leading edge, e.g. IRF1, IRF7, NFIL3, ARID5A; genome-wide ρ = 0.40 with the Reactive program and −0.31 with the UPR program), but the strongest amyloid genes (EFEMP2, RAB34, GSTM1, cholesterol-synthesis MSMO1, DHCR7) are not module genes or AR2 markers (1–3 of 47 overlap). Astrocytic Reactive-program DEGs could not be compared (none at FDR < 0.05 in pseudobulk).

![Figure G5](../figures/20_amyloid/F30_amyloid_vs_reactive_genes.png)
*Figure G5. a, b, amyloid t-statistic vs Reactive-vs-Homeostatic fold change per gene (magenta: Reactive module genes). c, overlap of amyloid-up genes with Reactive definitions; tick = expected by chance.*

**Interpretation.** The UPR-high program occurs almost only in amyloid-free donors, but with 5 informative donors this is not statistically established, and the lower UPR expression in amyloid-positive donors is explained by group composition. The clearer link is the opposite one: amyloid co-pathology accompanies the Reactive/inflammatory program, and microglial Reactive genes are higher in amyloid-positive PD donors even within groups. This fits the reviewer's point that amyloid induces inflammatory glial responses (R1.3) and suggests the two programmes may partly reflect co-pathology context: a proteostatic (UPR/heat-shock) response in amyloid-free PD and an inflammatory response where amyloid is present. **Caveats:** Thal is missing for 19 donors and is recorded almost only for Harvard donors (bank and availability coincide, so bank cannot be adjusted for); small n; E8 is a mixed PD/AD case.

## H. Could caudate UPR calls come from ventricle-adjacent tissue? (2026-10-14) ✅ — `analysis/12_vascular_immune_and_ventricle/21_ventricle_niche.py`
**Question (user).** E8 is UPR-high only in the caudate. The caudate borders the lateral ventricle (LV), a niche with a distinct composition in Xenium. snRNA-seq has no spatial filter, so ventricle-adjacent tissue in a dissection could inflate stress-state fractions or produce mixed UPR/Reactive signals.

**snRNA-seq.**
- E8 caudate contains little ventricle tissue: ependymal nuclei 0.24% of nuclei (35th percentile of caudate samples; median 1.1%) and SVZCs 0.4% of astrocytes (13th percentile; median 14%).
- Across caudate samples, ventricle content does not track AR1 (ependymal ρ = 0.10, SVZC ρ = 0.16, both n.s.).
- SVZC content does track **MH_HSP** (ρ = 0.36, p = 0.01) and is lower in Reactive samples; it is negatively related to AR2 (ρ = −0.52) and M1 (ρ = −0.30).

**Xenium (lateral-ventricle domain vs grey matter of the same section).**
- AR1 is **lower** in the LV domain (median 0.7% vs 4.0% of astrocytes, q < 0.001); AR2 does not differ (q = 0.18).
- The LV domain is dominated by SVZCs (53% vs 0.6%) and is strongly enriched for **MH-HSP microglia** (69% vs 3%, q < 0.001); DAM and MH are lower.
- No section has both AR1 and AR2 above 10% in either domain; the LV domain never reaches the AR1 > 10% threshold.
- Recomputing each section's AR1/AR2 fractions from all domains instead of grey matter only changes the 10% call in 3/48 sections, all within 0.2 percentage points of the threshold (A2C, B10C, D3C).

![Figure H1](../figures/21_ventricle/F27_ventricle_niche.png)
*Figure H1. a–c, snRNA-seq caudate samples: AR1 vs ependymal and SVZC content, and MH_HSP vs SVZC content. d, Xenium: state fractions in the LV domain vs grey matter of the same section. e, Xenium: AR1 fraction from grey matter only vs all domains.*

**Interpretation.** The ventricle niche cannot explain astrocytic UPR (AR1) calls: AR1 is depleted at the ventricle, E8's caudate contains little ventricle tissue, and putamen (no ventricle) and caudate calls agree in UPR-high donors (5/5). The niche does contribute **MH-HSP microglia**, so microglia-based UPR calls (scheme S5c) and caudate MH_HSP fractions can be inflated by ventricle-adjacent tissue; this supports defining the groups from astrocytes and treating caudate MH_HSP with caution.

---

## Pending / next
- ⏳ MAST random-effect results (R1.9). The notebook `05_de_mast_pseudobulk` will be executed when the array finishes.
- ⬜ Spatial multipanel figure (R1.7).
- ⬜ Bootstrap ARI and reference mapping for all subpopulations (R1.11).
- ✅ GSEA/RRHO astro ↔ microglia (R1.15).
- ⬜ Neurons (R2.3, deferred).
- Code to recover from Juanma: snRNA preprocessing/Harmony/subclustering, CLR notebook, MAST/R² code.
