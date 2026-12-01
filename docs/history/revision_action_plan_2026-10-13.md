# PD striatum: revision action plan

Sources: "Revision_NN_Comments" Google Doc (reviewer text, team notes, 50 comment threads, genetics tab), `Human_Samples_Combined_Metadata_complete.xlsx`, and the existing code in `sc_exploration/`, `st_exploration/` and `ngs_exploration/`.
Date: 2026-10-13

---

## 0. First-pass check of the new metadata (56-donor cohort)

The checks below are already done with the new spreadsheet. They change several answers in the draft response.

| Check | Result | Consequence |
|---|---|---|
| Donor groups in the sheet | Other 34, Reactive 11, UPR 9. C9 and D7 have no group. | Explained, see §0b. The 3 snRNA-seq groups come from astrocyte positivity; Homeostatic 1/2 exist only in the Xenium (GloScope) analysis. |
| Group × disease | 3×2 χ² p = 0.049. Reactive vs rest: Fisher p = 0.074. UPR vs rest: p = 0.47. | R3 asks for this explicitly. The enrichment is borderline; the team agreed this is acceptable. Report it as it is. |
| Sex × UPR (PD only) | UPR is 6 M / 1 F vs the rest at 19 M / 7 F. Fisher p = 0.64. | Say "male-biased", not "male-only". The bias is not significant in this cohort on its own. Back it up with the multi-region data (where the bias is also seen) and with a pooled or meta-analytic test across datasets. |
| Age PD vs control (recomputed, §0c) | All donors: MWU p = 0.196. Controls aged ≥ 60: **p = 0.004, with controls older** (median 88 vs 77). | The draft rebuttal has the direction wrong. See §0c. |
| Clinical covariates across PD groups (Kruskal–Wallis) | Age 0.67, PMI 0.81, LBD Braak 0.85, Thal 0.33, NFT Braak 0.74, CERAD 0.63, CVD 0.54, SN pallor 0.28, disease duration 0.77, age of onset 0.79 | Nothing separates the groups. This supports the claim that the groups are not driven by co-pathology, demographics or disease stage. Present it as a supplementary table. |
| Controls with LB pathology | Among controls, LBD Braak is 0 in 9 donors, 2 in 1 donor and 3 in 1 donor. 8 controls have no stage. | Answers R1.4 directly: two controls have incidental Lewy body disease. Flag them in the metadata table and run a sensitivity check without them. |
| Metadata coverage (n of 56) | Thal 37, NFT Braak 42, LBD Braak 42, CERAD 39, CVD 35, APOE 28, disease duration 34, SN pallor 30, genetics 21, quantitative LB counts 14 | Report n for every covariate. Neuron loss in the SN (R1.10) can be approximated with **SN pallor** (n = 30). |
| Premortem events (R1.18) | Pallidotomy in 2 donors, bilateral DBS in 1, pneumonia or urosepsis in 4 or more | Mark these donors and check whether any of them drive the Reactive group. |

### 0b. How the snRNA-seq donor groups are built, and why C9 and D7 have none

The rule is in `analysis/06_donor_stratification/0_patient_stratification.ipynb`, cell 15. For each donor it takes the astrocyte subpopulation fractions, then assigns `AR1 > 0.10 → UPR`, otherwise `AR2 > 0.10 → Reactive`, otherwise `Other`.

- **C9 and D7 have no astrocytes at all in the snRNA-seq object** (`Glia_OBS_1125_v2.csv`). There is nothing to compute a fraction from, so they get no group. The problem is **only in single-cell**: neither donor is in the Xenium cohort, which has 24 Harvard/NIH donors.
  - C9: control (the sheet says "control?"), age 59, putamen only, 1,055 nuclei. Almost all are oligodendrocytes or PDAOs, with **0 astrocytes and 0 microglia**.
  - D7: PD, age 76, putamen only, 4,348 nuclei, 0 astrocytes, 210 microglia (194 of them M1, which is reactive-like).
  - Recommendation: report them as "not classifiable (no astrocytes captured)". Optionally assign them with a microglia-based score as a sensitivity analysis.
- **Mismatch between the sheet and the rule:** C8 is labelled `Reactive` in the sheet, but its AR2 fraction is **9.5%**, below the 10% threshold, so the rule gives `Other`. Either an earlier annotation version was used for Fig. 4, or the sheet label is wrong. Check this against the figure.
- **The rule is ordered.** UPR is tested before Reactive, so a donor above both thresholds is called UPR. One donor is affected: **E6** (AR1 39.6%, AR2 12.3%). This bears directly on R1.13 (mutual exclusivity). State it, and show that the claim is about donor-level dominance rather than strict absence.
- Threshold sensitivity (UPR / Reactive / Other; donors above both): 0.05 → 9 / 15 / 30 (1); 0.10 → 9 / 10 / 35 (1); 0.15 → 9 / 9 / 36 (0); 0.20 → 9 / 7 / 38 (0). **UPR is perfectly stable; Reactive depends on the threshold.** Put this in the supplement. Across donors, the AR1 and AR2 fractions correlate at Spearman ρ = −0.23.
- The donor-group DE (Reactive vs Other, UPR vs Other) in `0_` and `1_` is a **cell-level Wilcoxon** test. That is the same pseudoreplication problem R1.9 raises, so the pseudobulk/MAST rerun must cover the donor-group comparisons as well as PD vs control.

### 0c. Age, recomputed from the updated sheet

| | n | mean ± sd | median | range | 90+ | < 60 |
|---|---|---|---|---|---|---|
| PD | 36 | 77.0 ± 7.0 | 77 | 58–88 | 0 | 1 |
| Control (including C9) | 20 | 76.5 ± 17.1 | 82 | 25–90+ | 6 | 4 |

- All donors: MWU p = 0.196. Controls ≥ 60 vs PD: **p = 0.004, with controls older** (median 88). Donors ≥ 90: 6/20 controls vs 0/36 PD (Fisher p = 0.001).
- Donor group vs age (all donors): Other 78.5, Reactive 82, UPR 78. Kruskal–Wallis **p = 0.95**.
- **Corrections to the draft rebuttal:**
  - The youngest PD donor is 58, not 60. Four controls are under 60 (25, 58, 58, and 59 for C9).
  - The real imbalance is that **controls are older**, not younger. This works *against* our result: older controls would be expected to carry more aging-associated reactive glia, yet the Reactive and UPR groups are enriched in PD.
  - Age does not differ between donor groups. This is the strongest argument and should lead the answer.
  - Keep the age-covariate DE and the sensitivity analysis without the under-60 controls.

### 0d. Xenium gene panel (R1.6)

- Copied to `xenium_panel/Z3DREH_hBrain_366g_gene_panel_FINAL_LIST.xlsx`. It has 366 genes; 52 carry a selection annotation (22 Marker, 20 DEGs, 8 Marker/DEGs, 2 MSN) and 314 are blank.
- **The text needs fixing.** The draft says "366 genes of the 10x Human Brain panel + 100 custom". The 10x Human Brain base panel is 266 genes, so 366 = 266 + 100 custom. Check that against this file: only 52 of the custom genes are annotated here, so the other ~48 need a reason or must come from `gene-selection_25082023.xlsx`. The spatial repo README also says "~300 genes total"; fix it.
- Selection criteria from the collaborator, to go into Methods:
  1. **Markers:** scanpy `rank_genes_groups` (Wilcoxon, Benjamini–Hochberg), adjusted p < 0.05 and LFC > 1, then curated by inspecting heatmaps and UMAPs (not simply the top-ranked genes).
  2. **DEGs (PD vs control):** edgeR LRT (Leo's analysis), |LFC| > 1 and expressed in > 30% of cells in PD or control (relaxed from 50%). Top genes by |LFC| that pass the filter, excluding uninformative loci such as AL603840.1 and AL445250.1.
- Send the reviewer the gene list **without** the marker/DEG annotations, because the subclass names follow the old nomenclature. Describe the criteria in Methods.

### 0e. Code not in this folder (needed to reconstruct v1)

Present here: patient stratification (`0_`), donor-group DE and overlaps (`1_`), module matching (`2_`, `3_`, including the Fullard multi-region scoring, GMM thresholds and Braak/sex plots), cell-type matching with Siletti/Martirosyan (`4_`), Pu vs CN DE (`5_`), GloScope/patpy (`prior_tests/patpy_sc*`, `st_exploration/.../5_0`), LIANA (`prior_tests/liana_*`), the full Xenium pipeline (annotation, Hotspot, NicheCompass, domains, scCODA, Moran's I in `5_2`), and the bulk GSE68719 work.

**Missing; please locate.** The SciLifeLab email (checked 2026-10-13) contains **no email giving a code location or repository**. What it does contain:
- On 2026-10-01 Juanma said he is stepping away from the revision and "os enviaré algunos de los scripts y algunas cosas pequeñas". **No scripts have arrived since.** On 2026-10-05 he offered to answer specific questions.
- His 2026-07-30 update lists the revision analyses he did: PCA covariate representation, MAST DEGs, comparison with other datasets (re-clustered from scratch), a joint astrocyte + microglia module analysis (MH-HSP), and a cell–cell communication figure. The results are in the doc (in green), and his to-do list and assigned comments are in Drive `Glia_Draft` / `Reviewer_Comments`. That email has no code.
- On 2026-10-05 he said he would upload the DEG files for glia and neurons (Leo's edgeR) to the Drive folder Xenium → Final Files (`1CsUJgY_RAnZlqfbGI5Tn0MgMKCd53j4y`).
- On 2026-06-12 and 2026-06-15, Sergio sent Gabriel and Juanma the snRNA-seq donor groups, described as "labels antiguas" (old labels). They match the current sheet, **including C8 = Reactive**. So the C8 discrepancy comes from the older annotation, not a typo.
- The same email has the Xenium mapping (`sample_to_donor_group`, G0–G3). Note that B10 and D3 have **different groups for C and P**.
- Emails from around the first submission (Jan–Apr 2026) that bear on the code:
  - **2026-01-28:** Juanma attached `Astrocytes_Compositional_Analysis_CLR_Sergio.ipynb`, the snRNA-seq CLR plus Mann–Whitney composition test (he also looked at t-tests). This is missing item 5 below. It is **not on the cluster**; download it from that email.
  - **2026-02-11:** the original PD vs control DE was cell-level `sc.tl.rank_genes_groups(groupby="Condition", groups=["PD"], reference="Control", method="wilcoxon", pts=True)` on astrocytes and microglia as whole populations. DEG cutoff: p < 0.05 and |LFC| > 0.5 (Juanma, 2026-02-10). The DEG and module lists are in Drive `glia_draft` (two folders created 2026-02-10). This is missing item 4 below (only the call itself; the DEG tables are in Drive).
  - **2026-02-05:** Juanma shared `complete_glia_0925.h5ad` and `Glia_OBS_1125_v2.csv` through Drive, plus the snippet that attaches the obs. That is the input to `0_`. **The code that produced these files was never sent.**
  - **2026-02-03:** regulon/TF analysis grouped by "response": control = MH, A0, MOL-A, OPCs-A; UPR = AR1, MH_HSP, PDAOs, PDAOPCs; Inflammatory = AR2, M1. Also UPR branch scores. Code not sent.
  - **2026-02-10:** Sergio's note says GloScope-style stratification in snRNA-seq split donors by composition (grey vs white matter, vasculature) rather than by programme. That is why the astrocyte-fraction rule was adopted. This is useful context for C-bis (S7 is expected to be noisier).
  - **2026-04-30:** Sergio wrote: "He mirado el codigo del single cell y creo que estaría bien meterlo en un repo de github y aclarar el orden de cada notebook… Lo podemos hacer durante revisiones". So the snRNA-seq code was seen at submission time, probably in Drive `glia_draft`, but no repository was ever created.
- Next step: ask Juanma for a specific list of scripts (items 1, 4, 5, 7, 9 below), or search Drive `Glia_Draft`.
1. **snRNA-seq preprocessing**: QC, doublets, normalisation, **Harmony** integration and **glial subclustering/annotation** that produced `complete_glia_def.h5ad` / `complete_glia_0925.h5ad` and `Glia_OBS_1125_v2.csv`/`Glia_PCA_coordinates_v2.npy`. Only the early `prior_tests/process_to_anndata.ipynb` (local paths) is here. R1.11 asks for exactly this.
2. **Neuronal snRNA-seq processing** (`complete_neuron_def.h5ad`, `neuron_data_2025.h5ad`). The objects exist on lustre and will be needed for R2.3/R3.
3. **Hotspot modules for snRNA-seq** that populate `modules_sc/astrocytes|microglia` (UPR m1/m9, Reactive m3/m5…). Hotspot code exists only for Xenium.
4. **Original PD vs control DE** that produced `DEGs/*_PDUpreg_0226.csv` (manuscript Wilcoxon), and Leo's **edgeR LRT** used for panel design.
5. **snRNA-seq composition tests** (MWU on CLR, Pu/CN, Fig. 2D/3D), including whatever was or wasn't multiple-testing corrected. The present CLR/MWU code is the Xenium version only.
6. **Fullard multi-region preprocessing**: how `adata_multiregion_prashant*.h5ad` was built and subset. Notebook `3_` starts from the finished objects.
7. **LB density / IHC correlation** with glial abundance (Suppl. Fig. 5B) for snRNA-seq.
8. **KEGG/GSEA figure code** for the final panels, and the code for the Fig. 4D DAM correlation.
9. Juanma's new revision analyses: **MAST**, **variance decomposition R²**, the astrocyte **silhouette and donor-reproducibility** numbers quoted in the draft, the SVZC PD vs control comparison, and the Braak plots.

---

## 1. Core reanalyses (blocking for the response)

### A. Donor metadata table and covariate analysis (R1.1, R1.2, R1.3, R1.10, R1.18, R3 P22, R1 minor 2/3, R3 IHC)
- [ ] Build **Extended Data Table 1** from the new sheet with one row per donor. Columns: anonymised ID (A1…), condition, donor group, origin/bank, age, sex, PMI, LBD Braak plus the consensus LBD category (PMID 33399945, from the `Lewy Body Pathology` column), Thal, NFT Braak, CERAD, NIA-AA, CVD, APOE, onset, duration, SN pallor, genetics flag, IHC subset flag, and DBS/pallidotomy/sepsis flags. Remove free-text fields that could identify donors.
- [ ] Turn the analyses in §0 into a scripted notebook (`sc_exploration/9_metadata_covariates.ipynb`). It should include: group × disease, sex and LBD Braak tests with BH correction; Kruskal–Wallis/Fisher for every covariate by group; a supplementary figure of the covariate distribution per group; and a sensitivity analysis that drops age < 60, incidental-LBD controls and DBS/pallidotomy/sepsis donors, then checks that group proportions and the UPR–Reactive anticorrelation hold.
- [ ] Redo the variance decomposition (R² over Harmony PCs) using the **new** covariates (APOE, CERAD, SN pallor, PMI, age). Also run it at the **donor level** on pseudobulk or composition, because the per-cell R² is what made the draft answer weak. Sergio's note on "sex … no expected effect" needs rewording.
- [ ] Correlate nigral neuron loss (SN pallor) with striatal glial abundance as a complement to LB counts (R1.10).
- [ ] Add age to Fig. 1A.

### B. Statistics and multiple testing (R3 major, R1.9, R3 P22)
- [ ] Pseudobulk DE with DESeq2 or edgeR (donor × subpopulation), using the design `~ condition + age + sex + PMI + origin/batch`, for putamen and caudate. Juanma has already run MAST; keep it as a supplementary method, but make pseudobulk the primary analysis because R1 offered both.
- [ ] Repeat DE between **donor groups** (UPR vs Other, Reactive vs Other) with the same model. This also answers "could age explain the groups" (R3).
- [ ] Composition: apply BH correction across all Pu/CN subpopulations for the MWU-on-CLR tests. Add a model-based check (scCODA or propeller) as a robustness test.
- [ ] Write a "Statistics" paragraph in the Methods that lists every test, its correction and its n (Ana's request: "name all statistics").

### C. Robustness of the donor groups and the UPR/Reactive exclusivity (R1.8, R1.13, R2.4a, R3)
- [ ] snRNA-seq UMAP coloured by Subject and batch, plus per-subpopulation donor entropy or LISI, to show that AR1/AR2 are not single-donor clusters (Juanma's suggestion).
- [ ] Regress out technical covariates (n_counts, n_genes, % mito, batch/origin, PMI, age) from the module scores, then retest the negative UPR–Reactive correlation both in this dataset and in Fullard (R2.4a).
- [ ] Robustness of the snRNA-seq donor classification: see **§1C-bis**. The Xenium classification (GloScope donor representation, Homeostatic 1/2, Reactive, UPR-high) **stays as it is**.
- [ ] Test co-activation with a 2D density of per-cell UPR × Reactive scores, looking for an overlap population rather than only donor-level exclusivity (R1.13).
- [ ] Compare frequencies from snRNA-seq and Xenium in shared donors: correlate A0/AR1/AR2 proportions (R1.8). The tools for this are in `8b_composition_divergence_glia_run.py`. Fill in what the Fig. 2D error bars represent.
- [ ] Neurons in GloScope (R3): run GloScope with and without MSNs and interneurons and show that the grouping is unchanged (Sergio: "a couple of plots").

### C-bis. Robustness of the snRNA-seq donor classification (R1.13, R3 major, R2.4a)

Goal: show that donors land in UPR / Reactive / Other regardless of how the classification is done, and say plainly which donors can't be classified and why. Notebook: `sc_exploration/10_donor_classification_robustness.ipynb`, starting from `complete_glia_with_patient_groups.h5ad` and `Glia_OBS_1125_v2.csv`.

**Classification schemes to compare**

| # | Scheme | What it tests |
|---|---|---|
| S0 | **Original rule.** AR1 fraction > 10% → UPR, otherwise AR2 fraction > 10% → Reactive, otherwise Other. | Reference |
| S1 | **Threshold sweep** from 5% to 30% in 1% steps, with separate AR1 and AR2 thresholds (a 2D grid). Plot group size and assignment for each donor as a heatmap. | Dependence on the arbitrary 10% |
| S2 | **Order-independent rule.** Compare AR1 and AR2 directly; call a donor "Mixed" when both are above threshold, instead of giving UPR priority (currently E6). | The order artefact; mutual exclusivity |
| S3 | **Data-driven threshold.** Call a donor positive when its fraction exceeds the 95th percentile of **controls**, or fit a 2-component GMM or Otsu split on the donor fractions. | Replaces the hand-picked cutoff |
| S4 | **Count-aware test.** Binomial or beta-binomial test of each donor's AR1 and AR2 counts against the pooled control rate, with BH correction. Gives a per-donor p-value and confidence interval. | Donors with few astrocytes and noisy fractions |
| S5 | **Module-score based, independent of clusters.** Per-cell UPR (astro m1) and Reactive (astro m3) scores, a GMM threshold per score, and the fraction of positive cells per donor. **This is the same procedure used for the Fullard multi-region data in `3_`.** | Independence from the subclustering; consistency with the multi-region analysis |
| S6 | **Multicellular.** Same as S5 but combining astrocytes **and microglia** (m9 UPR / m5 Reactive), using the mean or the agreement across cell types. | Whether the programme is truly multicellular; rescues D7 (210 microglia) |
| S7 | **Unsupervised.** Compute GloScope/patpy donor distances on glia, or on astrocytes plus microglia, then run hierarchical/Leiden clustering with k = 3. Separately, take pseudobulk module scores per donor, run PCA, then k-means. | Groups found without supervision vs the rule-based groups |
| S8 | **Resampling.** For each donor, bootstrap cells (1,000×) and also subsample to equal astrocyte numbers (e.g. 100), then rerun S0, S2 and S5. Record the probability of each assignment per donor. | Assignment confidence for each donor |

**Rules for calling a donor unclassifiable** (applied the same way in every scheme):
- Fewer than *N* astrocytes; set *N* from the S8 subsampling curve, probably 50–100. **C9 and D7 have 0 astrocytes.** Under S6, D7 can be classified from its microglia; C9 has no microglia either, so it cannot be classified in any scheme.
- Under S8, the assignment is "uncertain" when no group gets more than 70% of bootstrap replicates. Report these donors rather than forcing a label.
- Also state the region: both unclassified donors are putamen-only.

**Outputs**
- A concordance matrix between schemes (ARI and Cohen's κ against S0).
- A per-donor consensus label with its stability, plus an alluvial or heatmap figure (donors × schemes).
- The headline claims recomputed **under each scheme**: PD enrichment (Fisher/χ² with BH correction), male bias, the UPR–Reactive anticorrelation and the number of Mixed donors, and the overlap of donor-group DEGs (the Fig. 4 Venn).
- Resolve C8 (AR2 9.5%): under S1/S3/S8 it is expected to be "borderline Reactive". Report it as such.
- Draft response sentence: "Donor classification was robust across N independent schemes (median ARI = x); k donors were consistently assigned…, m were borderline…, and 2 donors could not be classified because no astrocytes were captured."

### D. Xenium panel and spatial figure (R1.6, R1.7, R1.14, R1 minor 4)
- [x] Panel sufficiency: classifier restriction, silhouette, Harmony sweep and signature concordance are already in `sc_exploration/6*`, `7*` and `8*`. **To do:** pick the final figure (F1 drop per subtype plus confusion matrix), state which subtypes merge, and write the "[ADD FINAL ANALYSIS]" paragraph.
- [ ] Final gene list (366 = brain panel + 100 add-on) with a column for selection reason. Ana is sending the list.
- [ ] Multipanel spatial figure as specified in the doc: 6 samples, each with a whole-section row and an ROI row. Panels show cell_class, microglia subtypes, astrocyte subtypes and markers, using colours from the AnnData object, saved as PDF with `pdf.fonttype = 42` so text stays editable in Illustrator. **Pending:** choose the markers and the 6 samples, balancing PD and control across the groups.
- [ ] Rewrite the cut-off Methods section on Xenium annotation. Give the striatal GM vs D1D2-rich domain definition, with line numbers.

### E. Annotation benchmarking (R1.11, R1.15, R2 minor 1, R2 minor 2)
- [ ] Run silhouette, bootstrap/subsampling ARI and donor reproducibility **for every subpopulation**, not only astrocytes (Sergio's comment). Produce the missing plot the text refers to.
- [ ] Map labels onto external references: HuMiCa for microglia, plus a public astrocyte atlas (Siletti and Martirosyan notebooks `4_match_*` already exist). Show the mapping as a heatmap or confusion matrix.
- [ ] Unbiased astrocyte ↔ microglia correspondence: run ranked-list GSEA/GO per subpopulation and compute similarity (Jaccard or RRHO) to replace the curated-list claim (R1.15). `2_module_matching_sc_st.ipynb` can be reused.
- [ ] DAMs: test enrichment by donor group and state it in the text (R2 minor 1).
- [ ] SVZCs: run PD vs control composition. Ana says this is done; double-check it (R2 minor 2).

### F. Independent validation datasets (R1.12, R2.4)
- [ ] Score UPR and Reactive modules, de novo or by projection, in Kamath et al. (midbrain and striatum; also cite it), and in the datasets R1 lists (PMIDs 34919646, 35513515, 39475571). Report the per-donor anticorrelation and the fraction of donors falling into each program.
- [ ] Fullard multi-region data: run de novo module detection and the covariate-regressed correlation (see C).
- [ ] Bulk GSE68719: `analysis/17_exploratory/1_signature_scoring.ipynb` is already started. Finish it as a third validation and mention the "100-patient" analysis Ana referred to.
- [ ] R2.4b (Xenium in another region): decline politely (team decision) and point to the external validations above.

---

## 2. Additions to the text and to individual analyses

| Item | Action |
|---|---|
| R2.1 genetics | The genetics tab summary is ready. In the metadata table, 21/56 donors have genetic data and none are GBA1/LRRK2-G2019S/SNCA carriers. Write it as underpowered and add it to the limitations. Optionally test APOE ε4 vs group (n = 28). |
| R2.2 UPR language | Add HSPA5 (BiP) to the UPR branch panel and the HSP microglia plots. Add a caveat that UPR activation is post-translational. Look into calling XBP1 splicing from BAMs if reads cover the 26-nt intron (optional). Soften the wording. |
| R2.3 / R3 neurons | Status is unclear (the thread was resolved after asking the editor). At minimum: MSN and ChAT interneuron pseudobulk DE by donor group from the NeuN+ fraction, plus the GloScope analysis without neurons (C). |
| R1.16 CCI | Expand LIANA to all populations, PD vs control (`prior_tests/liana_*` exists). Send the result to the reviewer and keep it as a supplementary figure. |
| R1.17 vascular/immune | Add context to the text. No new analysis. |
| R3 lymphocytes | Rerun the lymphocyte composition test and fix the wording on p.9. |
| R3 KEGG | Reframe "KEGG Parkinson disease" as a pathway-level annotation. Prefer GO/Reactome. |
| R3 speculative statements | Add references or soften, e.g. the "biosynthetic demands" sentence on p.8. |
| R1.5 data | Fix the figshare DOI. Upload the new Xenium slides to Zenodo (Sergio) and check the existing Zenodo DOIs. |
| R1.20 / R1.21 / R2 minor 5 | Split the supplementary tables into separate files with legends. Export figures as vector files and standardise on "UPR-high". |
| R1 minor 1 | Explain the "ND" PD status in Fig. 1E and how those 8 samples were handled. |
| Typos and references | Fix "his imbalance" → "this imbalance", the interjection on p.30 l.909, and the incomplete reference 50. |

---

## 3. Suggested order

1. **Freeze the metadata and group labels.** Resolve the C8 label, note C9 and D7 as "no astrocytes", and collect the missing code (§0e). Everything else depends on this.
2. Run A (covariates) and B (pseudobulk plus corrected statistics). These answer most of R1 and R3.
3. Run C (robustness of groups and exclusivity) and F (external datasets). These carry the central claim.
4. Run D and E (spatial figure, panel, benchmarking).
5. Make the text edits in §2 and draft the final response.

## Open decisions for the team
- Is C8 Reactive or Other? Which annotation version was used for Fig. 4?
- Whether to analyse neurons in full or give a justification (outcome of the editor query).
- Whether to make pseudobulk or MAST the primary DE method.
- Which 6 samples and which markers go into the spatial figure.
