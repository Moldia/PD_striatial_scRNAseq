# Report 1 — metadata, covariates and robustness of the snRNA-seq donor groups (scripts 01–04)
Date: 2026-10-13 · Unit of analysis: donor × region (107 units from 56 donors) · All p-values two-sided unless noted; BH = Benjamini–Hochberg.

## 1. Metadata and covariates (script 01) — R1.1, R1.2, R1.3, R1.4, R1.10, R1.18
- **Extended Data Table 1** drafted: `results/01_metadata/extended_data_table1_donors.csv` (anonymised A1–F6 IDs as in the manuscript; all harmonised covariates + flags).
- **Age (R1.2)**: PD 77.0 ± 7.0 (median 77, 58–88, none ≥90); Control 76.5 ± 17.1 (median 82, 25–90+, 6 donors ≥90, 4 <60).
  All donors MWU p = 0.20. Controls ≥60 vs PD: p = 0.004 — **controls are older** (median 88). ≥90: 6/20 vs 0/36 (Fisher p = 0.001).
  → The draft rebuttal ("controls younger") must be reversed: the imbalance is controls being older, which would bias *against* finding PD-enriched reactive programmes.
- **PD vs control on other covariates**: only LBD Braak (q = 1e-5) and SN pallor (q = 0.006) differ, as expected. Thal, NFT Braak, CERAD, CVD, APOE4, PMI, brain weight, sex: all q > 0.26.
- **Sensitivity flags** (never pre-excluded): incidental-LBD controls C2, F2; DBS/pallidotomy A2, A5, B7, C5, C7; infection/sepsis D4, D9, E4, E5, E6; age < 60: C3, C6, C9, D5, E10.

## 2. Donor classification robustness (scripts 02–03) — R1.13, R3 major, R2.4a
Eleven schemes (S0–S8) were run on each unit (table in `results/03_classification/`; scheme definitions in the script header and CHANGELOG).

| scheme | UPR | Reactive | Mixed | Other | PD enrichment of programme units, OR (p) |
|---|---|---|---|---|---|
| S0 original rule (10%, UPR first) | 16 | 16 | – | 69 | 3.3 (0.025) |
| S1 threshold grid 5–30% (modal) | 14 | 15 | 0 | 71 | 3.7 (0.013) |
| S2 order-free 10% | 15 | 16 | 1 | 68 | 3.4 (0.015) |
| S3a control 90th pct | 13 | 24 | 1 | 62 | 3.1 (0.018) |
| S3b GMM (data-driven: AR1 0.10, AR2 0.19) | 16 | 15 | 0 | 69 | 3.2 (0.025) |
| S4 binomial vs 5% | 15 | 21 | 1 | 63 | 2.9 (0.031) |
| S5 astro module scores (m1/m3) | 14 | 17 | 3 | 66 | 3.9 (0.008) |
| S5b astro module scores (m1/m22) | 16 | 5 | 1 | 78 | 4.6 (0.013) |
| S5c microglia module scores (m9/m5) | 18 | 25 | 8 | 49 | 2.2 (0.095) |
| S8 bootstrap (≥70% confidence) | 15 | 16 | 1 | 67 | 3.5 (0.014) |
| **final_group (astro consensus ≥2/3)** | **13** | **16** | **0** | **67** | **3.9 (0.011; BH q 0.03)** |

**Key results**
1. **The grouping is robust.** Fraction-based schemes give almost identical groups. Module-score schemes (which do not use the subclustering) recover the same UPR units; Reactive calls depend more on the module used.
2. **Revised groups reproduce v1 at donor level for 53/54 classifiable donors.** The only change: **E6 → Unclassified** (0 astrocytes in putamen; caudate has both AR1 40% and AR2 12% → "Mixed/borderline"). In v1 it was called UPR only because the rule tests UPR first.
3. **Putamen and caudate of the same donor agree** (UPR 5/5, Reactive 4/6, Other 23/25) → intra-donor consistency inside the striatum, complementing the multiregion argument.
4. **UPR is clearly multicellular; Reactive less so.** Astrocyte vs microglia score calls: 12/14 astro-UPR units are also microglia-UPR; only 4/17 astro-Reactive units are microglia-Reactive.
5. **Mutual exclusivity (R1.13) must be phrased carefully.** Units positive for both programmes are rarer than expected under independence (fraction schemes: 0–1 observed vs 2.4–3.5 expected; Fisher one-sided p = 0.06–0.19), but not significantly. Across units, AR1 and AR2 fractions are not significantly anti-correlated (ρ = −0.15, p = 0.14). **Suggested wording:** "rarely co-occur" / "largely non-overlapping", not "mutually exclusive". At the cell level the astro UPR and Reactive scores are *positively* correlated (ρ = 0.31), which is consistent with the reviewer's point about cross-talk and with partial co-activation.
6. **Unclassifiable units** (no forced labels): F4_Caudate, C9_Putamen, E9_Caudate (0 astrocytes, 0 microglia), A2_Putamen (7 astrocytes), D7_Putamen, E6_Putamen and A4_Putamen (0 astrocytes; microglia only). Borderline (<2/3 scheme agreement): E6_Caudate, B5_Caudate, D6_Caudate, A5_Putamen. The subsampling curve shows ≥95% call agreement from about 30 astrocytes, which supports the 30-cell minimum.

## 3. Sensitivity (script 04)
| analysis | units | OR programme-PD | p | BH q |
|---|---|---|---|---|
| all units | 96 | 3.9 | 0.011 | 0.034 |
| − incidental-LBD controls | 92 | 3.4 | 0.032 | 0.072 |
| − DBS/pallidotomy | 88 | 4.3 | 0.009 | 0.034 |
| − infection/sepsis | 88 | 4.3 | 0.009 | 0.034 |
| − age < 60 | 88 | 2.9 | 0.084 | 0.108 |
| − any flag | 68 | 2.9 | 0.110 | 0.123 |
| putamen only / caudate only | 49 / 47 | 3.1 / 5.1 | 0.19 / 0.052 | – |
| one unit per donor | 53 | 3.7 | 0.072 | 0.108 |

**Interpretation.** The direction and size of the PD enrichment are stable (OR 2.9–5.1 in every subset). Significance depends on sample size, so present it as an effect size with CI, not only a p-value.

- **Sex (R2 minor 4):** UPR units in PD are 8 M / 1 F (p = 0.42 at unit level). In the astro score schemes S5/S5b the UPR units are all male (p = 0.026 / 0.013). Present this as a consistent male bias that is not significant in every scheme.
- **Covariates vs revised groups (PD units):** age, PMI, LBD Braak, Thal, NFT Braak, CERAD, SN pallor, disease duration, age at onset, CVD and APOE4 are all non-significant (all BH q > 0.6). The groups are not explained by demographics, co-pathology or disease stage.

## 4. Caveats
- Units from the same donor are not independent (two regions). The "one unit per donor" row is the conservative check.
- Threshold choices for S3a/S3b/S4/S5/S6 were revised once during development because the first versions were degenerate (see CHANGELOG). These choices were not tuned on the PD-enrichment outcome.
- `final_group` is astrocyte-based by design; microglia evidence is reported separately.
