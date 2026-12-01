# Braak LB composition: text to correct (2026-10-30)

**Why.** The first LBD Braak version of this analysis (step 19, 16 Oct) entered the caudate and putamen samples as separate
units, so most donors were counted twice (72 units, 38 donors). With one value per donor, no subpopulation changes
significantly with LBD Braak after BH correction:

| Subpopulation | Spearman ρ | p | q (BH) |
|---|---|---|---|
| MH | −0.41 | 0.012 | 0.25 |
| A0 | −0.38 | 0.019 | 0.25 |
| MOL-F | −0.33 | 0.036 | 0.25 |
| PDAO-1 | +0.33 | 0.039 | 0.25 |
| PDAO-2 | +0.32 | 0.045 | 0.25 |

Per region, the lowest q values are 0.14 (putamen) and 0.18 (caudate). The source table is
`results/19_braak/composition_vs_stage_spearman.csv` (region "Both"); the figure is `figures/52_fig6bc/F55_fig6b_braak_clr`.

Below are the proposed changes, to be applied in the Google Doc as suggestions. The Google Drive connector needs
re-authorising (/mcp) before this can be done from here, and the live doc was not re-checked: the text was taken from the
28 Oct copy.

## 1. Manuscript, Results (paragraph "Next, we assessed whether these multicellular programs align with disease progression…")

**Remove** the bracketed suggestion added earlier:

> [Fig. 5A-B to be regenerated with the LBD Braak stage of the consolidated metadata; with LBD Braak, A0 astrocytes and
> homeostatic microglia decrease and PDAO-1/PDAO-2 increase with stage (FDR < 0.05; Extended Data Fig. X)]

**Replace** the sentences from "As expected, homeostatic subpopulations…" to "…rather than a fixed temporal sequence." with:

> Homeostatic subpopulations (A0, MH, MOL-A, OPCs-A) were most abundant in controls at LB Braak stage 0, and A0 astrocytes
> and homeostatic microglia tended to decline with stage, whereas PDAO-1 and PDAO-2 tended to increase (Spearman ρ = −0.38,
> −0.41, +0.33 and +0.32; nominal p < 0.05, not significant after correction for multiple testing; Fig. 6B). Subpopulations of
> the two PD-associated programs did not shift in a common direction: AR1 and MH-HSP were highest at stage 4, whereas AR2 and
> M1 were not. Both PD-associated donor groups were present at LB Braak stages 3 and 4, which include most PD donors, and
> stage did not differ between groups (Fig. 6A). With few donors at the earliest and latest stages (one PD donor at stage 2, two at stage 5), these data
> do not support a linear transition from one program to the other, and are consistent with the two programs being distinct
> responses across individuals rather than a fixed temporal sequence.

Notes for the authors:
- The original text said AR2/M1 "peaked at BS 3 and 5". The stage 5 values come from two donors, so the replacement only
  describes stages 3–4 and states the small numbers.
- The figure numbers follow the new layout (old Fig. 5A–B → Fig. 6A–B); change them if the old numbering is kept.

## 2. Manuscript, Methods ("Braak Lewy Body Staging Analysis")

- "A pseudocount of 1 was added" → **"A pseudocount of 0.5 was added"** (the value used by the revision analysis, as in the
  PD-vs-control composition tests).
- "we applied a centered log-ratio (CLR) transformation at the subject level. … For each subject, cells were first grouped by
  subpopulation" → **"we applied a centered log-ratio (CLR) transformation to subpopulation counts within each glial
  population, per donor × region sample with at least 20 nuclei of that population, and averaged the two regions per donor."**
- **Add at the end of the second paragraph:** "Associations between subject-level CLR values and LB Braak stage were tested
  with Spearman correlation, one value per donor, with Benjamini–Hochberg correction across all subpopulations."

## 3. Response document

- **Response Figure 5 (LB Braak staging), legend of panel D:** drop the statement that asterisks mark FDR < 0.05
  correlations, or replace it with: "Subpopulations were tested for correlation with stage (Spearman, one value per donor,
  regions averaged; Benjamini–Hochberg); none reached FDR < 0.05." The panel was redrawn without asterisks
  (`figures/response_figures/Response_Figure_05_lb_braak_staging.pdf`, 30 Oct).
- **PBP answers (R1.4 Braak distribution; R1.10 / R3 on disease progression):** search for "FDR < 0.05" or "decrease with
  stage" next to A0, MH, PDAO. If an answer states that these subpopulations change significantly with LBD Braak, replace it
  with the trend-level wording of section 1 and the table above.
- **Response Figure 11 (Xenium sources of variation):** rebuilt on 30 Oct with the corrected spatial group labels (19b fix).
  The test results are unchanged.

## Not affected

- The donor groups vs LBD Braak (Kruskal–Wallis p = 0.72) and NFT Braak (p = 0.26) results are unchanged. These tests also
  use donor × region samples; with both regions of a donor included, the p values would be, if anything, too small, so the
  null result stands.
- Response Figure 6 (Google Doc numbering; stage group contrasts, step 24) already averaged CLR per donor.
