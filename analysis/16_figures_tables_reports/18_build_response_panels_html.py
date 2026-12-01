"""Build a self-contained HTML page with every reviewer comment, the state of its answer in the PBP tab of the Google
Doc (traffic light: green = complete with figure, amber = partly answered, red = not answered), who wrote the answer
(plain doc text vs Claude suggestion awaiting accept), what is still missing, and every panel used in the answer.
Ordered as the comments appear in the PBP document (R1 -> R2 -> R3).
Usage: python 18_build_response_panels_html.py [fallback_png_dir]      (rapids_singlecell env: needs PIL)
Output: revision/reports/response_panels.html
"""
import base64, html, io, sys
from pathlib import Path

ROOT = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum")
REV = ROOT / "revision"
FB = Path(sys.argv[1]) if len(sys.argv) > 1 else None   # pre-rendered PNGs for files the FS fails to read
DOC_READ = "2026-10-20"
R10 = "revision/figures/10_report/"
S10 = "analysis/16_figures_tables_reports/10_report_figures.py"
RF = "revision/figures/response_figures/"
S25 = "analysis/16_figures_tables_reports/25_assemble_response_figures.py"


def F(n, png, cap, script, data, panels="", indoc=False):
    """One Response Figure in the Google Doc numbering. png=None: no file on disk. indoc: image inserted in the doc."""
    return dict(n=str(n), png=png, cap=cap, script=script, data=data, panels=panels, indoc=indoc,
                pdf=png[:-4] + ".pdf" if png else None)


def A(n, stem, cap, script, data, panels="", indoc=False, file_n=None):
    """Assembled Response Figure in figures/response_figures/ (file_n when the file number differs from the doc)."""
    return F(n, RF + f"Response_Figure_{file_n or n:02d}_{stem}.png", cap, script + " → " + S25, data, panels, indoc)


FIG = {
    1: [F(1, None, "Assembly of the revised donor metadata: (a) sources and harmonisation steps; (b) donors with a value per variable, previous vs consolidated sheet; (c) consolidated sheet by brain bank.",
          "made by hand", "Human_Samples_Combined_Metadata_v2.xlsx", indoc=True)],
    2: [A(2, "age_by_condition", "Age at death of control and PD donors (each dot a donor; dashed line at 60 years; n = 20 control, 36 PD; Mann–Whitney p = 0.20).",
          S10, "revision/results/01_metadata/", R10 + "F01_age_by_condition.pdf", indoc=True)],
    3: [A(3, "covariates_do_not_explain_groups",
          "Covariates do not explain the donor groups. (A) Donor-grouped cross-validated AUC of penalised logistic models predicting UPR-high, Reactive or either program from PD status, demographic, neuropathological, technical or all covariates, against permutations. (B) Drop-one partial R² of each covariate on the group-defining readouts. (C) Odds ratio of a PD-associated program in PD vs control (GEE, donor clusters), unadjusted and with stepwise adjustment.",
          "analysis/06_donor_stratification/12_covariates_explain_groups.py → " + S10, "revision/results/12_covariates/", R10 + "F14_covariates_do_not_explain_groups.pdf", indoc=True)],
    4: [A(4, "amyloid_copathology",
          "Amyloid co-pathology and the glial programs. (A) Thal phase by donor group. (B) Amyloid-free donors per group. (C) AR2 and M1 vs Thal in PD donors. (D) Volcano plots, amyloid-positive vs amyloid-free (limma-voom). (E) GSEA prerank. (F) Amyloid effect vs Reactive-program effect per gene. (G) Overlap of amyloid-up genes with Reactive definitions.",
          "analysis/11_neuropathology_and_clinical/20_amyloid_thal.py, 22_amyloid_de_limma.R, 22b_amyloid_de_plots.py, 23_amyloid_vs_reactive_genes.py",
          "revision/results/20_amyloid/", "revision/figures/20_amyloid/F25, F28, F29, F30", indoc=True)],
    5: [A(5, "lb_braak_staging",
          "LB Braak staging. (A) PD donors per stage. (B) Donor groups of PD samples across stages. (C) Control donor groups by LB evaluation. (D) Glial composition across LB Braak stages (CLR, z-scored); * FDR < 0.05 (Spearman, one value per donor; none reached it).",
          "analysis/11_neuropathology_and_clinical/19_braak_columns.py", "revision/results/19_braak/", "revision/figures/19_braak/F23b_lb_braak_response.pdf", indoc=True)],
    6: [A(6, "braak_stage_contrasts",
          "Striatal glia across LB Braak stages: (A) groups at stage 3 vs 4–5; (B) composition differences; (C) stage-associated subpopulations per donor; (D, E) DE stage 4–5 vs 3; (F) donor-level program scores; (G) GSEA prerank.",
          "analysis/11_neuropathology_and_clinical/24_braak_stage_contrasts.py, 24b_braak_stage_de.R, 24d_braak_stage_genes.py, 24c_braak_stage_figure.py",
          "revision/results/24_braak_stage/", "revision/figures/24_braak_stage/F31_braak_stage_contrasts.pdf", indoc=True)],
    7: [A(7, "xenium_panel_sufficiency",
          "The Xenium panel resolves the glial subpopulations: (A–C) snRNA-seq classifiers with all, panel or random genes; (D) panel-only module AUROC; (E) marker coverage; (F, G) snRNA-seq → Xenium label transfer vs the Xenium annotation and snRNA-seq of the same donors.",
          "analysis/15_snRNAseq_vs_xenium/26a_panel_sufficiency_snrna.py, 26b_panel_transfer_xenium.py, 26c_panel_sufficiency_figure.py",
          "revision/results/26_panel_sufficiency/", "revision/figures/26_panel_sufficiency/F32_panel_sufficiency.pdf", indoc=True)],
    8: [A(8, "spatial_overview",
          "Spatial maps of glial subpopulations and marker genes: six caudate sections (2 control, 4 PD) covering the four spatial donor groups; whole section and a 1.5 × 1.5 mm ROI; cell class, microglia and astrocyte subtypes, and one marker per subtype (FGFR3, HSPA1A, SERPINA3, P2RY12, HSPA1B, MS4A6A).",
          "analysis/14_spatial_maps_and_domains/27_spatial_multipanel.py", "revision/results/27_spatial_multipanel/", "revision/figures/27_spatial_multipanel/", indoc=True, file_n=9)],
    9: [A(9, "snrna_vs_xenium_and_concordance",
          "(A) Subpopulation fractions in the same donors by snRNA-seq (x) and Xenium (y). (B) Group of putamen vs caudate of the same donor; astrocyte- vs microglia-based call of the same sample.",
          S10, "revision/results/08_composition/, revision/results/03_classification/", R10 + "F06 (A), F04 (B)", indoc=True, file_n=8)],
    10: [A(10, "de_counts_and_dilution",
           "(A) DEGs per cell type, region and contrast: edgeR pseudobulk, MAST with donor × region random effect, MAST fixed. (B) PD vs control DEGs with/without covariates and restricted by donor group (dilution). (C) Fate of the original Wilcoxon PD-DEGs.",
           "analysis/07_differential_expression/05d_edger_pseudobulk.R, 13a_pd_vs_control_edger_variants.R, 13b_pd_vs_control_summary.py",
           "revision/results/05_de/, revision/results/13_pd_vs_control/", R10 + "F07 (A), F15 (B)", indoc=True)],
    11: [A(11, "xenium_sources_of_variation",
           "Pathology stage does not organise the spatial donor groups: (A) kNN prediction score per covariate from the GloScope representation (metadata v2); (B) LB and NFT Braak per spatial group.",
           "analysis/06_donor_stratification/19b_xenium_sources_of_variation_v2.py", "revision/results/19_braak/", "revision/figures/19_braak/F24_xenium_sources_of_variation_v2.pdf")],
    12: [A(12, "module_consistency",
           "Module consistency before projection: gene–gene correlation of the UPR and Reactive module genes in each of eight datasets, (A) astrocytes, (B) microglia.",
           "analysis/13_multiregion_and_external_cohorts/16_module_consistency_and_reactive.py", "revision/results/16_module_consistency/", R10 + "F17_module_consistency_*.pdf")],
    13: [A(13, "reproducibility",
           "(A) Reproducibility scorecard per dataset: coherence, astro–micro co-variation, UPR–Reactive separation (vs random gene sets), PD upper tail and mean shift. (B) Why Reactive is weaker outside our cohort: gene coverage, upper tail, Fullard PD − control per region.",
           "analysis/13_multiregion_and_external_cohorts/16b_random_geneset_nulls.py, 17_reproducibility_scorecard.py", "revision/results/17_reproducibility/", R10 + "F19 (A), F18 (B)")],
    14: [A(14, "classification_robustness",
           "(A) Classification schemes. (B) Odds ratio of UPR-high or Reactive vs Homeostatic in PD vs control per scheme, consensus and exclusions. (C) Group per sample per scheme. (D) UPR vs Other against Reactive vs Other log2FC, every cell type and region.",
           "analysis/06_donor_stratification/03_donor_classification_robustness.py, 04_group_sensitivity_and_v1_comparison.py, 05c_summarise_de.py",
           "revision/results/03_classification/, revision/results/04_group_sensitivity/, revision/results/05_de/", R10 + "F03, F08", indoc=True)],
    15: [A(15, "multicellular_coupling",
           "Astrocytic vs microglial program score in the same donor × region sample, per dataset (top Reactive, bottom UPR).",
           "analysis/13_multiregion_and_external_cohorts/16b_random_geneset_nulls.py → " + S10, "revision/results/16_module_consistency/", R10 + "F20_multicellular_coupling.pdf")],
    16: [A(16, "upr_branch_hspa5",
           "UPR-branch genes, HSPA5 (BiP) and heat-shock genes across glial subpopulations: (A) z-scored heatmap; (B) astrocyte and (C) microglia dot plots.",
           "analysis/08_pathways_and_regulons/09_upr_branch_hspa5.py", "revision/results/09_upr_branch/", R10 + "F13 (A), revision/figures/09_upr_branch/ (B, C)")],
    17: [A(17, "projection_free_validation",
           "Projection-free validation in Fullard: (A) module coherence vs random sets; (B) per-gene PD t-statistics; (C) label transfer; (D) cross-region consistency of transferred labels.",
           "analysis/13_multiregion_and_external_cohorts/14_fullard_projection_robustness.py", "revision/results/14_fullard_projection/", R10 + "F16_fullard_projection_robustness.pdf")],
    18: [A(18, "multiregion_atlas",
           "Multi-region atlas: (A) PD vs control per region and program; (B) each donor's score across the 5 regions; (C) within-donor cross-region consistency vs random gene sets.",
           "analysis/13_multiregion_and_external_cohorts/17_reproducibility_scorecard.py, 16b_random_geneset_nulls.py", "revision/results/17_reproducibility/", R10 + "F21, F22")],
    19: [A(19, "states_by_group", "Glial subpopulation fractions (incl. DAM and SVZCs) per donor × region sample in the Other, Reactive and UPR groups.",
           "analysis/04_composition/08_composition_and_extras.py → " + S10, "revision/results/08_composition/", R10 + "F12_states_by_group.pdf")],
    20: [A(20, "composition_volcano", "PD vs control composition (CLR + Mann–Whitney, 56 tests); black, BH q < 0.05 within population × region; dashed line, BH threshold across all tests.",
           "analysis/04_composition/08_composition_and_extras.py → " + S10, "revision/results/08_composition/", R10 + "F11_composition_volcano.pdf")],
    21: [A(21, "annotation_benchmark",
           "Separation, stability, donor reproducibility and reference benchmark: (A) silhouette per nucleus; (B) Jaccard stability over 20 × 80% subsamples; (C) held-out-donor F1 and donor presence; (D) label transfer from the Martirosyan PD nigra atlas; (E) our signatures scored in the reference subtypes.",
           "analysis/03_subclustering_and_annotation/29a_cluster_stability.py, 29b_reference_benchmark.py, 29c_annotation_benchmark_figure.py",
           "revision/results/29_annotation_benchmark/", "revision/figures/29_annotation_benchmark/F35_annotation_benchmark.pdf", indoc=True)],
    22: [F(22, None, "Hotspot gene modules across glial subpopulations: mean module expression of each de novo module per astrocyte and microglia subpopulation (UPR m1 → AR1 0.90, Reactive m22 → AR2 0.85, UPR m9 → MH-HSP 0.93, Reactive m5 → M1 0.88).",
           "—", "revision/results/16_module_consistency/ (AUROCs)")],
    23: [F(23, "revision/figures/30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists.png",
           "Unbiased astrocyte–microglia comparison from ranked gene lists: (A, B) genome-wide rank correlations; (C) top-200 overlap; (D) RRHO; (E) AR1 vs MH-HSP and AR2 vs M1 z scores; (F, G) donor-level program effect sizes (MAST, donor random effect).",
           "analysis/09_astrocyte_microglia_coupling/30a_state_rank_lists.py, 30b_astro_microglia_correspondence.py, 30c_correspondence_figures.py", "revision/results/30_astro_microglia_unbiased/")],
    24: [F(24, "revision/figures/30_astro_microglia_unbiased/Response_Figure_24_astro_microglia_pathways.png",
           "Pathway-level comparison: (A) Hallmark GSEA per state; (B) NES correlation across all gene sets; (C) shared/opposite/unique significant sets; (D, E) top sets shared by AR1–MH-HSP and AR2–M1.",
           "analysis/09_astrocyte_microglia_coupling/30a_state_rank_lists.py, 30b_astro_microglia_correspondence.py, 30c_correspondence_figures.py", "revision/results/30_astro_microglia_unbiased/")],
    25: [F(25, "revision/figures/31_cell_communication/Response_Figure_25_cell_communication.png",
           "Cell–cell communication among all glial and non-neuronal subpopulations: (A–C) LIANA interactions in PD, control and their difference; (D–F) by donor group; (G) AR2–M1 interactions with the corrected rank filter vs the previous ED Fig. 7; (H) donor-level re-scoring.",
           "analysis/09_astrocyte_microglia_coupling/31a_liana_expanded.py, 31b_interaction_differential.py, 31c_liana_figure.py (liana env)", "revision/results/31_cell_communication/")],
    26: [F(26, "revision/figures/32_vascular_immune/Response_Figure_26_vascular_immune.png",
           "Vascular and immune alterations: (A, B) abundance in snRNA-seq and Xenium; (C, D) distance to vessels; (E) DEGs per contrast; (F) Hallmark sets; (G) correlation with astrocyte/microglia changes.",
           "analysis/12_vascular_immune_and_ventricle/32a_xenium_vascular_proximity.py, 32b_vascular_immune_de.py, 32c_vascular_immune_figure.py", "revision/results/32_vascular_immune/")],
    27: [F(27, "revision/figures/30_menon2026/Response_Figure_27_menon2026.png",
           "Menon et al. 2026 cohort (80 PD, 21 control): (A) PD − control per program and region; (B) within-PD correlation with AD-type pathology; (C) putamen microglia Reactive and UPR scores by amyloid status.",
           "revision/scripts/30a/30b/30c/30e_menon2026_*.py, 31_menon2026_label_transfer.py", "revision/results/30_menon2026/, revision/results/31_menon2026_label_transfer/")],
}

DOC, CL = "doc", "claude"      # answer source: plain text in the doc (yours / accepted) vs Claude suggestion awaiting accept
SRC = {DOC: "Text in doc", CL: "Claude suggestion – to accept", "mixed": "Your text + Claude suggestion", "none": "No answer"}
STATUS = {"green": "Complete", "amber": "Partly answered", "red": "Not answered"}

# dict per comment: rv, lab, title, ask, ans (summary of the answer now in the doc), figs, refs, st, src, miss, clean
C = [
 dict(rv="R1", lab="Major 1", title="Donor metadata", st="green", src=DOC, figs=[1],
  ask="Extended Data Table 1 only lists sample counts, brain bank and age range. Asks for full per-donor clinical and neuropathological metadata.",
  ans="Extended Data Table 1 now lists per donor: condition, bank, age, sex, PMI, regions, LB Braak and consensus LB category, Thal, NFT Braak, CERAD, CVD, APOE, nigral depigmentation, onset, duration, LB density, premortem events, genetics and donor group. Consolidated from MADRC records, NIH NeuroBioBank files and 32 UK-BB autopsy reports (≈1,200 values added, 25 replaced, all logged). Coverage: Thal 27 → 37, NFT Braak 35 → 42; new CERAD 39, APOE 28, depigmentation 30, duration 34, brain weight 51, LB type 45. Methods paragraph quoted in the answer."),
 dict(rv="R1", lab="Major 2", title="Age imbalance", st="green", src="mixed", figs=[2], refs=[3],
  ask="Controls 25–90 vs PD 60–90+. How was age handled as a confounder? Age-matched subset?",
  ans="Only one control is 25 and three are 58–59; age does not differ (p = 0.20). Over 60, controls are older (median 88 vs 77, p = 0.004), which biases against PD-enriched programs. Age is a covariate in all DE; covariates cannot predict the group (Response Figure 3); without donors < 60 the enrichment keeps its direction (OR 2.9, p = 0.08). Age limitation added as “Sixth, …” to the Discussion limitations and quoted in the answer (Claude suggestion, 2026-10-20)."),
 dict(rv="R1", lab="Major 3", title="Amyloid and vascular co-pathology", st="green", src=DOC, figs=[3, 4],
  ask="Thal phase per donor (bank or staining)? Vascular changes / hypertension?",
  ans="Thal available for 37/56. No co-pathology differs between groups (Thal p = 0.29, CERAD 0.64, NFT 0.26, CVD 0.57, APOE ε4 0.36) or PD vs control; covariate models at chance (AUC 0.31–0.53); adjusted OR 5.2. Hypertension only as free text → limitation. UPR donors mostly amyloid-free (4/5), Reactive mostly amyloid-positive (7/9, p = 0.05); amyloid-positive donors show an inflammatory signature that in microglia largely is the Reactive program (136/247 genes, ρ = 0.66), in astrocytes plus a lipid-metabolic response.",
  clean=["“[Supplementary Table X]” placeholder for the covariate comparisons."]),
 dict(rv="R1", lab="Major 4", title="Braak stages and LB pathology in controls", st="green", src=DOC, figs=[5, 6], refs=[3],
  ask="Enough early/late cases for progression? Controls checked for incidental LB? Braak 1–2 vs controls, Braak 3 vs 4–5?",
  ans="PD: stage 2 n = 1, 3 n = 12, 4 n = 14, 5 n = 2 → progression not assessable (Discussion sentence given). Controls: 10 stage 0, 1 incidental LB, 9 unstaged (limitation sentence given); excluding the incidental case OR 3.6. Groups do not differ by stage (p = 0.72); A0 and MH decrease, PDAO-1/2 increase with stage. Stage 3 vs 4–5: same fraction of programs (p = 0.70), composition unchanged, 1 DEG, but coordinated astrocytic stress/UPR shift in GSEA; astrocytic UPR score modestly higher at 4–5 (p = 0.048). Single stage-2 donor described."),
 dict(rv="R1", lab="Major 5", title="Data availability", st="amber", src=DOC,
  ask="Figshare and Zenodo links do not resolve or need permission.",
  ans="Figshare DOI for snRNA-seq raw and normalised counts; Zenodo for Xenium AnnData and KaroSpace viewer, raw data across the Zenodo records of Barba-Reyes et al. and Garma et al.",
  miss=["Zenodo links for the newly generated Xenium slides (“PLEASE PROVIDE THOSE”).", "Actual Zenodo URLs behind “Zenodo 1.1–2.4” and “the following Zenodo link”."]),
 dict(rv="R1", lab="Major 6", title="Xenium gene panel sufficiency", st="green", src=DOC, figs=[7], refs=[9],
  ask="Gene list and design rationale? Same panel on all slides? Enough to resolve the glial subpopulations?",
  ans="Same 366-gene panel on all slides (266 10x Brain + 100 custom; selection criteria given; list → new Extended Data Table). Panel genes recover subpopulations in held-out donors nearly as well as all genes (F1 0.71 vs 0.80, 0.67 vs 0.75) and better than random sets; panel-only UPR modules work (AUROC 0.91, 0.87); label transfer to Xenium matches the annotation (ρ 0.87–0.94). Weaker: ARPs, WMAs, DAM vs M1.",
  clean=["“Extended Data Table X” number for the panel list."]),
 dict(rv="R1", lab="Major 7", title="Xenium annotation methods and spatial maps", st="green", src=DOC, figs=[8],
  ask="Methods cut off; only single example maps with poor colour discrimination. Asks for spatial maps across glial populations and marker images.",
  ans="Response Figure 8: six caudate sections covering the four spatial groups, whole section + ROI, cell class, microglia and astrocyte subtypes and one marker per subtype. KaroSpace interactive viewer offered. Corrected Methods paragraph for the Xenium subpopulation annotation quoted.",
  clean=["File numbering is swapped on disk: the spatial maps are Response_Figure_09_spatial_overview.* and the snRNA-seq vs Xenium figure is Response_Figure_08_* — the doc has them as 8 and 9."]),
 dict(rv="R1", lab="Major 8", title="Frequencies from 0 to 1: batch effect or biology?", st="amber", src=DOC, figs=[9], refs=[3],
  ask="What do the error bars in Fig. 2D represent? How were donor batch effects separated from biology?",
  ans="snRNA-seq and Xenium agree in the same donors (AR1 ρ 0.85, AR2 0.72, A0 0.83, MH-HSP 0.93, MH 0.75), also per region; putamen and caudate get the same group (UPR 5/5, Reactive 4/6, Homeostatic 23/25); 99/100 samples stable under bootstrap; technical variables do not predict group.",
  miss=["The error-bar question is not answered — the doc still has the note “The first part, the error bars and the range 0 to 1 are related to spatial analysis (Sergio)…”."]),
 dict(rv="R1", lab="Major 9", title="Covariate-aware differential expression", st="green", src=DOC, figs=[10],
  ask="Wilcoxon ignores donor, batch, age, sex, depth; use MAST with mixed models or pseudobulk with covariates.",
  ans="All DE redone per donor × region sample: edgeR pseudobulk and MAST with random intercept (age, sex, PMI, bank). PD vs control: pseudobulk 0 DEGs except 16 in putamen OPCs; MAST-RE 0–3 except caudate microglia (102); MAST without donor term 623–1,763 (inflation). Program groups vs Homeostatic: hundreds to thousands, also in cell types not used for grouping. Non-program PD donors look like controls; 85/102 MAST genes are program DEGs. Wilcoxon results replaced throughout."),
 dict(rv="R1", lab="Major 10", title="Disease stage, covariates and nigral loss", st="green", src=DOC, figs=[11], refs=[3, 5, 6],
  ask="Why does stage not correlate? Were covariates included? Use nigral neuron loss; discuss LB sparsity.",
  ans="Covariates in all DE; covariates do not predict groups; adjusted OR 5.2. Subpopulation identity explains more variance (5.4%) than batch (1.0%), LB stage (0.75%) or co-pathology (< 0.5%). LB/NFT Braak do not differ between snRNA or spatial groups and do not organise the Xenium representation. SN depigmentation (n = 30) higher in PD (FDR 0.006) but uncorrelated with any glial state; LB density likewise. LB-sparsity Discussion text quoted.",
  clean=["“[Supplementary Table X]” for duration/onset."]),
 dict(rv="R1", lab="Major 11", title="Subcluster criteria and benchmarking", st="amber", src="mixed", figs=[21, 22],
  ask="Criteria for subclusters (stability, separation, donor reproducibility)? Unbiased annotation and benchmark against public references.",
  ans="Original criteria stated. Silhouette (AR1/AR2 best, 0.21/0.20; context with major-class scores), subsampling stability (A0 0.79, AR1 0.64, others graded), held-out-donor F1 0.68–0.90 and donor presence, Hotspot module recovery (AUROC 0.85–0.93), and reference benchmark vs Martirosyan PD nigra (AR1↔astrocytes3, AR2↔astrocytes4, M1↔microglia0, DAM↔microglia4); Siletti does not resolve the states.",
  miss=["Response Figure 22 (Hotspot modules × subpopulations) has no file and no image in the doc — make it or point to Extended Data Fig. 3."]),
 dict(rv="R1", lab="Major 12", title="Validation in independent datasets", st="amber", src=DOC, figs=[12, 13, 27],
  ask="Validate beyond Fullard in more PD datasets (PMIDs 34919646, 35513515, 39475571); cite Kamath et al.",
  ans="Seven extra cohorts (Xu, Smajić, Kamath, Zhu, Wang, Martirosyan, Menon) + Fullard; Kamath cited (caudate libraries are controls only). Modules coherent in all datasets (z 4–330). UPR higher in PD in 15/16 comparisons (sign test p = 5 × 10⁻⁴); Reactive present but PD enrichment only partly reproduced. Menon (101 donors): UPR higher in PD everywhere (significant in SN), Reactive not; label transfer confirms. AD co-pathology does not explain the Reactive discrepancy.",
  miss=["Menon et al. still to be written into the Manuscript tab (Results, Methods, Discussion) — the answer says “[to be added to the Manuscript tab…]”.", "“new Extended Data Fig. X” and “Supplementary Table X” numbers."],
  clean=["A different file is also called Response Figure 27 on disk (response_figures/Response_Figure_27_deg_marker_overlap.*, made 2026-10-20); the doc's Response Figure 27 is Menon. Renumber one of them."]),
 dict(rv="R1", lab="Major 13", title="Mutual exclusivity, co-activation and power", st="green", src=DOC, figs=[14], refs=[13],
  ask="UPR and inflammation cross-talk; transient co-activation? Enough power with 2 control + 6 PD UPR-high donors?",
  ans="11 classification schemes, consensus 13 UPR / 16 Reactive / 67 Homeostatic (53/54 donors as before). PD enrichment OR 3.9 (FDR 0.034), adjusted 5.2; carried by Reactive (OR 8.4, p = 0.004), UPR alone OR 1.7 (p = 0.54) but supported across cohorts. Co-occurrence 0–1 vs 2.4–3.5 expected (n.s.); DEG sets nearly disjoint. Cannot exclude transient co-activation → “largely non-overlapping”; Discussion text with references quoted."),
 dict(rv="R1", lab="Major 14", title="Spatial organisation claim", st="green", src=DOC,
  ask="The claim that spatial organisation does not drive glial heterogeneity is surprising. How were snRNA-seq and spatial data integrated?",
  ans="Not integrated: independent modalities. Moran's I restricted to grey-matter glia and the 366 panel genes; scope of the claim narrowed in the revised text (quoted). Text-only point, no figure needed."),
 dict(rv="R1", lab="Major 15", title="Unbiased astrocyte–microglia correspondence", st="green", src="mixed", figs=[23, 24, 15], refs=[9],
  ask="MH-HSP ↔ AR1 and M1 ↔ AR2 rest on curated lists. Compare ranked gene lists + GO/pathway analysis.",
  ans="Four analyses: astro- and micro-based UPR calls agree (12/14); astro-defined UPR samples have 530–580 microglial DEGs; module co-variation beyond random sets; and ranked lists + GSEA without curated lists. MH-HSP is closest to AR1 (52/200 shared top genes, RRHO −log10 p 67; heat shock/chaperone sets). M1 closest to AR2 but not exclusively (shared activation axis). Donor-level effect sizes support the program correspondence. “Mirrored” → “resembled”."),
 dict(rv="R1", lab="Major 16", title="Cell–cell interactions", st="green", src=CL, figs=[25],
  ask="Interaction analysis only AR2–M1. Include more populations and compare PD vs control.",
  ans="LIANA on all 36 glial and non-neuronal subpopulations, PD vs control and by donor group; donor-level re-scoring with covariates: no PD vs control difference (lowest q = 0.13), 48 and 81 interactions differ in UPR-high and Reactive donors. Original AR2–M1 filter was inverted; corrected high-confidence pairs are SPP1–CD44 and HMGB1–TLR2; ED Fig. 7, Results and Methods corrected."),
 dict(rv="R1", lab="Major 17", title="Vascular and immune section", st="green", src=CL, figs=[26],
  ask="The section only describes clusters without further analysis.",
  ans="Abundance (lymphocytes up in PD putamen), spatial distance to vessels (macrophages more perivascular in PD, q = 0.007), donor-level DE (few PD vs control, hundreds in program groups; chaperones in UPR-high, TNF/IL-6/IFN-γ in Reactive), correlation with glial changes; interactions in R1.16."),
 dict(rv="R1", lab="Major 18", title="Premortem infections and DBS", st="green", src=DOC,
  ask="Infections/sepsis and deep brain stimulation history.",
  ans="Five donors with DBS or pallidotomy and five with infection/sepsis/pneumonia, now in Extended Data Table 1. Excluding either set keeps the enrichment (OR 4.3, p = 0.009). No figure needed.",
  clean=["Stray “ANA” line above the answer."]),
 dict(rv="R1", lab="Major 19", title="Discussion", st="green", src=DOC, refs=[13],
  ask="Compare with existing PD datasets; regions profiled and stages; drivers of multisystemic responses independent of PD pathology.",
  ans="Discussion expanded with the external cohorts, rostral putamen/caudate sampling, intermediate-stage cohort, and non-PD drivers (systemic inflammation, infections, ageing, medication)."),
 dict(rv="R1", lab="Major 20", title="Supplementary tables", st="green", src=CL,
  ask="72 unannotated Excel sheets in one file.",
  ans="One file per Extended Data Table (1–8, plus 9–11 new) with an index, a legend sheet per file and descriptive sheet names."),
 dict(rv="R1", lab="Major 21", title="Figure legibility", st="green", src=DOC,
  ask="Several panels are not legible.", ans="Export artefact; font sizes fixed per journal policy."),
 dict(rv="R1", lab="Minor 2", title="Consensus LB criteria", st="green", src=DOC,
  ask="Add the consensus LB disease category (PMID 33399945).", ans="Added per donor to Extended Data Table 1."),
 dict(rv="R1", lab="Minor 3", title="Donor age in Fig. 1A", st="green", src=DOC, refs=[2],
  ask="Include donor age in Fig. 1A.", ans="Age added to Fig. 1A and Extended Data Table 1."),
 dict(rv="R1", lab="Minor 4", title="Grey matter vs D1D2-rich region", st="amber", src=DOC,
  ask="Clarify “striatal grey matter” vs “D1D2-rich region”.",
  ans="Grey matter: abundant domain in all samples with D1 and D2 MSNs; D1D2-rich: rare domain at the grey-matter edge with interneurons and DRD1/DRD2 double-positive MSNs.",
  miss=["Line numbers (“LINES XX-XX”)."], clean=["Note “we have added a sentence regarding that”."]),
 dict(rv="R2", lab="Major 1", title="Genetic correlates (GBA1, LRRK2, SNCA)", st="green", src=CL,
  ask="Are genetic data available? If so, GBA1/LRRK2/SNCA carrier test across groups; if not, state as major limitation.",
  ans="Genetics only for the 21 UK-BB donors; no GBA1, LRRK2 G2019S or SNCA point-variant carriers, so no carrier test; other rare variants (PRKN R275W; VUS in LRRK2 L119P, TBK1, SETX, DNMT1, C19orf12, MAPT) without pattern; APOE ε4 not associated (p = 0.36). Stated as a major limitation incl. SNCA copy number not assessed. Details in the Genetic association summary tab.",
  clean=["Working notes “Find metadata if available” and “I’ve been checking the genetic reports…”."]),
 dict(rv="R2", lab="Major 2", title="UPR wording and HSPA5", st="green", src=CL, figs=[16],
  ask="UPR branch activation is post-translational; soften wording, add caveat, add HSPA5 to the branch analysis.",
  ans="“UPR/proteostatic stress-associated” wording; explicit methodological caveat (sXBP1 not resolvable in 3′ data); HSPA5 added: highest in AR1 (1.12), then M1 and DAM; MH-HSP moderate HSPA5 but highest HSPA1A → heat-shock-responsive rather than ER-UPR.",
  clean=["Working note “Check language and include HSPA5…”."]),
 dict(rv="R2", lab="Major 3", title="Neuronal context", st="red", src="none",
  ask="Do UPR-high and Reactive donors differ in MSN and cholinergic interneuron states? Analyse neurons by group or justify leaving them out.",
  ans="Only a placeholder: “[Pending – neuronal analysis stratified by donor group…]”. A draft neuron DEA by donor group exists in Drive (Neurons/patient_strat_neurons_dea.pdf).",
  miss=["Neuronal analysis (MSNs, cholinergic interneurons) by donor group, its figure and the answer text — or a justification for excluding neurons."]),
 dict(rv="R2", lab="Major 4a", title="Anticorrelation after technical regression", st="amber", src=CL, figs=[17], refs=[13],
  ask="Show that the UPR–Reactive anticorrelation in the multi-region atlas survives regression of technical covariates.",
  ans="After regressing UMIs, genes, PMI, RIN, bank and region: preserved in microglia (ρ = −0.26, p < 0.001), not in astrocytes (−0.02). Against random sets, programs separated in 7/8 datasets. Projection-free: 89–90% of UPR genes individually higher in PD; label transfer: AR1-like and MH-HSP-like cells up in PD. Astro m3 → m22 (only 27% of m3 measured).",
  miss=["Panel with the covariate-regressed correlation (“[panel to be added to Response Figure 17]”).", "AR1/AR2 and MH-HSP/M1 anticorrelation “[not shown in Response Figure 17]”."],
  clean=["Notes “We will show: …” and the two old images above the answer."]),
 dict(rv="R2", lab="Major 4b", title="'Brain-wide' claim", st="amber", src=CL, figs=[18], refs=[9],
  ask="Validate spatially in at least one more region with your own Xenium platform.",
  ans="No new Xenium region in the revision period; strengthened instead: within-donor consistency across 5 Fullard regions far above random sets (ρ 0.68–0.84 vs ≈ 0.4); putamen/caudate concordant. Only UPR is higher in PD in every region; claims revised (UPR brain-wide and PD-associated; Reactive brain-wide donor state) and framed as convergent evidence.",
  miss=["“[check tissue availability]” — confirm whether any extra-region tissue exists before finalising."]),
 dict(rv="R2", lab="Minor 1", title="DAM and donor group", st="green", src=CL, figs=[19],
  ask="State which donor group DAM are enriched in.",
  ans="DAM higher in UPR-high samples (median 24% vs 15%, p = 0.035), not Reactive (p = 0.61); M1 marks Reactive and MH-HSP marks UPR-high (p < 10⁻⁴).",
  clean=["Spanish working note “Chequear a que respuesta estaria asociado”."]),
 dict(rv="R2", lab="Minor 2", title="Subventricular zone cells", st="green", src=CL, refs=[19],
  ask="Is SVZC abundance altered in PD?",
  ans="SVZCs essentially caudate-restricted (12–17% vs ~1% of astrocytes); no PD vs control difference (p = 0.93 / 0.83); lower in Reactive samples (p = 0.002)."),
 dict(rv="R2", lab="Minor 3", title="Reference 50", st="red", src="none",
  ask="Reference 50 lists only a URL; complete all citations.", ans="Only the note “Check”.",
  miss=["Reply sentence and the fixed reference list."]),
 dict(rv="R2", lab="Minor 4", title="Sex bias", st="green", src=CL, refs=[3],
  ask="Text stresses a sex-specific UPR program while Limitations admit 16 F / 40 M prevents testing.",
  ans="8/9 PD UPR-high samples male, not significant given 72% male PD donors (p = 0.42); module-score schemes all-male (p = 0.013–0.026). Now “male-biased”, “only in males” removed, presented as hypothesis.",
  clean=["Working note “Check how to write it, add statistical test for ORA.”"]),
 dict(rv="R2", lab="Minor 5", title="Terminology and figure legibility", st="red", src="none",
  ask="Inconsistent UPR-high spelling; unexplained tables and modules; tiny/pixelated figures (Fig. 2B, Suppl. Fig. 6); missing data (Suppl. Fig. 5B, LB burden correlation).",
  ans="Only the word “UPR-high” in the doc.",
  miss=["Reply covering spelling standardisation, module/table explanations (can point to the R1.20 table reorganisation), figure resolution, and the missing Suppl. Fig. 5B data."]),
 dict(rv="R3", lab="Major 1", title="Neurons and the GloScope groups", st="amber", src=CL,
  ask="How did neurons contribute to the GloScope donor groups, and why are neurons not reported?",
  ans="GloScope representations used all grey-matter cells including neurons, so neurons contributed to the spatial groups; snRNA groups defined from astrocyte composition and validated in other glia.",
  miss=["Neuronal analysis by donor group (same gap as R2 Major 3)."]),
 dict(rv="R3", lab="Major 2", title="Formal test of PD/control imbalance", st="amber", src=CL, refs=[14, 3],
  ask="Formal tests with multiple-testing correction for the PD/control imbalance across the four donor groups.",
  ans="χ² p = 0.014; program vs Homeostatic OR 3.9 (p = 0.011, BH across 11 schemes FDR 0.034); GEE adjusted OR 5.2 (p = 0.018).",
  miss=["Equivalent test for the four spatial (GloScope) donor groups — the reviewer asked about these explicitly (“[Pending…]”)."],
  clean=["Numbers disagree with R1.13: here Reactive OR = 17 (p = 0.02) and UPR OR = 1.8 (p = 0.48); R1.13 says Reactive OR = 8.4 (p = 0.004) and UPR OR = 1.7 (p = 0.54). Harmonise.", "Working note “Add statistics”."]),
 dict(rv="R3", lab="Major 3", title="Multiple testing in composition", st="green", src=CL, figs=[20],
  ask="Were compositional Mann–Whitney p-values corrected across subpopulation × region tests?",
  ans="BH within population × region: AR1 up in putamen (0.029), MH down in both regions, PDAOPCs up in putamen, endothelial up in caudate survive; across all 56 tests none (min FDR 0.13). Correction family now stated.",
  clean=["Working note “Check statistics”."]),
 dict(rv="R3", lab="Major 4", title="Clinical meaning of the groups", st="green", src=CL, refs=[3, 5],
  ask="Groups not linked to duration, motor/cognitive scores, medication or prodromal features.",
  ans="No association with duration (p = 0.26), onset (0.14), LB Braak (0.72), NFT Braak (0.26), depigmentation (0.13); motor/cognitive scores, medication and prodromal data unavailable → limitation; biomarker studies proposed."),
 dict(rv="R3", lab="Minor a", title="Speculative statements", st="amber", src=CL,
  ask="Justify claims such as “elevated biosynthetic demands of active neuroinflammation”.",
  ans="Speculative sentences revised; M1 sentence reworded; SLC1A5 and SARS/LARS remain significant with MAST + donor random effect.",
  miss=["Reference for the rewritten M1 sentence (“[ref]”)."], clean=["Working note “Add references when need”."]),
 dict(rv="R3", lab="Minor b", title="KEGG “Parkinson's disease”", st="amber", src=CL,
  ask="KEGG PD is not a robust PD gene set and is neuron-centric.",
  ans="KEGG PD now described as mitochondrial/proteasomal/chaperone processes historically studied in PD; “directly link” statements removed.",
  miss=["Donor-level KEGG scoring instead of the cell-level one-vs-rest test (“[Pending…]”)."]),
 dict(rv="R3", lab="Minor c", title="Lymphocytes", st="green", src=CL, refs=[26],
  ask="Are lymphocytes more or less abundant in PD?",
  ans="More abundant in PD (0.28% vs 0.14%, p = 0.005; putamen p = 0.037, caudate 0.09), consistent with T-cell infiltration; text rephrased."),
 dict(rv="R3", lab="Minor d", title="IHC subset size", st="green", src=CL,
  ask="Number of donors with IHC measurements in the main text.",
  ans="14 donors (8 PD, 6 control) with quantitative LB density; added to text and Extended Data Table 1."),
 dict(rv="R3", lab="Minor e", title="Typo “his imbalance”", st="green", src=CL, ask="Typo on p. 16, line 510.", ans="Corrected."),
 dict(rv="R3", lab="Minor f", title="Age as covariate", st="green", src=CL, refs=[3],
  ask="Was age a covariate? Could age explain the donor groups? Methods do not mention covariates.",
  ans="Age, sex, PMI and bank in all DE models; age does not differ between groups (Kruskal–Wallis p = 0.67) and cannot predict them; Methods updated."),
 dict(rv="R3", lab="Minor g", title="Referencing interjection", st="red", src="none",
  ask="P30, line 909: a referencing interjection inside a word.", ans="No answer in the doc.",
  miss=["Fix the citation at line 909 and add “Corrected.”"]),
]


def img_b64(rel):
    """PNG as a data URI; very large images are downscaled to JPEG to keep the page below the size limit."""
    p = ROOT / rel
    for cand in [p] + ([FB / (Path(rel).stem.split("_")[0] + ".png")] if FB else []):
        try:
            raw = cand.read_bytes()
        except OSError:
            continue
        if len(raw) > 1_500_000:
            from PIL import Image
            im = Image.open(io.BytesIO(raw)).convert("RGB")
            im.thumbnail((2600, 2600))
            buf = io.BytesIO(); im.save(buf, "JPEG", quality=82)
            return "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode(), cand != p
        return "data:image/png;base64," + base64.b64encode(raw).decode(), cand != p
    return None, False


def esc(s): return html.escape(s, quote=True)


def path_row(label, val):
    if not val:
        return ""
    full = str(ROOT) + "/" + val if val.startswith(("revision", "sc_")) else val
    return (f'<div class="path"><span class="plabel">{label}</span><code>{esc(full)}</code>'
            f'<button type="button" class="copy" data-copy="{esc(full)}" aria-label="Copy path">Copy</button></div>')


def figure_html(f):
    src, fallback = img_b64(f["png"]) if f["png"] else (None, False)
    if src:
        img = (f'<button type="button" class="zoom" aria-label="Enlarge Response Figure {f["n"]}"><img loading="lazy" src="{src}" '
               f'alt="Response Figure {f["n"]}: {esc(f["cap"])}"></button>')
    elif f["png"]:
        img = '<div class="missing">PNG could not be read from the cluster filesystem; open the PDF.</div>'
    elif f["indoc"]:
        img = '<div class="missing" style="border-color:var(--line);color:var(--muted)">Made by hand; the image is in the Google Doc.</div>'
    else:
        img = '<div class="missing">No figure file yet.</div>'
    indoc = ('<span class="indoc">image inserted in doc</span>' if f["indoc"]
             else '<span class="indoc no">caption only in doc – image not inserted</span>')
    note = '<p class="note">Rendered from the PDF (PNG unreadable at build time).</p>' if fallback else ""
    return (f'<figure id="rf{f["n"]}"><div class="chips"><span class="rf">Response Figure {f["n"]}</span>{indoc}</div>{img}'
            f'<figcaption>{esc(f["cap"])}</figcaption>{note}<div class="paths">'
            + path_row("PNG", f["png"]) + path_row("PDF", f["pdf"]) + path_row("Panels", f["panels"])
            + path_row("Script", f["script"]) + path_row("Results", f["data"]) + "</div></figure>")


def todo(cls, head, items):
    return (f'<div class="todo {cls}"><b>{head}</b><ul>' + "".join(f"<li>{esc(i)}</li>" for i in items) + "</ul></div>") if items else ""


def build():
    nav, body = {"R1": [], "R2": [], "R3": []}, []
    names = {"R1": "Reviewer 1", "R2": "Reviewer 2", "R3": "Reviewer 3"}
    counts = {k: sum(c["st"] == k for c in C) for k in STATUS}
    cur = None
    for i, c in enumerate(C):
        rv, st, figs, refs = c["rv"], c["st"], c.get("figs", []), c.get("refs", [])
        aid = f"{rv.lower()}-{i}"
        if rv != cur:
            if cur: body.append("</section>")
            body.append(f'<section class="rev" id="{rv.lower()}"><h2>{names[rv]}</h2>')
            cur = rv
        nfig = sum(len(FIG[k]) for k in figs)
        nav[rv].append(f'<li data-s="{st}"><a href="#{aid}"><span class="dot {st}" aria-hidden="true"></span><span class="lab">{esc(c["lab"])}</span> {esc(c["title"])}'
                       f'{f" <span class=cnt>{nfig}</span>" if nfig else ""}</a></li>')
        refhtml = ('<p class="refs">See also: ' + ", ".join(f'<a href="#rf{r}">Response Figure {r}</a>' for r in refs) + "</p>") if refs else ""
        figs_html = "".join(figure_html(f) for k in figs for f in FIG[k])
        srccls = " claude" if c["src"] in (CL, "mixed") else ""
        body.append(
            f'<article id="{aid}" class="c st-{st}" data-s="{st}"><header><span class="lab">{rv} · {esc(c["lab"])}</span>'
            f'<span class="chips"><span class="src{srccls}">{SRC[c["src"]]}</span><span class="status"><span class="dot {st}" aria-hidden="true"></span>{STATUS[st]}</span></span></header>'
            f'<h3>{esc(c["title"])}</h3>'
            f'<dl><dt>Reviewer asked</dt><dd><p>{esc(c["ask"])}</p></dd><dt>Answer in doc</dt><dd class="found"><p>{esc(c["ans"])}</p></dd></dl>'
            + todo("miss", "Still missing", c.get("miss", [])) + todo("clean", "Cleanup in the doc", c.get("clean", []))
            + refhtml + (f'<div class="figs">{figs_html}</div>' if figs_html else "") + "</article>")
    body.append("</section>")
    navhtml = "".join(f'<p class="navrev"><a href="#{k.lower()}">{names[k]}</a></p><ol>{"".join(v)}</ol>' for k, v in nav.items())
    legend = ('<div class="summary" role="group" aria-label="Filter by status">'
              + "".join(f'<button type="button" data-f="{k}" aria-pressed="false"><span class="dot {k}"></span><span class="n">{counts[k]}</span> {STATUS[k]}</button>' for k in STATUS)
              + f'<button type="button" data-f="all" aria-pressed="false"><span class="n">{len(C)}</span> All comments</button></div>')
    tpl = (REV / "scripts" / "18_response_panels_template.html").read_text()
    return (tpl.replace("{{NAV}}", navhtml).replace("{{BODY}}", "".join(body)).replace("{{ROOT}}", esc(str(ROOT)))
            .replace("{{LEGEND}}", legend).replace("{{DATE}}", DOC_READ))


if __name__ == "__main__":
    out = REV / "reports" / "response_panels.html"
    out.write_text(build())
    print(out, out.stat().st_size / 1e6, "MB", {k: sum(c["st"] == k for c in C) for k in STATUS})
