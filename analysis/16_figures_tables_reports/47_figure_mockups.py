"""Mock-ups of the proposed reorganisation of the main and Extended Data figures (2026-10-28; v2 the same day:
old-vs-new comparisons moved to the response, stale panels flagged, layout follows the revised analyses).

Each figure is a 183 x 247 mm page laid out as boxes. Box kinds:
  rev   revision panel that already exists; the PDF is placed as vector content (fitted, aspect kept)
  orig  panel of the original submission kept as is (lives in the Illustrator files, not in this repository)
  redo  original panel that has to be regenerated (reason in the box)
  new   panel that does not exist yet (content in the box)
  stale revision panel that exists but is out of date (reason in the box); placed, to be redrawn
Outputs figures/mockups/<name>.{pdf,png} and one combined figures/mockups/figure_mockups.pdf.
Run with the deck_rev env (pymupdf): ENV=deck sbatch -J s47_mock slurm/run_py.sbatch analysis/16_figures_tables_reports/47_figure_mockups.py
"""
import subprocess
from pathlib import Path
import fitz

REV = Path(__file__).resolve().parents[2]
FIG = REV / "figures"
OUT = FIG / "mockups"; OUT.mkdir(parents=True, exist_ok=True)
ARIAL, ARIAL_B = REV / "envs" / "fonts" / "Arial.ttf", REV / "envs" / "fonts" / "Arial_Bold.ttf"
MM = 72 / 25.4
W, H, TOP, FOOT = 183, 247, 9, 9       # page (mm), title band, key band
STYLE = {   # frame colour, fill, dashed, key text
    "rev": ((0.25, 0.45, 0.85), None, False, "existing revision panel (placed)"),
    "orig": ((0.55, 0.55, 0.55), (0.93, 0.93, 0.93), False, "original panel, unchanged"),
    "redo": ((0.90, 0.50, 0.05), (1.0, 0.94, 0.85), False, "original panel to regenerate"),
    "new": ((0.85, 0.15, 0.15), (1.0, 0.92, 0.92), True, "new panel, to build"),
    "stale": ((0.90, 0.50, 0.05), None, True, "revision panel, redraw before use"),
}


def P(letter, x, y, w, h, kind, label="", src=None, clip=None):
    """x, y, w, h in mm from the top left of the panel area; clip = fractions (x0, y0, x1, y1) of the source page."""
    return dict(letter=letter, x=x, y=y, w=w, h=h, kind=kind, label=label, src=src, clip=clip)


R = "10_report/"
# Reasons for "stale" (existing revision panel that must be redrawn before it is used)
PRE_FIX = "dated 20 Oct, before the 21 Oct counts fix (step 38: astrocyte/oligodendrocyte/EpC counts); re-run and redraw"
FIGS = {
    "Fig1": ("Figure 1. Study design, cellular atlas and tissue domains", [
        P("A", 0, 0, 183, 40, "redo", "Study design. Harmonised ages at death (metadata v3); donor codes if donors are listed"),
        P("B", 0, 42, 110, 58, "rev", "", "49_fig1bc/F50_fig1b_B_log.pdf"),
        P("C", 112, 42, 71, 58, "rev", "", "49_fig1bc/F51_fig1c_dotplot.pdf"),
        P("D", 0, 102, 183, 34, "rev", "", "48_fig1d/F49_fig1d_A_original_layout.pdf"),
        P("E", 0, 138, 90, 45, "orig", "Xenium composition per sample (donor codes)"),
        P("F", 92, 138, 91, 70, "rev", "", "50_fig1fgh/F54_fig1f_spatial.pdf"),
        P("G", 0, 185, 90, 40, "rev", "", "50_fig1fgh/F52_fig1g_B_grouped.pdf"),
        P("H", 92, 210, 91, 37, "rev", "", "50_fig1fgh/F53_fig1h_A_stacked.pdf"),
    ]),
    "Fig2": ("Figure 2. Astrocyte states and their PD-associated changes", [
        P("A", 0, 0, 183, 40, "orig", "UMAP, region distribution, top-5 marker heatmap"),
        P("B", 0, 42, 110, 66, "orig", "Representative Xenium sample: domains / astrocyte subtypes (enlarged, R3)"),
        P("C", 112, 42, 71, 32, "orig", "Subtypes per domain"),
        P("D", 112, 76, 71, 32, "orig", "Subtypes per condition (GM), Pu / CN; legend states the error bars (R1.8)"),
        P("E", 0, 110, 183, 36, "orig", "Hotspot modules per subtype"),
        P("F", 0, 148, 60, 64, "redo", "Composition PD vs control, Pu and CN (old river plots): CLR + MWU with BH q "
          "(step 08); only AR1 survives BH in astrocytes"),
        P("G", 62, 148, 121, 31, "rev", "", "35_fig2_3_panels/F2FG_overlap_Astrocytes_Putamen.pdf"),
        P("", 62, 181, 121, 31, "rev", "", "35_fig2_3_panels/F2FG_overlap_Astrocytes_Caudate.pdf"),
        P("H", 0, 214, 183, 33, "rev", "", "35_fig2_3_panels/F2H_dotplot_astrocytes.pdf"),
    ]),
    "Fig3": ("Figure 3. Microglial states and their PD-associated changes", [
        P("A", 0, 0, 183, 40, "orig", "UMAP, region distribution, top-5 marker heatmap"),
        P("B", 0, 42, 110, 66, "orig", "Representative Xenium sample: domains / microglia subtypes (enlarged)"),
        P("C", 112, 42, 71, 32, "orig", "Subtypes per domain"),
        P("D", 112, 76, 71, 32, "orig", "Subtypes per condition (GM), Pu / CN; error bars in legend"),
        P("E", 0, 110, 183, 36, "orig", "Hotspot modules per subtype"),
        P("F", 0, 148, 60, 64, "redo", "Composition PD vs control, Pu and CN: CLR + MWU with BH q (step 08); "
          "MH (Pu) survives BH"),
        P("G", 62, 148, 121, 31, "rev", "", "35_fig2_3_panels/F2FG_overlap_Microglia_Putamen.pdf"),
        P("", 62, 181, 121, 31, "rev", "", "35_fig2_3_panels/F2FG_overlap_Microglia_Caudate.pdf"),
        P("H", 0, 214, 183, 33, "rev", "", "35_fig2_3_panels/F3H_dotplot_microglia.pdf"),
    ]),
    "Fig4": ("Figure 4. Two donor programs, recovered with two technologies", [
        P("A", 0, 0, 70, 48, "orig", "Xenium GloScope map of GM samples, coloured by spatial donor group"),
        P("B", 72, 0, 44, 48, "rev", "", "53_fig4bef/F57_fig4b_spatial_groups.pdf"),
        P("C", 118, 0, 65, 48, "orig", "Correlation of subtype abundances (GM)"),
        P("D", 0, 50, 183, 46, "orig", "Xenium subtype composition per sample (donor codes)"),
        P("E", 0, 98, 62, 56, "rev", "", "53_fig4bef/F58_fig4e_consensus.pdf"),
        P("F", 64, 98, 119, 64, "rev", "", "53_fig4bef/F59_fig4f_composition.pdf"),
        P("G", 0, 164, 120, 42, "rev", "", R + "F06_snrna_vs_xenium_frequencies.pdf"),
        P("", 122, 164, 61, 42, "rev", "", "40_upr_reactive_covariates/F43_xenium_region_concordance.pdf"),
        P("H", 0, 208, 119, 39, "orig", "Top DEGs per spatial donor group (old 4C)"),
        P("I", 121, 208, 62, 39, "rev", "", "30_classification/F33_pd_enrichment_by_group.pdf"),
    ]),
    "Fig5": ("Figure 5. Program-specific transcriptional responses shared by astrocytes and microglia", [
        P("A", 0, 0, 60, 76, "rev", "", "58_fig5abc/F65_fig5a_deg_counts_nonneuronal.pdf"),
        P("", 0, 77, 60, 70, "rev", "", "58_fig5abc/F65_fig5a_deg_counts_neurons.pdf"),
        P("B", 62, 0, 121, 118, "rev", "", "58_fig5abc/F66_fig5b_venn_go.pdf"),
        P("C", 0, 150, 55, 95, "rev", "", "58_fig5abc/F67_fig5c_upset_PD.pdf"),
        P("", 57, 150, 63, 95, "rev", "", "58_fig5abc/F67_fig5c_upset_UPR.pdf"),
        P("", 120, 150, 63, 95, "rev", "", "58_fig5abc/F67_fig5c_upset_Reactive.pdf"),
        # D (astrocyte-microglia programme correlation) and E (MOFAcell) moved to ED11 to make room for the PD rows
        # of the neurons and the PD UpSet; F (multicellular coupling across cohorts) moved to ED10 G
    ]),
    "Fig6": ("Figure 6. The programs across pathology stage, brain regions and cohorts (old Fig. 5 rebuilt)", [
        P("A", 0, 0, 60, 44, "rev", "", "19_braak/F23c_fig6a_lb_braak_pd_vs_control.pdf"),
        P("B", 62, 0, 121, 44, "rev", "", "52_fig6bc/F55_fig6b_braak_clr.pdf"),
        P("C", 0, 46, 50, 38, "rev", "", "52_fig6bc/F56_fig6c_multiregion_schematic.pdf"),
        P("D", 52, 46, 131, 38, "orig", "UMAPs: disease, UPR, Reactive/M1 (old 5D)"),
        P("E", 0, 86, 183, 42, "rev", "",
          R + "F21_fullard_regions_pd_and_donor_consistency.pdf", (0, 0, 1, 0.5)),
        P("F", 0, 130, 91, 72, "rev", "", "54_fig6f/F60_fig6f_fullard_donor_heatmap.pdf"),
        P("", 92, 130, 91, 72, "rev", "", "54_fig6f/F61_fig6f_menon_donor_heatmap.pdf"),
        P("", 94, 204, 89, 43, "rev", "", R + "F22_fullard_region_consistency_vs_random.pdf"),
        P("G", 0, 204, 92, 43, "rev", "", "40_upr_reactive_covariates/F42_separation_after_covariates.pdf"),
    ]),
    "ED1": ("Extended Data Fig. 1. Cohort and quality control", [
        P("A", 0, 0, 183, 110, "orig", "QC filtering per subject (old ED1A; donor codes)"),
        P("B", 0, 112, 90, 70, "rev", "", R + "F01_age_by_condition.pdf"),
    ]),
    "ED2": ("Extended Data Fig. 2. Xenium characterisation and panel sufficiency", [
        P("A-F", 0, 0, 183, 130, "orig", "Old ED2 A-F (UMAPs, dot plots of cell types and subpopulations)"),
        P("G", 0, 132, 183, 115, "rev", "", "26_panel_sufficiency/F32_panel_sufficiency.pdf"),
    ]),
    "ED3": ("Extended Data Fig. 3. Gene modules (Xenium and snRNA-seq)", [
        P("A-C", 0, 0, 183, 70, "orig", "Old ED3 A-C (Xenium Hotspot modules, overlap with snRNA-seq modules)"),
        P("D", 0, 72, 92, 78, "rev", "", "56_ed3d/F62_ed3d_xenium_modules_pd_vs_control.pdf"),
        P("E", 0, 152, 183, 95, "rev", "", "02_cell_scores/F36_hotspot_modules.pdf"),
    ]),
    "ED4": ("Extended Data Fig. 4. Robustness of the subpopulations and spatial maps", [
        P("A", 0, 0, 183, 70, "rev", "", "29_annotation_benchmark/F35_annotation_benchmark.pdf"),
        P("B", 0, 72, 120, 50, "rev", "", "29_annotation_benchmark/F37_external_benchmark.pdf"),
        P("C", 122, 72, 61, 50, "orig", "Moran's I, astrocytes (old 2I) and microglia (old 3I)"),
        P("D", 0, 124, 183, 123, "rev", "", "27_spatial_multipanel/A_one_per_group_best.pdf", (0, 0, 1, 0.5)),
    ]),
    "ED5": ("Extended Data Fig. 5. Proteostasis genes, the AR1-MH-HSP similarity and the ventricular niche", [
        P("A", 0, 0, 183, 55, "rev", "", "09_upr_branch/F41_upr_dotplot_subpopulations.pdf"),
        P("B", 0, 57, 120, 85, "rev", "", "30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists.pdf",
          (0, 0, 1, 0.66)),
        P("C", 122, 57, 61, 40, "rev", "", "43_kegg_pd/F46_kegg_pd.pdf"),
        P("D", 122, 99, 61, 43, "redo", "KEGG PD score by consensus donor x region group (moved from old 2F-G/3F-G; "
          "OXPHOS-driven, step 43)"),
        P("E", 0, 144, 183, 42, "rev", "", "21_ventricle/F27_ventricle_niche.pdf"),
        P("F", 0, 188, 92, 59, "rev", "", "41_svzc/F44_svzc.pdf"),
        P("G", 94, 188, 89, 59, "rev", "", "30_astro_microglia_unbiased/Response_Figure_24_astro_microglia_pathways.pdf"),
    ]),
    "ED6": ("Extended Data Fig. 6. Vascular and immune cells", [
        P("A", 0, 0, 90, 74, "rev", "", "57_ed6/F63_ed6_vascular_subtypes.pdf"),
        P("B", 92, 0, 91, 74, "rev", "", "57_ed6/F64_ed6_lymphocyte_subtypes.pdf"),
        P("C", 0, 76, 183, 171, "rev", "", "32_vascular_immune/Response_Figure_26_vascular_immune.pdf"),
    ]),
    "ED7": ("Extended Data Fig. 7. Donor stratification: schemes, robustness and neurons", [
        P("A-C", 0, 0, 90, 60, "orig", "Old ED5 A-C (Xenium sample UMAP, Gini, WM composition)"),
        P("D-F", 92, 0, 91, 60, "redo", "Old ED5 D-F (snRNA-seq CV, correlation, composition): consensus groups, codes"),
        P("G", 0, 62, 90, 80, "rev", "", "30_classification/F34_classification_schemes.pdf"),
        P("H", 92, 62, 91, 40, "rev", "", "03_classification/units_x_schemes_heatmap.pdf"),
        P("I", 92, 104, 91, 38, "rev", "", R + "F04_region_and_celltype_concordance.pdf"),
        P("J", 0, 144, 80, 103, "rev", "", "44_xenium_neurons/F48_xenium_neurons.pdf"),
        P("K", 82, 144, 101, 103, "rev", "", R + "F03_pd_enrichment_forest.pdf"),
    ]),
    "ED8": ("Extended Data Fig. 8. Covariates and neuropathology", [
        P("A", 0, 0, 183, 44, "rev", "",
          R + "F14_covariates_do_not_explain_groups.pdf"),
        P("B", 0, 46, 80, 46, "rev", "",
          "19_braak/F24_xenium_sources_of_variation_v2.pdf"),
        P("C", 82, 46, 101, 46, "rev", "", "24_braak_stage/F31_braak_stage_contrasts.pdf", (0, 0.27, 1, 0.6)),
        P("D", 0, 94, 183, 40, "rev", "", "20_amyloid/F25_thal_by_group.pdf"),
        P("E", 0, 136, 183, 50, "rev", "", "20_amyloid/F30_amyloid_vs_reactive_genes.pdf"),
        P("F", 0, 188, 183, 42, "rev", "", "35_th/F37_nigral_pathology_panels.pdf"),
    ]),
    "ED9": ("Extended Data Fig. 9. Differential expression, regulation and communication", [
        P("A", 0, 0, 75, 55, "rev", "",
          R + "F15_pd_vs_control_dilution.pdf", (0, 0, 0.5, 1)),
        P("B", 77, 0, 106, 55, "rev", "", R + "F07_de_counts.pdf"),
        P("C", 0, 57, 45, 50, "rev", "", "28_fig4_de/F33h_go_Astrocytes.pdf"),
        P("", 46, 57, 45, 50, "rev", "", "28_fig4_de/F33h_go_Microglia.pdf"),
        P("", 92, 57, 45, 50, "rev", "", "28_fig4_de/F33h_go_Oligodendrocytes.pdf"),
        P("", 138, 57, 45, 50, "rev", "", "28_fig4_de/F33h_go_OPCs.pdf"),
        P("D", 0, 109, 90, 60, "orig", "SCENIC regulons (old ED7A; not revised; the text cites it as 'ED Fig. 4')"),
        P("E", 92, 109, 91, 80, "rev", "", "31_cell_communication/Response_Figure_25_cell_communication.pdf",
          (0, 0.5, 1, 1)),
        P("F", 0, 171, 90, 76, "rev", "", R + "F11_composition_volcano.pdf"),
        P("G", 92, 191, 91, 56, "rev", "", "28_fig4_de/F34a_deg_counts_edger.pdf"),
    ]),
    "ED10": ("Extended Data Fig. 10. Validation in the multi-region atlas and further cohorts", [
        # rows shrunk (A–F at ~75–80 % of their previous height) to fit G, moved from Fig. 5 F
        P("A", 0, 0, 183, 38, "rev", "",
          R + "F16_fullard_projection_robustness.pdf"),
        P("B", 0, 40, 90, 38, "rev", "", R + "F17b_module_consistency_Astrocytes_measured_genes.pdf"),
        P("", 92, 40, 91, 38, "rev", "", R + "F17b_module_consistency_Microglia_measured_genes.pdf"),
        P("C", 0, 80, 110, 50, "rev", "", "34_integrated/F19_reproducibility_scorecard.pdf"),
        # D, E moved from Fig. 6 (old 6I, 6H) to make room for the Fullard + Menon donor heatmaps (6F)
        P("D", 112, 80, 71, 50, "rev", "", "30_menon2026/Response_Figure_27_menon2026.pdf", (0, 0, 0.37, 1)),
        P("E", 0, 132, 92, 53, "rev", "", "34_integrated/Fig_B_region_celltype_forest.pdf"),
        P("F", 94, 132, 89, 53, "rev", "", "30_menon2026/Response_Figure_27_menon2026.pdf", (0.37, 0, 1, 1)),
        P("G", 0, 187, 183, 60, "rev", "", "34_integrated/F20_multicellular_coupling.pdf"),
    ]),
    "ED11": ("Extended Data Fig. 11. Neuronal programme overlap and astrocyte-microglia coupling", [
        P("A", 0, 0, 183, 118, "rev", "", "58_fig5abc/F66_fig5b_venn_go_neurons.pdf"),
        P("B", 0, 120, 88, 51, "rev", "", "30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists.pdf",
          (0.505, 0.66, 1, 1)),
        P("C", 90, 120, 93, 51, "rev", "", "36_mofacell/F39_mofacell.pdf", (0, 0, 0.56, 0.47)),
        # D: GO BP dot plots of the neuronal Venn categories (as the glial ones in ED9 C)
        P("D", 0, 173, 61, 36, "rev", "", "58_fig5abc/F68_go_neurons_MSN-M.pdf"),
        P("", 61, 173, 61, 36, "rev", "", "58_fig5abc/F68_go_neurons_MSN-S.pdf"),
        P("", 122, 173, 61, 36, "rev", "", "58_fig5abc/F68_go_neurons_SST-GRIK3.pdf"),
        P("", 0, 210, 61, 36, "rev", "", "58_fig5abc/F68_go_neurons_SST-NPY.pdf"),
        P("", 61, 210, 61, 36, "rev", "", "58_fig5abc/F68_go_neurons_PTHLH.pdf"),
        P("", 122, 210, 61, 36, "rev", "", "58_fig5abc/F68_go_neurons_PVALB.pdf"),
    ]),
}

# Outputs kept for the point-by-point response only (no manuscript panel), with the reason.
RESPONSE_ONLY = [
    ("13_pd_vs_control/F15b_fate_original_degs_mast", "old Wilcoxon DEGs re-tested with MAST: compares versions"),
    ("10_report/F15 (right half)", "fate of the Wilcoxon DEGs: compares versions"),
    ("19_braak/F23_braak_columns_v2", "legacy 'Braak Stage' vs LBD/NFT Braak: metadata audit"),
    ("03_classification/S1_threshold_grid_group_sizes", "threshold sensitivity of the old 10% rule"),
    ("28_batch_checks/F28_batch_vs_donor; 34_integrated/Fig_H_bank_this_study", "batch / brain-bank audit"),
    ("10_report/F05", "covariate audit superseded by F14 (ED8A)"),
    ("10_report/F10, F13; 20_amyloid/F26; 06_external/upr_vs_reactive_*", "superseded versions"),
    ("10_report/F18_reactive_deep_dive; 34_integrated/Fig_D-G", "exploration of why Reactive replicates less"),
    ("39_genetics/F40", "0 carriers among 21 genotyped donors; unpublished data (R2.1)"),
    ("42_sex_upr/F45", "sex vs UPR: null in both directions (R2 minor 4)"),
    ("46_menon_clinical/F47", "clinical scores: all FDR >= 0.15 (R2, R3)"),
    ("35_th/F36, F38", "TH vs glia: all q > 0.3; pathway hints only (R1.10); F37 kept in ED8F"),
    ("reports/oligo_counts_audit.md", "counts-layer audit: methods / response"),
    ("27_spatial_multipanel B-E; 48_fig1d B-D; 50_fig1fgh alternates", "layout alternatives, not results"),
]


def place(page, b):
    x0, y0 = b["x"] * MM, (TOP + b["y"]) * MM
    box = fitz.Rect(x0, y0, x0 + b["w"] * MM, y0 + b["h"] * MM)
    col, fill, dashed, _ = STYLE[b["kind"]]
    if b["kind"] in ("rev", "stale"):
        src = fitz.open(FIG / b["src"]); sp = src[0].rect
        c = b["clip"] or (0, 0, 1, 1)
        clip = fitz.Rect(sp.x0 + c[0] * sp.width, sp.y0 + c[1] * sp.height, sp.x0 + c[2] * sp.width, sp.y0 + c[3] * sp.height)
        inner = box + (1.5, 1.5, -1.5, -1.5)
        s = min(inner.width / clip.width, inner.height / clip.height)
        w, h = clip.width * s, clip.height * s
        tgt = fitz.Rect(inner.x0, inner.y0, inner.x0 + w, inner.y0 + h)
        page.show_pdf_page(tgt, src, 0, clip=clip)
        page.draw_rect(box, color=col, width=0.5 if b["kind"] == "rev" else 1.0,
                       dashes="[3 2] 0" if b["kind"] == "stale" else None)
        if b["kind"] == "stale":
            r = fitz.Rect(box.x0 + 12, box.y0 + 1.5, box.x1 - 2, box.y0 + 20)
            page.draw_rect(r, color=None, fill=(1.0, 0.94, 0.85), fill_opacity=0.9)
            page.insert_textbox(r + (2, 1, -1, 0), "REDRAW: " + b["label"], fontname="Arial", fontsize=5.5,
                                color=(0.6, 0.25, 0.0))
        page.insert_text((box.x1 - 2 - 4.2 * len(Path(b["src"]).stem) * 0.5, box.y1 - 1.5), Path(b["src"]).stem,
                         fontname="Arial", fontsize=4.2, color=col)
    else:
        page.draw_rect(box, color=col, fill=fill, width=0.8, dashes="[3 2] 0" if dashed else None)
        tag = {"orig": "ORIGINAL", "redo": "REGENERATE", "new": "NEW"}[b["kind"]]
        page.insert_textbox(box + (6, 4, -4, -2), f"{tag}\n{b['label']}", fontname="Arial", fontsize=6.5,
                            color=(0.15, 0.15, 0.15), align=fitz.TEXT_ALIGN_LEFT)
    if b["letter"]:
        page.insert_text((box.x0 + 1.2, box.y0 + 8), b["letter"], fontname="ArialB", fontsize=9)


def draw(name, title, boxes):
    doc = fitz.open(); page = doc.new_page(width=W * MM, height=(TOP + H + FOOT) * MM)
    page.insert_font(fontname="Arial", fontfile=str(ARIAL)); page.insert_font(fontname="ArialB", fontfile=str(ARIAL_B))
    page.insert_text((2, 6 * MM), title, fontname="ArialB", fontsize=8)
    for b in boxes:
        place(page, b)
    x = 2
    for k, (col, fill, dashed, txt) in STYLE.items():
        y = (TOP + H + 3) * MM
        page.draw_rect(fitz.Rect(x, y, x + 10, y + 6), color=col, fill=fill, width=0.8, dashes="[2 1] 0" if dashed else None)
        page.insert_text((x + 13, y + 5.5), txt, fontname="Arial", fontsize=6)
        x += 13 + fitz.get_text_length(txt, fontsize=6) + 14
    pdf = OUT / f"{name}.pdf"
    doc.save(pdf, garbage=3, deflate=True)
    subprocess.run(["gs", "-q", "-sDEVICE=png16m", "-r200", "-o", str(pdf.with_suffix(".png")), str(pdf)], check=False)
    return pdf


def response_only_page():
    doc = fitz.open(); page = doc.new_page(width=W * MM, height=(TOP + H + FOOT) * MM)
    page.insert_font(fontname="Arial", fontfile=str(ARIAL)); page.insert_font(fontname="ArialB", fontfile=str(ARIAL_B))
    page.insert_text((2, 6 * MM), "Not in the figures: kept for the point-by-point response only", fontname="ArialB",
                     fontsize=8)
    y = (TOP + 4) * MM
    for f, why in RESPONSE_ONLY:
        page.insert_text((6, y), f, fontname="ArialB", fontsize=6.5)
        page.insert_text((14, y + 9), why, fontname="Arial", fontsize=6.5, color=(0.3, 0.3, 0.3))
        y += 24
    pdf = OUT / "response_only.pdf"
    doc.save(pdf, garbage=3, deflate=True)
    subprocess.run(["gs", "-q", "-sDEVICE=png16m", "-r200", "-o", str(pdf.with_suffix(".png")), str(pdf)], check=False)
    return pdf


if __name__ == "__main__":
    allpdf = fitz.open()
    for name, (title, boxes) in FIGS.items():
        allpdf.insert_pdf(fitz.open(draw(name, title, boxes)))
        print(name, flush=True)
    allpdf.insert_pdf(fitz.open(response_only_page()))
    allpdf.save(OUT / "figure_mockups.pdf", garbage=3, deflate=True)
