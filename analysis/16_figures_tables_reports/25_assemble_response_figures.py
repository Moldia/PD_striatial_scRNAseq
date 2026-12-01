"""Assemble the Response Figures (Google Doc numbering) from the panel PDFs, one editable PDF per figure.

The panel files are left untouched. Each source page is placed as vector content (text stays text, fonts embedded),
optionally clipped to a region. Panel letters are continuous across the figure and set as uppercase Arial (regular, not
bold; 2026-10-27):
lowercase letters already in a panel ("a  Title") are replaced in place (``relabel``; "" drops a letter), and panels
without letters get one at the top left of the block or at a given position (``add``).
The SPEC below is the single place to change numbering, order or composition. Numbers follow the order of first
appearance in the point-by-point response (Google Doc; renumbered 2026-10-20; 21–27 → 19–25 on 2026-10-21 after Response Figures 18–20 were merged; 21–25 → 22–26 on 2026-10-22 when the R2.1 genetics figure became 21; 26 → 28 on 2026-10-25 when the R2 minor 2 SVZC figure became 26 and the R2 minor 4 sex figure became 27; 28–29 → 29–31 on 2026-10-26 when the R3 major 1 neuron figure became 28 and the clinical-meaning figure, cited before KEGG, became 30); Response Figure 1 (metadata assembly) is made by hand
and not assembled here.
Outputs figures/response_figures/Response_Figure_NN_<name>.{pdf,png}
Run with the deck_rev env (pymupdf): ENV=deck sbatch -J s25_rf slurm/run_py.sbatch analysis/16_figures_tables_reports/25_assemble_response_figures.py
"""
import re
import subprocess
from pathlib import Path
import fitz

REV = Path(__file__).resolve().parents[2]
FIG = REV / "figures"
OUT = FIG / "response_figures"; OUT.mkdir(parents=True, exist_ok=True)
ARIAL = REV / "envs" / "fonts" / "Arial.ttf"
MIN_FONT = 5   # smallest font size (pt) allowed in an assembled figure; smaller text is reported
MARGIN, ROW_GAP, LETTER_SIZE = 12, 14, 11
R = "10_report/"


def B(f, clip=None, relabel=None, add=None):
    """f: path under figures/; clip: (x0, y0, x1, y1) in source points; relabel: {old: new}; add: [(letter, x, y)]
    with x, y as fractions of the (clipped) block, or a single letter placed at the top left."""
    if isinstance(add, str):
        add = [(add, 0, 0)]
    return dict(f=f, clip=clip, relabel=relabel or {}, add=add or [])


SPEC = {
    "02_age_by_condition": [[B(R + "F01_age_by_condition.pdf")]],
    "03_covariates_do_not_explain_groups": [
        [B(R + "F14_covariates_do_not_explain_groups.pdf", clip=(0, 0, 960, None), relabel=dict(a="A", b="B", c="C"))]],
    "04_amyloid_copathology": [
        [B("20_amyloid/F25_thal_by_group.pdf", clip=(0, 0, 435, None), relabel=dict(a="A", b="B")),
         B("20_amyloid/F25_thal_by_group.pdf", clip=(645, 0, None, None), relabel=dict(d="C", e=""))],
        [B("20_amyloid/F28_amyloid_volcano.pdf", add="D")],
        [B("20_amyloid/F29_amyloid_gsea.pdf", add="E")],
        [B("20_amyloid/F30_amyloid_vs_reactive_genes.pdf", relabel=dict(a="F", b="", c="G"))]],
    "07_xenium_panel_sufficiency": [
        [B("26_panel_sufficiency/F32_panel_sufficiency.pdf", relabel={k: k.upper() for k in "abcdefg"})]],
    "09_snrna_vs_xenium_and_concordance": [
        [B("63_xenium_snrna_frequency/F63_xenium_snrna_frequency_spearman.pdf", relabel=dict(a="A", b="B"))],
        [B(R + "F04_region_and_celltype_concordance.pdf", add="C")]],
    "08_spatial_overview": [
        [B("27_spatial_multipanel/A_one_per_group_best.pdf")]],
    "10_de_counts_and_dilution": [
        [B(R + "F07_de_counts.pdf", add="A"), B("13_pd_vs_control/F15b_fate_original_degs_mast.pdf", add="B")],
        [B("35_fig2_3_panels/F2FG_overlap_Astrocytes_Putamen.pdf", add="C"), B("35_fig2_3_panels/F2FG_overlap_Astrocytes_Caudate.pdf"),
         B("35_fig2_3_panels/F2FG_overlap_Microglia_Putamen.pdf"), B("35_fig2_3_panels/F2FG_overlap_Microglia_Caudate.pdf")],
        [B("35_fig2_3_panels/F2H_dotplot_astrocytes.pdf"), B("28_fig4_de/F33g_deg_counts.pdf")],
        [B("35_fig2_3_panels/F3H_dotplot_microglia.pdf")]],   # own row: scaled to the row height its text fell below 5 pt
    "14_module_consistency": [
        [B(R + "F17_module_consistency_Astrocytes.pdf", add="A")],
        [B(R + "F17_module_consistency_Microglia.pdf", add="B")]],
    "14_module_consistency_measured_genes": [   # alternative to 14: genes not measured in a dataset omitted (2026-10-27)
        [B(R + "F17b_module_consistency_Astrocytes_measured_genes.pdf", add="A")],
        [B(R + "F17b_module_consistency_Microglia_measured_genes.pdf", add="B")]],
    "15_reproducibility": [
        [B(R + "F19_reproducibility_scorecard.pdf", add="A")],
        [B(R + "F18_reactive_deep_dive.pdf", add="B")]],
    "17_classification_robustness": [
        [B("30_classification/F33_pd_enrichment_by_group.pdf", add="A")],
        [B("30_classification/F34_classification_schemes.pdf", add="B")],
        [B("03_classification/units_x_schemes_heatmap.pdf", add="C")],
        [B(R + "F08_upr_vs_reactive_logfc.pdf", add="D")]],
    "21_genetics_carriers": [[B("39_genetics/F40_genetics_carriers.pdf")]],   # R2.1 (2026-10-22)
    "22_upr_branch_hspa5": [   # R2.2: all glial subpopulations + all populations (09b, 2026-10-22); A = ED Fig. 7C
        [B("09_upr_branch/F41_upr_dotplot_subpopulations.pdf", add="A")],
        [B("09_upr_branch/F41_upr_dotplot_populations.pdf", add="B")]],
    "16_menon2026": [[B("30_menon2026/Response_Figure_27_menon2026.pdf")]],
    "23_projection_free_validation": [
        [B(R + "F16_fullard_projection_robustness.pdf", relabel=dict(a="A", b="B", c="C", d="D"))],
        [B("40_upr_reactive_covariates/F42_separation_after_covariates.pdf", add="E")]],   # R2.4a (2026-10-22)
    "24_multiregion_atlas": [
        [B(R + "F21_fullard_regions_pd_and_donor_consistency.pdf", add=[("A", 0, 0.05), ("B", 0, 0.5)])],
        [B(R + "F22_fullard_region_consistency_vs_random.pdf", add="C"), B("40_upr_reactive_covariates/F43_xenium_region_concordance.pdf", add="D")],
        [B("34_integrated/Fig_B_region_celltype_forest.pdf", add="E")]],   # R2.4b: D Xenium caudate vs putamen, E region-class forest (2026-10-22)
    "25_states_by_group": [[B(R + "F12_states_by_group.pdf")]],
    "26_svzc": [[B("41_svzc/F44_svzc.pdf")]],   # R2 minor 2 (2026-10-25)
    "27_sex_upr": [[B("42_sex_upr/F45_sex_upr.pdf", add=[("A", 0, 0), ("B", 0.6, 0), ("C", 0.2, 0.5)])]],   # R2 minor 4, sex (2026-10-25)
    "28_xenium_neurons": [[B("44_xenium_neurons/F48_xenium_neurons.pdf")]],   # R3 major 1, neurons (2026-10-26)
    "29_composition_volcano": [[B(R + "F11_composition_volcano.pdf")]],
    "31_kegg_pd": [[B("43_kegg_pd/F46_kegg_pd.pdf", add=[("A", 0, 0), ("B", 0.36, 0), ("C", 0.72, 0)])]],   # R3 KEGG comment (2026-10-25)
    "30_clinical_meaning": [[B("46_menon_clinical/F47_clinical_meaning.pdf")]],   # R2 clinical meaning of the donor groups (2026-10-26)
    "13_hotspot_modules": [[B("02_cell_scores/F36_hotspot_modules.pdf")]],
    "12_annotation_benchmark": [
        [B("29_annotation_benchmark/F35_annotation_benchmark.pdf", relabel={k: k.upper() for k in "abcde"})],
        [B("29_annotation_benchmark/F37_external_benchmark.pdf", relabel={"f": "F", "g": "G"})],
        [B("59_bican_astro/F59_bican_astro_benchmark.pdf", relabel=dict(a="H", b="I", c="J", d="K", e="L"))]],   # BICAN astrocytes (2026-11-18)
    "05_lb_braak_staging": [
        [B("19_braak/F23b_lb_braak_response.pdf", relabel={k: k.upper() for k in "abcd"})]],
    "11_xenium_sources_of_variation": [
        [B("19_braak/F24_xenium_sources_of_variation_v2.pdf", relabel=dict(a="A", b="B"))],
        [B("35_th/F36_th_vs_glia.pdf", relabel=dict(a="C", b="D", c="E", d="F", e="G"))],   # TH panels (doc, 2026-10-20)
        [B("35_th/F37_nigral_pathology_panels.pdf", relabel=dict(a="H", b="I", c="J", d="K", e="L", f="M"))],
        [B("35_th/F38_th_depletion_de.pdf", relabel=dict(a="N", b="O", c="P"))]],
    "06_braak_stage_contrasts": [
        [B("24_braak_stage/F31_braak_stage_contrasts.pdf", relabel={k: k.upper() for k in "abcdefg"})]],
    "18_multicellular_programs": [   # R1.15: former Response Figures 18-20 merged, MOFAcell first (Sergio, 2026-10-21)
        [B("36_mofacell/F39_mofacell.pdf", relabel={k: k.upper() for k in "abcdefghi"})],
        [B(R + "F20_multicellular_coupling.pdf", add="J")],   # own row: text stays >= 5 pt
        [B("30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists.pdf", clip=(520, 0, None, 250), relabel=dict(C="K"))],
        [B("30_astro_microglia_unbiased/Response_Figure_23_astro_microglia_ranked_gene_lists.pdf", clip=(0, 500, None, None), relabel=dict(E="L", F="M", G="N"))],
        [B("30_astro_microglia_unbiased/Response_Figure_24_astro_microglia_pathways.pdf", clip=(0, 525, None, None), relabel=dict(D="O", E="P"))]],
    "19_cell_communication": [[B("31_cell_communication/Response_Figure_25_cell_communication.pdf")]],
    "20_vascular_immune": [[B("32_vascular_immune/Response_Figure_26_vascular_immune.pdf")]],
}
LETTER = re.compile(r"^([a-pA-P])(\s{1,2}|$)")


def prepare(b):
    """Open the source as a one-page PDF; drop the old panel letters; return (doc, clip rect, new letters)."""
    path = (FIG / b["f"]).resolve()
    if path.suffix.lower() == ".png":
        img = fitz.open(path); rect = img[0].rect
        doc = fitz.open(); page = doc.new_page(width=rect.width * 0.6, height=rect.height * 0.6)
        page.insert_image(page.rect, filename=str(path))
    else:
        doc = fitz.open(path)
    page = doc[0]
    x0, y0, x1, y1 = b["clip"] or (0, 0, None, None)
    clip = fitz.Rect(x0, y0, page.rect.x1 if x1 is None else x1, page.rect.y1 if y1 is None else y1)
    letters = []
    if not b["relabel"]:   # panel letters drawn in bold by the source script -> same letter, regular Arial
        bold = {"".join(c["c"] for c in sp["chars"]).strip() for blk in page.get_text("rawdict")["blocks"]
                for line in blk.get("lines", []) for sp in line["spans"]
                if "Bold" in sp["font"] and sp["size"] > 7 and clip.contains(fitz.Rect(sp["bbox"]))}
        b = dict(b, relabel={k: k for k in bold if re.fullmatch(r"[A-P]", k)}, same_size=True)
    if b["relabel"]:
        for blk in page.get_text("rawdict")["blocks"]:
            for line in blk.get("lines", []):
                for span in line["spans"]:
                    txt = "".join(c["c"] for c in span["chars"])
                    m = LETTER.match(txt)
                    if not m or m.group(1) not in b["relabel"]:
                        continue
                    ch = span["chars"][0]
                    r = fitz.Rect(ch["bbox"])
                    if not clip.contains(r):
                        continue
                    page.add_redact_annot(r + (0.3, 0.3, -0.3, -0.3))
                    new = b["relabel"][m.group(1)]
                    if new:
                        letters.append((new, ch["origin"][0] - clip.x0, ch["origin"][1] - clip.y0, span["size"] + (0 if b.get("same_size") else 1.5)))
        page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                              text=fitz.PDF_REDACT_TEXT_REMOVE)
        missing = set(v for v in b["relabel"].values() if v) - {l[0] for l in letters}
        assert not missing, (b["f"], missing)
    for new, fx, fy in b["add"]:
        letters.append((new, fx * clip.width + 2, fy * clip.height + LETTER_SIZE, LETTER_SIZE))
    return doc, clip, letters


def assemble(name, rows):
    placed, y, width = [], MARGIN, 0
    for row in rows:
        items = [prepare(b) for b in row]
        h = min(c.height for _, c, _ in items)                       # equalise heights within a row (downscale only)
        x = MARGIN
        for doc, clip, letters in items:
            s = h / clip.height
            placed.append((doc, clip, fitz.Rect(x, y, x + clip.width * s, y + h), s, letters))
            x += clip.width * s + ROW_GAP
        width = max(width, x - ROW_GAP + MARGIN); y += h + ROW_GAP
    out = fitz.open(); page = out.new_page(width=width, height=y - ROW_GAP + MARGIN)
    page.insert_font(fontname="Arial", fontfile=str(ARIAL))
    for doc, clip, rect, s, letters in placed:
        page.show_pdf_page(rect, doc, 0, clip=clip)
        for new, lx, ly, size in letters:
            page.insert_text((rect.x0 + lx * s, rect.y0 + ly * s), new, fontname="Arial", fontsize=max(size * max(s, 0.8), MIN_FONT))
    small = sorted({(round(sp["size"], 1), sp["font"]) for blk in page.get_text("dict")["blocks"] for line in blk.get("lines", [])
                    for sp in line["spans"] if sp["text"].strip() and sp["size"] < MIN_FONT - 0.05})
    fonts = sorted({f[3] for f in page.get_fonts(full=True)} - {"Arial"})
    pdf = OUT / f"Response_Figure_{name}.pdf"
    out.save(pdf, garbage=3, deflate=True)
    subprocess.run(["gs", "-q", "-sDEVICE=png16m", "-r150", "-o", str(pdf.with_suffix(".png")), str(pdf)], check=False)
    print(f"{pdf.name}: {len(placed)} blocks, {page.rect.width:.0f} x {page.rect.height:.0f} pt, "
          f"{pdf.stat().st_size / 1e6:.1f} MB; text < {MIN_FONT} pt: {small[:6] or 'none'}; fonts: {fonts}", flush=True)


if __name__ == "__main__":
    for old in OUT.glob("Response_Figure_*"):
        old.unlink()
    for name, rows in sorted(SPEC.items()):
        assemble(name, rows)
