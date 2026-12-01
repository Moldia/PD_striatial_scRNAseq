"""Build the revision summary deck from one slide spec -> reports/revision_highlights.pdf (+ .pptx).

PDF: matplotlib pages (16:9, DejaVu Sans = the manuscript figure font, fonttype 42 -> editable text).
PPTX: python-pptx, native text boxes + the same figure PNGs. Colours = manuscript palette.
Run with the deck_rev env:  ~/.local/share/mamba/envs/deck_rev/bin/python analysis/16_figures_tables_reports/15_build_deck.py
"""
from pathlib import Path
import datetime
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.image as mpimg
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN

REV = Path(__file__).resolve().parents[2]
F = REV / "figures" / "10_report"
OUT_PDF = REV / "reports" / "revision_highlights.pdf"
OUT_PPTX = REV / "reports" / "revision_highlights.pptx"
import sys
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from style import apply_style, GROUP_COLORS, CONDITION_COLORS
apply_style()
INK, MUTED = "#222222", "#6b6b6b"
UPR, REAC, OTHER = GROUP_COLORS["UPR"], GROUP_COLORS["Reactive"], GROUP_COLORS["Other"]
PD, CTRL = CONDITION_COLORS["PD"], CONDITION_COLORS["Control"]
W, H = 13.333, 7.5
DATE = datetime.date.today().isoformat()

SLIDES = [
    dict(kind="title", title="Glial programmes stratify\nParkinson's disease donors",
         sub="PD striatum glia · revision analyses — robustness, covariates, differential expression, external validation"),
    dict(kind="stats", title="Five results that answer the reviewers",
         stats=[("53 / 54", "classifiable donors keep their v1 group under 11 independent classification schemes", UPR),
                ("OR 5.2", "programme enrichment in PD after adjusting for age, sex, PMI, brain bank, region (p = 0.018)", INK),
                ("AUC ≈ 0.5", "demographic, pathology and technical covariates cannot predict group (all at permutation null)", MUTED),
                ("0 → 1,930", "PD-vs-control DEGs (pseudobulk) vs PD-Reactive-vs-control DEGs in microglia", REAC),
                ("15 / 16", "external cohort × cell-type comparisons with higher UPR in PD (7 cohorts, sign test p = 5e-4)", UPR)]),
    dict(kind="fig", title="Donor groups are robust and reproducible", fig="F02_astro_composition_by_group.png",
         notes=["Groups redefined per donor × region by consensus of 7 astrocyte-based schemes",
                "13 UPR, 16 Reactive, 67 Other units; 7 unclassifiable (no astrocytes) are reported, not forced",
                "Matches v1 for 53/54 donors; only E6 changes (both programmes, no putamen astrocytes)"]),
    dict(kind="fig", title="Same donor, different region and cell type: same programme", fig="F04_region_and_celltype_concordance.png",
         notes=["Putamen vs caudate of the same donor: UPR 5/5, Reactive 4/6 concordant",
                "UPR is multicellular: 12/14 astrocyte-UPR units are microglia-UPR",
                "Reactive astrocyte–microglia concordance is weaker (4/17)"], fig_w=0.62),
    dict(kind="fig", title="PD enrichment holds across every scheme and exclusion", fig="F03_pd_enrichment_forest.png",
         notes=["Odds ratio 2.8–4.2 in all schemes and sensitivity subsets",
                "Removing DBS/pallidotomy or infection donors strengthens it (OR 4.0)",
                "Power is the limit: one unit per donor p = 0.07"], fig_w=0.52),
    dict(kind="fig", title="Covariates do not explain the groups", fig="F14_covariates_do_not_explain_groups.png",
         notes=["Donor-grouped CV: covariates predict group no better than chance; PD status does (Reactive AUC 0.65, p = 0.01)",
                "Group-defining AR1/AR2 fractions: no covariate explains > 5% of variance",
                "Caveat: astrocyte Reactive module score carries a brain-bank effect (16%) — use subtype fractions"]),
    dict(kind="fig", title="Why PD vs control finds no DEGs: a diluted minority signal",
         fig="F15_pd_vs_control_dilution.png",
         notes=["PD units without a programme are indistinguishable from controls (0 DEGs, π0 ≈ 1)",
                "Original Wilcoxon PD DEGs keep their direction (82–100%) but are diluted to 20–40% of the programme effect",
                "MAST + donor random effect: 1,077 → 57 microglial PD DEGs; 46/57 are Reactive-programme genes (NFKB1, CD14, SLC1A5, tRNA synthetases)"]),
    dict(kind="fig", title="Programmes drive DE in cell types that did not define them", fig="F07_de_counts.png",
         notes=["Covariate-aware pseudobulk (age, sex, PMI, bank): UPR vs Other = 530–2,693 DEGs in microglia, oligodendrocytes, OPCs",
                "Groups were defined from astrocytes → non-circular evidence for a multicellular response"], fig_w=0.55),
    dict(kind="fig", title="UPR and Reactive are orthogonal transcriptional programmes", fig="F08_upr_vs_reactive_logfc.png",
         notes=["DEG overlap Jaccard ≤ 0.04; shared genes mostly change in opposite directions; genome-wide ρ ≈ 0",
                "Donor-level co-occurrence is rare (0–1 vs ~3 expected) but not significantly so → 'largely non-overlapping'"]),
    dict(kind="fig", title="Two technologies, same donors: frequencies agree", fig="F06_snrna_vs_xenium_frequencies.png",
         notes=["snRNA-seq vs Xenium subtype fractions: AR1 ρ = 0.85, AR2 0.72, A0 0.83, MH_HSP 0.93 (FDR < 0.001)",
                "Extreme 0–1 frequencies are donor biology, not batch (R1.8)"]),
    dict(kind="fig", title="Seven independent cohorts: UPR is consistently higher in PD", fig="F09_external_pd_differences.png",
         notes=["Includes the reviewer's PMIDs (Smajić, Kamath, Zhu), Xu putamen, Wang, Martirosyan, Fullard",
                "UPR ↑ in PD in 15/16 comparisons; Reactive inconsistent across cohorts"], fig_w=0.6),
    dict(kind="fig", title="Brain-wide claim does not depend on score projection", fig="F16_fullard_projection_robustness.png",
         notes=["Module genes stay co-expressed in Fullard (ρ 0.21–0.34 vs ≤ 0.05 random); UPR/Reactive blocks separate",
                "Without scores: UPR genes individually ↑ in PD; label transfer: AR1-/MH_HSP-like cells ↑ in PD",
                "Donor fractions are consistent across 5 regions (ρ 0.58–0.76 vs null ≈ 0); astrocytic Reactive weakest"]),
    dict(kind="fig", title="Modules are coherent, separate units in every dataset", fig="F17_module_consistency_Microglia.png",
         notes=["Checked before projecting: module genes co-vary far above random in all 8 datasets (z 4–330), both cell types",
                "UPR and Reactive stay separate blocks (cross-block ρ ≈ 0); astrocyte version in report (Fig. D4a)"], fig_w=0.66),
    dict(kind="fig", title="Reactive is weaker externally: coverage and context", fig="F18_reactive_deep_dive.png",
         notes=["Astro m3 poorly measured externally; m22 → PD-enriched in 4/8 cohorts",
                "Microglial Reactive: PD-enriched in striatum and PFC only",
                "UPR ↑ in every Fullard region: the conserved programme"], fig_w=0.68),
    dict(kind="fig", title="What reproduces? Programmes yes; Reactive PD link only partly", fig="F19_reproducibility_scorecard.png",
         notes=["Both programmes: coherent, separate, donor-level and multicellular across datasets (vs random gene sets)",
                "UPR is PD-enriched almost everywhere; Reactive PD enrichment is striatum-specific so far"], fig_w=0.66),
    dict(kind="fig", title="Fullard: UPR rises in PD in every region; Reactive in none", fig="F21_fullard_regions_pd_and_donor_consistency.png",
         notes=["Top: PD vs control per region — UPR ↑ everywhere (both cell types), Reactive flat",
                "Bottom: both programmes are stable donor traits across 5 regions (beats random gene sets, ρ 0.68–0.84)",
                "So Reactive exists brain-wide but is not more frequent in PD outside the striatum"]),
    dict(kind="fig", title="AR1: ER stress + heat shock; MH_HSP: mainly heat shock", fig="F13_upr_branch_heatmap.png",
         notes=["HSPA5/BiP highest in AR1, M1, DAM; MH_HSP dominated by HSPA1A/HSPH1",
                "Wording: 'UPR/proteostatic-stress-associated'; transcript ≠ branch activation (R2.2)"], fig_w=0.55),
    dict(kind="text", title="What the rebuttal must change",
         bullets=[("Age", "controls ≥ 60 y are older than PD (p = 0.004), not younger; youngest PD donor is 58"),
                  ("Exclusivity", "'mutually exclusive' → 'largely non-overlapping'; partial co-activation acknowledged"),
                  ("Sex", "male bias consistent but not significant at unit level (8 M / 1 F, p = 0.42)"),
                  ("Composition", "no PD-vs-control test survives BH across all 56 tests; state the correction family"),
                  ("Brain-wide", "supported for UPR (both cell types) and microglial Reactive; not for astrocytic Reactive"),
                  ("DE", "report covariate-aware pseudobulk/MAST-RE; explain dilution of case–control DE")]),
]


# ------------------------------------------------------------------------------------------- PDF
def pdf_slide(pdf, s, n):
    fig = plt.figure(figsize=(W, H))
    fig.patch.set_facecolor("white")
    def T(x, y, t, **k):
        fig.text(x / W, 1 - y / H, t, **k)
    if s["kind"] == "title":
        T(0.8, 1.9, s["title"], fontsize=34, fontweight="bold", color=INK, va="top", linespacing=1.15)
        T(0.8, 3.7, s["sub"], fontsize=15, color=MUTED, va="top")
        for i, (lab, c) in enumerate([("UPR", UPR), ("Reactive", REAC), ("Other", OTHER), ("PD", PD), ("Control", CTRL)]):
            fig.patches.append(plt.Circle(((0.95 + i * 1.7) / W, 1 - 5.0 / H), 0.12 / W, color=c, transform=fig.transFigure,
                                          figure=fig))
            T(1.15 + i * 1.7, 5.0, lab, fontsize=12, color=INK, va="center")
        T(0.8, 6.8, DATE, fontsize=10, color=MUTED)
    else:
        T(0.6, 0.45, s["title"], fontsize=24, fontweight="bold", color=INK, va="top")
        T(12.75, 7.15, f"{n}", fontsize=9, color=MUTED, ha="right")
    if s["kind"] == "stats":
        for i, (big, small, c) in enumerate(s["stats"]):
            x = 0.6 + i * 2.5
            T(x, 2.3, big, fontsize=25, fontweight="bold", color=c, va="top")
            import textwrap
            T(x, 3.3, "\n".join(textwrap.wrap(small, 24)), fontsize=11.5, color=INK, va="top", linespacing=1.35)
    if s["kind"] == "fig":
        img = mpimg.imread(F / s["fig"])
        fw = s.get("fig_w", 0.94)                                    # fraction of slide width for the figure
        ih, iw = img.shape[:2]
        maxh = 4.6 if fw > 0.7 else 5.9
        w_in = W * fw; h_in = w_in * ih / iw
        if h_in > maxh:
            h_in = maxh; w_in = h_in * iw / ih
        ax = fig.add_axes([0.6 / W, 1 - (1.2 + h_in) / H, w_in / W, h_in / H]); ax.imshow(img); ax.axis("off")
        import textwrap
        if fw > 0.7:      # notes below the figure
            y = 1.35 + h_in + 0.15
            for b in s["notes"]:
                T(0.7, y, "•  " + b, fontsize=12.5, color=INK, va="top"); y += 0.42
        else:             # notes to the right
            x = 0.6 + w_in + 0.4; y = 1.4
            for b in s["notes"]:
                txt = "\n".join(textwrap.wrap(b, int((W - x - 0.5) * 7.2)))
                T(x, y, "•  " + txt.replace("\n", "\n    "), fontsize=13, color=INK, va="top", linespacing=1.3)
                y += 0.38 * (txt.count("\n") + 1) + 0.35
    if s["kind"] == "text":
        y = 1.5
        for head, body in s["bullets"]:
            T(0.8, y, head, fontsize=16, fontweight="bold", color=UPR, va="top")
            T(3.2, y, body, fontsize=15, color=INK, va="top"); y += 0.85
    pdf.savefig(fig); plt.close(fig)


# ------------------------------------------------------------------------------------------- PPTX
def rgb(h):
    h = h.lstrip("#"); return RGBColor(int(h[:2], 16), int(h[2:4], 16), int(h[4:], 16))


def tb(slide, x, y, w, h, text, size, color=INK, bold=False, align=PP_ALIGN.LEFT):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame; tf.word_wrap = True
    for i, line in enumerate(text if isinstance(text, list) else [text]):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        r = p.add_run(); r.text = line; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = rgb(color)
        r.font.name = "Arial"; p.space_after = Pt(6)
    return box


def pptx_deck():
    prs = Presentation(); prs.slide_width, prs.slide_height = Inches(W), Inches(H)
    blank = prs.slide_layouts[6]
    from PIL import Image
    for n, s in enumerate(SLIDES, 1):
        sl = prs.slides.add_slide(blank)
        if s["kind"] == "title":
            tb(sl, 0.8, 1.6, 11.5, 1.8, s["title"].split("\n"), 34, bold=True)
            tb(sl, 0.8, 3.5, 11.5, 0.8, s["sub"], 15, MUTED)
            for i, (lab, c) in enumerate([("UPR", UPR), ("Reactive", REAC), ("Other", OTHER), ("PD", PD), ("Control", CTRL)]):
                from pptx.enum.shapes import MSO_SHAPE
                sh = sl.shapes.add_shape(MSO_SHAPE.OVAL, Inches(0.85 + i * 1.7), Inches(4.88), Inches(0.24), Inches(0.24))
                sh.fill.solid(); sh.fill.fore_color.rgb = rgb(c); sh.line.fill.background()
                tb(sl, 1.12 + i * 1.7, 4.78, 1.4, 0.4, lab, 12)
            tb(sl, 0.8, 6.6, 4, 0.4, DATE, 10, MUTED)
            continue
        tb(sl, 0.6, 0.35, 12.2, 0.8, s["title"], 24, bold=True)
        tb(sl, 12.2, 7.0, 0.6, 0.3, str(n), 9, MUTED, align=PP_ALIGN.RIGHT)
        if s["kind"] == "stats":
            for i, (big, small, c) in enumerate(s["stats"]):
                tb(sl, 0.6 + i * 2.5, 2.1, 2.35, 0.9, big, 25, c, bold=True)
                tb(sl, 0.6 + i * 2.5, 3.1, 2.35, 2.5, small, 12)
        elif s["kind"] == "fig":
            im = Image.open(F / s["fig"]); iw, ih = im.size
            fw = s.get("fig_w", 0.94); maxh = 4.6 if fw > 0.7 else 5.9
            w_in = W * fw; h_in = w_in * ih / iw
            if h_in > maxh: h_in = maxh; w_in = h_in * iw / ih
            sl.shapes.add_picture(str(F / s["fig"]), Inches(0.6), Inches(1.2), Inches(w_in), Inches(h_in))
            if fw > 0.7:
                tb(sl, 0.7, 1.35 + h_in + 0.1, 12, 7.2 - (1.45 + h_in), ["•  " + b for b in s["notes"]], 13)
            else:
                x = 0.6 + w_in + 0.4
                tb(sl, x, 1.4, W - x - 0.5, 5.5, ["•  " + b for b in s["notes"]], 14)
        elif s["kind"] == "text":
            for i, (head, body) in enumerate(s["bullets"]):
                tb(sl, 0.8, 1.4 + i * 0.85, 2.3, 0.6, head, 16, UPR, bold=True)
                tb(sl, 3.2, 1.4 + i * 0.85, 9.5, 0.8, body, 15)
    prs.save(OUT_PPTX)


if __name__ == "__main__":
    with PdfPages(OUT_PDF) as pdf:
        for n, s in enumerate(SLIDES, 1):
            pdf_slide(pdf, s, n)
    pptx_deck()
    print("wrote", OUT_PDF, OUT_PPTX)
