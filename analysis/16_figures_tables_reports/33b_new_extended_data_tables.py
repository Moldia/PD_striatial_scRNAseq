"""33b. Extended Data Tables 9-11: analyses added in the revision (R1.15, R1.16, R1.17), same layout as 33.

9  Astrocyte-microglia correspondence from ranked gene lists (30a, 30b)
10 Cell-cell communication: LIANA per condition and donor group, donor-level differential interactions (31a, 31b)
11 Vascular and immune cells: donor-level DE, gene-set enrichment, Xenium distances and fractions (32a, 32b)
Output: revision/deliverables/Extended_Data_Tables/ED_Table_09..11_*.xlsx (and the index is extended).
"""
import sys
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, REV  # noqa: E402

OUT = REV / "deliverables" / "Extended_Data_Tables"
R30, R31, R32 = (RESULTS / x for x in ["30_astro_microglia_unbiased", "31_cell_communication", "32_vascular_immune"])


def save(number, title, fname, text, supports, sheets, descr):
    wb = Workbook()
    ws = wb.active
    ws.title = "Legend"
    ws["A1"] = f"Extended Data Table {number}. {title}"
    ws["A1"].font = Font(bold=True, size=13)
    for i, (k, v) in enumerate([("Description", text), ("Supports", supports)], start=3):
        ws.cell(i, 1, k).font = Font(bold=True)
        ws.cell(i, 2, v).alignment = Alignment(wrap_text=True, vertical="top")
    r = 6
    ws.cell(r, 1, "Sheet").font = Font(bold=True); ws.cell(r, 2, "Content").font = Font(bold=True)
    for name, df in sheets.items():
        r += 1
        ws.cell(r, 1, name); ws.cell(r, 2, descr[name]).alignment = Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 34; ws.column_dimensions["B"].width = 120
    for name, df in sheets.items():
        s = wb.create_sheet(name[:31])
        s.append(list(df.columns))
        for row in df.itertuples(index=False):
            s.append([None if (isinstance(x, float) and x != x) else (x.item() if hasattr(x, "item") else x) for x in row])
        for c in s[1]:
            c.font = Font(bold=True)
        s.freeze_panes = "A2"
    f = OUT / f"{fname}.xlsx"
    wb.save(f)
    print(f.name, {k: v.shape for k, v in sheets.items()}, flush=True)
    return [dict(table=f"Extended Data Table {number}", title=title, file=f.name, sheet=k[:31], supports=supports) for k in sheets]


def filt(d, s=0.1, m=0.1):
    return d[(d["specificity_rank"] < s) & (d["magnitude_rank"] < m)].sort_values("specificity_rank")


def main():
    idx = []
    # 9
    rl = pd.read_csv(R30 / "state_rank_lists.csv.gz")
    rl["reference"] = rl["reference"].replace({"A0": "homeostatic state (A0 or MH)", "MH": "homeostatic state (A0 or MH)", "rest": "all other states"})
    wide = rl[(rl["method"] == "wilcoxon") & (rl["reference"] == "homeostatic state (A0 or MH)")].pivot_table(index="gene", columns=["celltype", "state"], values="score")
    wide.columns = [f"{a}_{b}_z" for a, b in wide.columns]
    gs = pd.read_csv(R30 / "gsea_shared_terms_key_pairs.csv")
    sheets = {"Rank_correlations": pd.read_csv(R30 / "correlation_matrices.csv"), "Top200_overlap": pd.read_csv(R30 / "topN_overlap.csv"),
              "RRHO_summary": pd.read_csv(R30 / "rrho_summary.csv"), "Donor_group_correlations": pd.read_csv(R30 / "donor_group_astro_micro_correlation.csv"),
              "GSEA_shared_key_pairs": gs, "GSEA_NES_concordance": pd.read_csv(R30 / "gsea_pair_concordance.csv"),
              "Gene_z_scores_states": wide.reset_index(), "Donor_group_gene_z": pd.read_csv(R30 / "donor_group_stouffer_z.csv").rename(columns={"Unnamed: 0": "gene"})}
    descr = {"Rank_correlations": "Spearman correlation of the genome-wide rankings of every astrocyte and microglia subpopulation (Wilcoxon z; also donor-paired pseudobulk), against the homeostatic state or all other states.",
             "Top200_overlap": "Number of genes shared among the 200 most up- or down-regulated genes of each astrocyte/microglia pair, expected number, hypergeometric p and BH q, and the shared genes.",
             "RRHO_summary": "Maximum -log10 p of the rank-rank hypergeometric overlap in the four quadrants and permutation p of the up-up quadrant (200 permutations).",
             "Donor_group_correlations": "Spearman correlation of the astrocyte and microglia effect sizes of the donor-group contrasts (MAST random-effect models, Stouffer-combined across regions).",
             "GSEA_shared_key_pairs": "Pre-ranked GSEA terms (GO biological process, Reactome, KEGG, Hallmark) of the key astrocyte/microglia pairs: NES and FDR in both cell types and whether the term is shared, opposite or specific to one cell type.",
             "GSEA_NES_concordance": "Spearman correlation of the NES over all gene sets for every astrocyte/microglia pair.",
             "Gene_z_scores_states": "Wilcoxon z score of every gene for each astrocyte and microglia subpopulation against its homeostatic state (sex-chromosome genes removed).",
             "Donor_group_gene_z": "Stouffer z (both regions) of every gene for UPR-high vs other and Reactive vs other donors (and PD vs control) in astrocytes and microglia."}
    idx += save(9, "Unbiased comparison of astrocyte and microglia states and programs", "ED_Table_09_Astrocyte_microglia_ranked_comparison",
                "Genome-wide ranked gene lists of every astrocyte and microglia subpopulation compared across cell types without curated gene lists: rank correlations, top-gene overlaps, rank-rank hypergeometric overlap and pre-ranked gene-set enrichment, plus the corresponding donor-group contrasts.",
                "Response to reviewer 1, comment 15; Fig. 3, Fig. 4", sheets, descr)
    # 10
    sheets = {f"LIANA_{r}": filt(pd.read_csv(R31 / f"liana_{r}.csv.gz")) for r in ["PD", "Control", "group_UPR", "group_Reactive", "group_Other"]}
    sheets["Interaction_counts"] = pd.read_csv(R31 / "interaction_counts.csv")
    for c in ["PD_vs_Control", "UPR_vs_Other", "Reactive_vs_Other"]:
        sheets[f"Differential_{c}"[:31]] = pd.read_csv(R31 / f"differential_{c}.csv.gz")
    descr = {k: ("LIANA interactions (consensus resource, specificity and magnitude rank < 0.1; lower rank = stronger) between all subpopulations in " + k.replace("LIANA_", "") + ".") for k in sheets if k.startswith("LIANA")}
    descr["Interaction_counts"] = "Number of high-confidence interactions (specificity and magnitude rank < 0.05) per sender and receiver subpopulation and run."
    for c in ["PD_vs_Control", "UPR_vs_Other", "Reactive_vs_Other"]:
        descr[f"Differential_{c}"[:31]] = f"Donor-level re-scoring of the prioritised interactions ({c.replace('_', ' ')}): regression coefficient per region, Stouffer z, BH q."
    idx += save(10, "Cell-cell communication between glial and non-neuronal subpopulations", "ED_Table_10_Cell_cell_communication",
                "LIANA analysis of all glial and non-neuronal subpopulations in PD and control donors and in the donor groups, with donor-level re-scoring of the prioritised interactions.",
                "Response to reviewer 1, comments 16 and 17; Extended Data Fig. 7", sheets, descr)
    # 11
    z = pd.read_csv(R32 / "de_stouffer_z.csv").rename(columns={"Unnamed: 0": "gene"})
    gsea = []
    for f in sorted(R32.glob("gsea_*.csv")):
        d = pd.read_csv(f)
        d = d[d["FDR q-val"] < 0.05].copy()
        d.insert(0, "contrast", f.stem.replace("gsea_", ""))
        gsea.append(d.drop(columns=["Lead_genes"]))
    mz = pd.read_csv(R32 / "mast_stouffer_z.csv").rename(columns={"Unnamed: 0": "gene"})
    mg = []
    for f in sorted(R32.glob("mast_gsea_*.csv")):
        dd = pd.read_csv(f); dd = dd[dd["FDR q-val"] < 0.05].copy(); dd.insert(0, "contrast", f.stem.replace("mast_gsea_", "")); mg.append(dd.drop(columns=["Lead_genes"]))
    sheets = {"MAST_DE_summary": pd.read_csv(R32 / "mast_de_summary.csv"), "MAST_stouffer_z": mz, "MAST_GSEA_FDR_lt_0.05": pd.concat(mg),
              "MAST_vs_DESeq2": pd.read_csv(R32 / "mast_vs_deseq2_concordance.csv"),
              "DESeq2_DE_summary": pd.read_csv(R32 / "de_summary.csv"), "DESeq2_stouffer_z": z, 
              "Xenium_fractions": pd.read_csv(R32 / "xenium_vascular_immune_fractions.csv"), "Xenium_pd_vs_control": pd.read_csv(R32 / "xenium_vascular_immune_pd_vs_control.csv"),
              "Xenium_distance_by_replicate": pd.read_csv(R32 / "xenium_distance_to_vessel_by_replicate.csv"), "Xenium_state_vs_homeo": pd.read_csv(R32 / "xenium_state_vs_homeostatic_distance.csv"),
              "Xenium_perivascular_immune": pd.read_csv(R32 / "xenium_immune_perivascular_pd_vs_control.csv")}
    descr = {"MAST_DE_summary": "Primary analysis: MAST hurdle models with a donor x region random effect (age, sex, PMI, brain bank): genes tested and number of DEGs per cell type, contrast and region (Stouffer-combined row per contrast).",
             "MAST_stouffer_z": "Stouffer-combined signed z score of every gene per cell type and contrast (MAST).",
             "MAST_GSEA_FDR_lt_0.05": "Pre-ranked GSEA terms with FDR < 0.05 on the MAST z scores (UPR-high and Reactive contrasts).",
             "MAST_vs_DESeq2": "Spearman correlation of the MAST and DESeq2 pseudobulk z scores.",
             "DESeq2_DE_summary": "Check: donor-level pseudobulk DESeq2 (same covariates): units, genes tested and DEGs per cell type, contrast and region.",
             "DESeq2_stouffer_z": "Stouffer-combined Wald statistic of every gene per cell type and contrast (DESeq2).",
             "Xenium_fractions": "Fraction of endothelial cells, pericytes, stromal cells, lymphocytes and macrophages per Xenium replicate.",
             "Xenium_pd_vs_control": "Mann-Whitney comparison of these fractions, PD vs control, per region.",
             "Xenium_distance_by_replicate": "Median distance (um) to the nearest endothelial cell or pericyte and fraction within 20 um, per replicate and glial or immune state (striatal grey matter).",
             "Xenium_state_vs_homeo": "Paired Wilcoxon test of the distance of each state with the homeostatic state of the same replicate.",
             "Xenium_perivascular_immune": "Perivascular fraction of macrophages and lymphocytes, PD vs control."}
    idx += save(11, "Vascular and immune alterations", "ED_Table_11_Vascular_immune_alterations",
                "Donor-level differential expression and gene-set enrichment of vascular and immune cell types and spatial analysis of vessel proximity and immune-cell abundance in the Xenium data.",
                "Response to reviewer 1, comment 17; Fig. 4 (section 4)", sheets, descr)
    old = pd.read_excel(OUT / "Extended_Data_Tables_index.xlsx")
    old = old[~old["table"].isin(["Extended Data Table 9", "Extended Data Table 10", "Extended Data Table 11"])]
    pd.concat([old, pd.DataFrame(idx)]).to_excel(OUT / "Extended_Data_Tables_index.xlsx", index=False)


if __name__ == "__main__":
    main()
