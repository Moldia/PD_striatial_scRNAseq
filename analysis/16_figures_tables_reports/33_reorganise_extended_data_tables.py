"""33. Reorganise the Extended Data Tables (R1.20: "a single Excel file with 72 un-annotated sheets").

Splits the 72-sheet workbook into one Excel file per Extended Data Table. Every file starts with a "Legend" sheet (title,
description, how the table was generated, column definitions, the figure it supports) followed by sheets with
descriptive names (<= 31 characters, no meaningless numbering). A master index (Extended_Data_Tables_index.xlsx) lists
every file, sheet and legend. The data cells are copied unchanged. Tables 9-12 hold the analyses added in the revision.

Input : the original workbook (copied to revision/deliverables/source/Extended_Data_Tables_original.xlsx)
Output: revision/deliverables/Extended_Data_Tables/
Run   : python 33_reorganise_extended_data_tables.py
"""
import re
import sys
from pathlib import Path
import pandas as pd
import openpyxl
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, REV  # noqa: E402

SRC = REV / "deliverables" / "source" / "Extended_Data_Tables_original.xlsx"
OUT = REV / "deliverables" / "Extended_Data_Tables"
OUT.mkdir(parents=True, exist_ok=True)

MARKER_COLS = [("names", "Gene symbol."),
               ("scores", "Wilcoxon rank-sum z score of the gene for the subpopulation against the comparison group."),
               ("logfoldchanges", "log2 fold change of the mean expression, subpopulation against the comparison group."),
               ("pvals", "Wilcoxon p value."), ("pvals_adj", "Benjamini-Hochberg adjusted p value."),
               ("pct_nz_group", "Fraction of cells of the subpopulation expressing the gene."),
               ("<subpopulation> vs:", "Comparison group of the row (each marker is tested against every other subpopulation)."),
               ("weighted_expr_<subpopulation>", "Weighted mean expression of the gene in each subpopulation, used to prioritise markers.")]
MODULE_COLS = [("Gene", "Gene symbol."), ("C", "Hotspot local autocorrelation statistic of the gene."),
               ("Z", "Hotspot Z score of the autocorrelation."), ("Pval", "Hotspot p value."),
               ("FDR", "Benjamini-Hochberg adjusted p value."), ("Module", "Hotspot gene module the gene was assigned to.")]
KEGG_COLS = [("cluster", "Subpopulation."), ("mean_in_cluster", "Mean KEGG Parkinson's disease module score in the subpopulation."),
             ("mean_rest", "Mean score in all the other subpopulations."), ("log2FC", "log2 fold change of the score, subpopulation against the rest."),
             ("pval", "p value."), ("pval_adj", "Adjusted p value.")]

TABLES = {
    1: dict(title="Study cohort", file="ED_Table_01_Study_cohort",
            text="Donors and samples of the study. Sheet 'Donor_metadata' lists, for each donor (anonymised IDs as in Fig. 1A), the clinical and "
                 "neuropathological variables, the regions profiled and the donor group assigned from the snRNA-seq and Xenium data. "
                 "Sheet 'Samples_by_bank_sex_region' summarises the number of samples, the age range and the number of nuclei by brain bank, sex and region.",
            fig="Fig. 1A, Extended Data Fig. 1"),
    2: dict(title="Proportion of the major cell populations", file="ED_Table_02_Population_proportions",
            text="Fraction of the nuclei of the snRNA-seq dataset assigned to each major cell population, by region and condition.",
            fig="Fig. 1B-D"),
    3: dict(title="Astrocyte subpopulation markers", file="ED_Table_03_Astrocyte_subpopulation_markers",
            text="Marker genes of the six astrocyte subpopulations. Each sheet contains the genes that distinguish one subpopulation from every other one, "
                 "tested with a Wilcoxon rank-sum test on the single-nucleus data. The column '<subpopulation> vs:' states the comparison group of each row.",
            fig="Fig. 2A, 2E", cols=MARKER_COLS),
    4: dict(title="Astrocyte gene modules", file="ED_Table_04_Astrocyte_gene_modules",
            text="Gene modules identified with Hotspot in the astrocytes of the snRNA-seq dataset. Each sheet lists the genes assigned to one module "
                 "with their autocorrelation statistics. Modules without a sheet did not pass the minimum size filter.",
            fig="Fig. 2E, Extended Data Fig. 3", cols=MODULE_COLS),
    5: dict(title="KEGG Parkinson's disease score in astrocyte subpopulations", file="ED_Table_05_Astrocyte_KEGG_PD_score",
            text="Mean module score of the KEGG 'Parkinson's disease' gene set in each astrocyte subpopulation, calculated with scanpy score_genes and "
                 "compared with the remaining subpopulations, separately in caudate and putamen (the two blocks of the sheet).",
            fig="Fig. 2F-G", cols=KEGG_COLS),
    6: dict(title="Microglia subpopulation markers", file="ED_Table_06_Microglia_subpopulation_markers",
            text="Marker genes of the microglia and perivascular macrophage subpopulations. Each sheet contains the genes that distinguish one "
                 "subpopulation from every other one (Wilcoxon rank-sum test). The column '<subpopulation> vs:' states the comparison group.",
            fig="Fig. 3A, 3E", cols=MARKER_COLS),
    7: dict(title="Microglia gene modules", file="ED_Table_07_Microglia_gene_modules",
            text="Gene modules identified with Hotspot in the microglia of the snRNA-seq dataset; one sheet per module.",
            fig="Fig. 3E, Extended Data Fig. 3", cols=MODULE_COLS),
    8: dict(title="KEGG Parkinson's disease score in microglia subpopulations", file="ED_Table_08_Microglia_KEGG_PD_score",
            text="Mean module score of the KEGG 'Parkinson's disease' gene set in each microglia subpopulation, compared with the remaining subpopulations, "
                 "separately in caudate and putamen.",
            fig="Fig. 3F-G", cols=KEGG_COLS),
}


def sheet_name(table, raw):
    n = re.sub(rf"^Extended_Data_Table_{table}_?", "", raw)
    if table in (4, 7):
        m = re.search(r"module(\d+)", n)
        return f"Module_{int(m.group(1)):02d}"
    if table == 3:
        return n.replace("_marke", "").replace("_mark", "") + "_markers"
    if table == 6:
        return n.replace("_marker", "") + "_markers"
    return {"1": "Samples_by_bank_sex_region", "2": "Population_proportions", "5": "KEGG_PD_score", "8": "KEGG_PD_score"}.get(str(table), n)[:31]


def write_legend(ws, number, info, sheets):
    ws["A1"] = f"Extended Data Table {number}. {info['title']}"
    ws["A1"].font = Font(bold=True, size=13)
    r = 3
    for label, val in [("Description", info["text"]), ("Supports", info["fig"]), ("Sheets", "; ".join(sheets))]:
        ws.cell(r, 1, label).font = Font(bold=True)
        c = ws.cell(r, 2, val)
        c.alignment = Alignment(wrap_text=True, vertical="top")
        r += 1
    if info.get("cols"):
        r += 1
        ws.cell(r, 1, "Column").font = Font(bold=True)
        ws.cell(r, 2, "Definition").font = Font(bold=True)
        for col, desc in info["cols"]:
            r += 1
            ws.cell(r, 1, col)
            ws.cell(r, 2, desc).alignment = Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 32
    ws.column_dimensions["B"].width = 110


def copy_sheet(src_ws, dst_ws):
    for row in src_ws.iter_rows(values_only=True):
        dst_ws.append(list(row))
    for i in range(1, dst_ws.max_column + 1):
        dst_ws.column_dimensions[get_column_letter(i)].width = 16
    for c in dst_ws[1]:
        c.font = Font(bold=True)
    dst_ws.freeze_panes = "A2"


def main():
    wb = openpyxl.load_workbook(SRC, read_only=False)
    index = []
    for t, info in TABLES.items():
        out = openpyxl.Workbook()
        out.remove(out.active)
        names = []
        legend = out.create_sheet("Legend")
        for raw in wb.sheetnames:
            if re.match(rf"^Extended_Data_Table_{t}(_|$)", raw):
                nm = sheet_name(t, raw)
                ws = out.create_sheet(nm)
                if t == 1 and False:
                    pass
                copy_sheet(wb[raw], ws)
                names.append(nm)
        if t == 1:
            donors = RESULTS / "01_metadata" / "extended_data_table1_donors.csv"
            if donors.exists():
                d = pd.read_csv(donors)
                ws = out.create_sheet("Donor_metadata", 1)
                ws.append(list(d.columns))
                for row in d.itertuples(index=False):
                    ws.append([None if (isinstance(x, float) and x != x) else x for x in row])
                for c in ws[1]:
                    c.font = Font(bold=True)
                ws.freeze_panes = "A2"
                names.insert(0, "Donor_metadata")
        write_legend(legend, t, info, names)
        f = OUT / f"{info['file']}.xlsx"
        out.save(f)
        for nm in names:
            index.append(dict(table=f"Extended Data Table {t}", title=info["title"], file=f.name, sheet=nm, supports=info["fig"]))
        print(f.name, len(names), "sheets", flush=True)
    pd.DataFrame(index).to_excel(OUT / "Extended_Data_Tables_index.xlsx", index=False)


if __name__ == "__main__":
    main()
