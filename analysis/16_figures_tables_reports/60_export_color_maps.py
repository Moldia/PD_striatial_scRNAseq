"""Export the manuscript colour codes (snRNA-seq and Xenium) as an Excel workbook, a JSON file and a Python dict.

Sources
* Cell classes (level_2; identical names in snRNA-seq 'population' and Xenium 'level_2'):
  col_lv2 in analysis/06_donor_stratification/0_patient_stratification.ipynb, also used for the Xenium overview panels
  (st_exploration/.../6_reviewer_response_figures/_scratch/prototype_glial_figure.py, level2_palette).
  style.POPULATION_COLORS is the same dict without the two Xenium-only QC classes.
* Xenium level_3 subtypes: MANUSCRIPT_COLOR_DICT (+ aliases) in prototype_glial_figure.py.
  The colours stored in the h5ad (uns['level_2_colors'], uns['level_3_colors']) are scanpy defaults and are
  NOT the manuscript palette; they are listed for reference only.
* snRNA-seq glial/vascular/lymphocyte subpopulations: style.SUBTYPE_COLORS (color_dict of 0_patient_stratification).
* Other palettes (donor groups, condition, spatial groups, tissue domains): style.py.

Outputs: revision/reports/color_maps/manuscript_color_maps.{xlsx,json,py}
"""
import json
import sys
from pathlib import Path

import h5py
import pandas as pd

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
import style  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reports" / "color_maps"
OUT.mkdir(parents=True, exist_ok=True)
XEN = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/adata_annotated_for_sample_representation.h5ad"

LEVEL2 = {  # col_lv2 (0_patient_stratification.ipynb) == level2_palette (prototype_glial_figure.py)
    "Astrocytes": "#A8D8C3", "EpCs": "#5D866C", "Excitatory": "#E5073F", "Fibroblasts": "#C6DCF2",
    "Interneuron": "#FA5C3C", "Low quality": "#c8cacc", "Lymphocytes": "#AEE3E1", "MSN": "#b0f9a0",
    "Macrophages": "#fcaefa", "Microglia": "#9AA7E8", "Missegmented": "#9d9d9e", "OPCs": "#F2C49B",
    "Oligodendrocytes": "#F6E6A6", "Vascular": "#E7A1C4", "PM": "#D1BB9E",
}
LEVEL3 = {  # MANUSCRIPT_COLOR_DICT (prototype_glial_figure.py), verbatim
    'A0': '#FADA7A', 'AR1': '#F0A04B', 'AR2': '#EB5A3C', 'WMAs': '#6E5773', 'ARPs': '#75a47f', 'SVZCs': '#A4B465',
    'MH': '#A8DADC', 'MH_HSP': '#F4d58d', 'DAM': '#B5A0c9', 'M1': '#C7b198', 'Oligo': '#556FB5', 'PDAOs': '#9ADCFF',
    'WM-Oligos': '#BEF0CB', 'COPs': '#FFB4B4', 'OPCs': '#FFD966', 'PDAOPCs': '#FAAB78', 'Astro missegmented': '#FFF8DC',
    'CCK': '#e377c2', 'CCK/CHST9': '#F0E68C', 'CCK/VIP': '#008000', 'CCK/VIP/CXCL14': '#DCDCDC', 'CD4 T cell': '#BDB76B',
    'CD8 T cell': '#6495ED', 'CHAT': '#4682B4', 'D1 MYO16 GRIK3+': '#5F9EA0', 'D1 MYO16 GRIK3-': '#FF4500',
    'D1 VIP': '#17becf', 'D1-PCDH11X': '#bcbd22', 'D1-PTPRQ': '#DC143C', 'D1D2': '#ADFF2F', 'D2-PCDH11X': '#4B0082',
    'D2-PTPRQ': '#708090', 'D2-TRHDE': '#7f7f7f', 'ECs': '#F8F8FF', 'EXC SLC17A6': '#9ACD32', 'EXC SLC17A7 HS3ST4': '#FFDAB9',
    'EXC SLC17A7 SST': '#CD5C5C', 'Endothelial': '#4169E1', 'GRIK3': '#87CEFA', 'GRIK3/DACH1': '#ff7f0e', 'Low expression': '#FF1493',
    'MEPE MYO5B': '#663399', 'MSN missegmented': '#191970', 'Misseg. Astro-Mg': '#B0C4DE', 'Misseg. OPC-MG.': '#9400D3',
    'Misseg. Oligo-Mg': '#FFF0F5', 'Misseg. Oligo-Neuron': '#FFE4B5', 'Misseg. Oligo-Vascular': '#FFEBCD', 'NK cell': '#FFE4C4',
    'Oligo missegmented': '#808080', 'Oligo/MSN missegmented': '#0000FF', 'PM': '#DAA520', 'PTHLH': '#6A5ACD',
    'PTHLH/MOXD1': '#FFD700', 'PVALB/GRIK3': '#C71585', 'PVALB/TMEM132C': '#2F4F4F', 'Pericytes': '#C0C0C0', 'SST/GRIK3': '#F0F8FF',
    'SST/NPY': '#800080', 'SST/NPY/DACH1': '#20B2AA', 'Stromal': '#BA55D3', 'TAC3': '#D2691E',
}
ALIASES = {'WMA': 'WMAs', 'ARP': 'ARPs', 'MH-HSP': 'MH_HSP', 'VLMC': 'VLMCs'}


def dec(a):
    return [x.decode() if isinstance(x, bytes) else x for x in a]


def cat(f, k):
    g = f["obs"][k]
    return pd.Categorical.from_codes(g["codes"][:], dec(g["categories"][:]))


with h5py.File(XEN, "r") as f:
    l0, l1, l2, l3 = (cat(f, k) for k in ("level_0", "level_1", "level_2", "level_3"))
    stored2 = dict(zip(l2.categories, dec(f["uns"]["level_2_colors"][:])))
    stored3 = dict(zip(l3.categories, dec(f["uns"]["level_3_colors"][:])))
obs = pd.DataFrame({"level_0": l0, "level_1": l1, "level_2": l2, "level_3": l3}).astype(str)

# ---- sheet: cell classes ------------------------------------------------------------------------------------------
n2 = obs["level_2"].value_counts()
par2 = obs.groupby("level_2")[["level_0", "level_1"]].agg(lambda s: s.value_counts().index[0])
rows = []
for c, h in LEVEL2.items():
    in_x = c in n2.index
    rows.append({"cell_class": c, "hex": h.upper(),
                 "used_in": "snRNA-seq + Xenium" if in_x and c not in ("Low quality", "Missegmented")
                 else ("Xenium only (QC class)" if in_x else "snRNA-seq only"),
                 "xenium_level_1": par2.loc[c, "level_1"] if in_x else "",
                 "xenium_level_0": par2.loc[c, "level_0"] if in_x else "",
                 "xenium_n_cells": int(n2.get(c, 0)),
                 "h5ad_stored_default_hex (not used)": stored2.get(c, "")})
classes = pd.DataFrame(rows)

# ---- sheet: Xenium subtypes ----------------------------------------------------------------------------------------
n3 = obs["level_3"].value_counts()
par3 = obs.groupby("level_3")["level_2"].agg(lambda s: s.value_counts().index[0])
rows = []
for c in l3.categories:
    key = c if c in LEVEL3 else ALIASES.get(c)
    h = LEVEL3.get(key) if key else None
    rows.append({"xenium_level_3": c, "xenium_level_2_parent": par3[c],
                 "hex": (h or stored3[c]).upper(),
                 "source": ("manuscript dict" if key == c else f"manuscript dict (alias of {key})") if h
                 else "h5ad stored default (no manuscript colour)",
                 "n_cells": int(n3.get(c, 0)),
                 "h5ad_stored_default_hex (not used)": stored3[c]})
xsub = pd.DataFrame(rows).sort_values(["xenium_level_2_parent", "xenium_level_3"])

# ---- sheet: snRNA-seq subpopulations -------------------------------------------------------------------------------
lineage = {**{k: "Astrocytes" for k in ["A0", "AR1", "AR2", "WMAs", "ARPs", "SVZCs"]},
           **{k: "Microglia / macrophages" for k in ["MH", "MH_HSP", "DAM", "M1", "PM"]},
           **{k: "Oligodendroglia" for k in ["MOL-A", "MOL-B", "MOL-F", "MOL-G", "PDAO-1", "PDAO-2", "PDAO-3",
                                             "immOL-A", "immOL-B", "immOL-C", "COPs", "OPCs-A", "OPCs-C", "OPCs-D", "PDAOPCs"]},
           **{k: "Vascular" for k in ["Endothelial", "Pericytes", "VLMCs", "Fibroblasts"]},
           **{k: "Lymphocytes" for k in ["B_cells", "NK_cells", "CD8_TRMM", "CD8_TRME", "CD4_TM"]}}
scsub = pd.DataFrame([{"sn_subpopulation": k, "lineage": lineage.get(k, ""), "hex": v.upper()}
                      for k, v in style.SUBTYPE_COLORS.items()])

# ---- sheet: other palettes -----------------------------------------------------------------------------------------
other = []
for name, d in [("Donor group (snRNA-seq)", style.GROUP_COLORS), ("Condition", style.CONDITION_COLORS),
                ("Condition (Fullard UMAPs only)", style.CONDITION_COLORS_UMAP),
                ("Spatial donor group (Xenium leiden)", style.SPATIAL_GROUP_COLORS),
                ("Xenium tissue domain (domain_annotated)", style.DOMAIN_COLORS),
                ("Fullard region", style.REGION_COLORS_FULLARD)]:
    other += [{"palette": name, "category": k, "hex": v.upper()} for k, v in d.items()]
other = pd.DataFrame(other)

readme = pd.DataFrame({"item": [
    "Cell classes", "Xenium subtypes", "snRNA subtypes", "Other palettes", "Not used", "Generated by"], "note": [
    "level_2 classes; same names and colours in snRNA-seq ('population') and Xenium ('level_2'). Source: col_lv2, analysis/06_donor_stratification/0_patient_stratification.ipynb.",
    "Xenium level_3 with manuscript colours (MANUSCRIPT_COLOR_DICT, st_exploration/.../prototype_glial_figure.py). Aliases: WMA→WMAs, ARP→ARPs, MH-HSP→MH_HSP.",
    "snRNA-seq glial / vascular / lymphocyte subpopulations (analysis/_shared/style.py SUBTYPE_COLORS).",
    "Donor groups, condition, spatial groups, tissue domains, Fullard regions (style.py).",
    "Colours stored inside the Xenium h5ad (uns level_2_colors / level_3_colors) are scanpy defaults, shown only for reference.",
    "analysis/16_figures_tables_reports/60_export_color_maps.py"]})

xlsx = OUT / "manuscript_color_maps.xlsx"
with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
    for name, df in [("README", readme), ("Cell classes", classes), ("Xenium subtypes", xsub),
                     ("snRNA subtypes", scsub), ("Other palettes", other)]:
        df.to_excel(w, sheet_name=name, index=False)
        ws = w.sheets[name]
        from openpyxl.styles import PatternFill
        cols = list(df.columns)
        for j, col in enumerate(cols, 1):
            width = max([len(str(col))] + [len(str(x)) for x in df[col]]) + 2
            ws.column_dimensions[ws.cell(1, j).column_letter].width = min(width, 110)
        if "hex" in cols:   # swatch: fill the hex cell with its colour
            j = cols.index("hex") + 1
            for i, h in enumerate(df["hex"], 2):
                ws.cell(i, j).fill = PatternFill("solid", fgColor=h.lstrip("#"))

d = {"cell_classes": dict(zip(classes.cell_class, classes.hex)),
     "xenium_level3": dict(zip(xsub.xenium_level_3, xsub.hex)),
     "sn_subpopulations": dict(zip(scsub.sn_subpopulation, scsub.hex)),
     **{p: dict(zip(g.category, g.hex)) for p, g in other.groupby("palette", sort=False)}}
(OUT / "manuscript_color_maps.json").write_text(json.dumps(d, indent=2))
with open(OUT / "manuscript_color_maps.py", "w") as fh:
    fh.write('"""Manuscript colour codes (generated by analysis/16_figures_tables_reports/60_export_color_maps.py)."""\n\n')
    for k, v in [("CELL_CLASS_COLORS", d["cell_classes"]), ("XENIUM_LEVEL3_COLORS", d["xenium_level3"]),
                 ("SN_SUBPOPULATION_COLORS", d["sn_subpopulations"])]:
        fh.write(f"{k} = {json.dumps(v, indent=4)}\n\n")
print(classes.to_string()); print(xsub[xsub.source.str.startswith("h5ad")].to_string()); print("wrote", xlsx)
