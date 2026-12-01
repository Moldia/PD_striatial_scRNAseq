"""Build the analysis documentation of the repositories from the script inventory and the final layout:
  snRNA-seq repo: docs/ANALYSIS_CATALOGUE.md, analysis/README.md (index of every file), analysis/<folder>/README.md
  Xenium repo:    docs/SPATIAL_SCRIPTS_CATALOGUE.md
Inputs: _inventory/B_revision_scripts.csv (one row per numbered script), the layout maps written by restructure.py,
docs/FIGURE_TO_CODE.md (panels per file). Raw donor IDs are replaced by manuscript codes."""
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

W = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_repos_integration")
SC, XE = W / "PD_striatial_scRNAseq", W / "PD_striatal_xenium"
sys.path.insert(0, str(W / "_tools"))
from restructure import SC_TOPICS  # noqa: E402

KEY = {r["raw_id"]: r["code"] for r in csv.DictReader(open(W / "_private/donor_codes.tsv"), delimiter="\t")}
ID_RE = re.compile(r"(?<![A-Za-z0-9.#/])(" + "|".join(sorted(KEY, key=len, reverse=True)) + r")(?![0-9.])")
anon = lambda s: ID_RE.sub(lambda m: KEY[m.group(1)], str(s))
def cell(s):
    s = anon(s).replace("|", "/").replace("\n", " ")
    for a, b in [("../sc_exploration/results/", "results/"), ("revision/scratch/", "scratch/"), ("sc_exploration/", ""),
                 ("revision/", "")]:
        s = s.replace(a, b)
    return s

layout = json.load(open(W / "_stage/layout_map_sc.json"))          # old mirror path -> new path
new_of = {Path(o).name: n for o, n in layout.items() if n}

# ---- panels per file, from the figure map (column 3 = code)
panels = defaultdict(list)
f2c = (SC / "docs/FIGURE_TO_CODE.md").read_text()
section = ""
for line in f2c.splitlines():
    if line.startswith("## "):
        section = line[3:]
    if not line.startswith("| ") or line.startswith("| Panel") or line.startswith("|---"):
        continue
    parts = [p.strip() for p in line.strip("|").split("|")]
    if len(parts) < 3:
        continue
    pan = parts[0] if not section.startswith("Response") else f"{parts[0]} {parts[1]}".strip()
    for name in set(re.findall(r"([\w&-]+\.(?:py|R|ipynb))", " ".join(parts[1:4]))):
        if pan not in panels[name]:
            panels[name].append(pan)


def fmt_panels(name):
    p = panels.get(name, [])
    return ", ".join(p[:12]) + (" …" if len(p) > 12 else "") if p else "—"


# ---- numbered scripts (inventory)
d = pd.read_csv(W / "_inventory/B_revision_scripts.csv").fillna("")
d = d[d.location == "scripts"].copy()
present = {Path(n).name: n for n in layout.values() if n and n.startswith("analysis/")}
d = d[d.script.isin(present)].copy()
for name in sorted(set(present) - set(d.script)):
    if Path(name).suffix in (".py", ".R", ".html") and re.match(r"^\d", name):
        src = (SC / present[name]).read_text()
        doc = src.split('"""')
        d.loc[len(d)] = dict(script=name, location="scripts", step=name.split("_")[0], purpose=(doc[1].strip().splitlines() or ["?"])[0] if len(doc) > 1 else "?",
                             modality="?", main_inputs="?", outputs="?", upstream_scripts="?", slurm_env="?", final_panels="?", status="?", notes="")
d["folder"] = d.script.map(lambda s: present[s].split("/")[1])

# ---- first-round notebooks and other files (hand-written descriptions)
NB = {
    "QC_full_pipeline.ipynb": ("J. M. Barba-Reyes", "first round", "Nucleus QC: metrics, Scrublet doublets, thresholds, counts–genes deviation, marker-contamination flags"),
    "loompy_to_anndata.ipynb": ("S. Marco Salas", "first round", "Converts the loom files to h5ad and combines glia, neurons and a reference object; the only record of how the combined snRNA-seq object was assembled"),
    "process_to_anndata.ipynb": ("S. Marco Salas", "exploratory", "Combining objects and first astrocyte clustering trials"),
    "Astrocytes_Clustering_pipeline.ipynb": ("J. M. Barba-Reyes", "first round", "Astrocyte HVGs, PCA, Harmony (batch), Louvain with re-splits, PAGA"),
    "Microglia_Clustering_pipeline.ipynb": ("J. M. Barba-Reyes", "first round", "Microglia HVGs, PCA, Harmony (batch), Louvain, PAGA"),
    "Astrocytes_Annotation_pipeline.ipynb": ("J. M. Barba-Reyes", "first round", "Astrocyte markers (pairwise Wilcoxon) and cluster → A0/AR1/AR2/WMA/ARP/SVZC/EC labels"),
    "Microglia_Annotation_pipeline.ipynb": ("J. M. Barba-Reyes", "first round", "Microglia markers and cluster → MH/MH_HSP/M1/DAM/PM labels, dendrogram"),
    "4_match_celltypes_with_martirosyan.ipynb": ("S. Marco Salas", "first round", "Similarity of the subpopulations to the Martirosyan substantia nigra atlas"),
    "4_match_celltypes_with_siletti.ipynb": ("S. Marco Salas", "first round", "Similarity of the subpopulations to the Siletti non-neuronal atlas"),
    "Astrocytes_Compositional_Analysis_CLR.ipynb": ("J. M. Barba-Reyes", "first round", "Astrocyte CLR composition, PD vs control and sex per region"),
    "Microglia_Compositional_Analysis_CLR.ipynb": ("J. M. Barba-Reyes", "first round", "Microglia CLR composition, PD vs control per region"),
    "Astrocytes_Hotspot_Analysis.ipynb": ("J. M. Barba-Reyes", "first round", "Tests of precomputed Hotspot module scores between astrocyte subpopulations"),
    "2_module_matching_sc_st.ipynb": ("S. Marco Salas", "first round", "Gene overlap between snRNA-seq and Xenium Hotspot modules"),
    "0_patient_stratification.ipynb": ("S. Marco Salas", "first round", "First donor groups (AR1/AR2 > 10% of astrocytes) and composition plots; writes `complete_glia_with_patient_groups.h5ad`, the input of all numbered steps"),
    "patpy_sc.ipynb": ("S. Marco Salas", "exploratory", "GloScope sample representation trial on snRNA-seq"),
    "patpy_sc-astros.ipynb": ("S. Marco Salas", "exploratory", "GloScope trial on astrocytes"),
    "patpy_sc-compositional.ipynb": ("S. Marco Salas", "exploratory", "GloScope / compositional representation trial"),
    "Astrocytes_DEA_scanpy_Region.ipynb": ("J. M. Barba-Reyes", "first round", "Astrocyte PD vs control Wilcoxon DE (cell level) and overlap with markers"),
    "Microglia_DEA_scanpy_Region.ipynb": ("J. M. Barba-Reyes", "first round", "Microglia PD vs control Wilcoxon DE and overlap with markers"),
    "1_deg_between_patient_groups-Copy1.ipynb": ("S. Marco Salas", "first round", "Group vs PD Wilcoxon DE, tiers, Venn/UpSet, GO"),
    "5_deg_striatum_vs_caudate.ipynb": ("S. Marco Salas", "first round", "Caudate vs putamen DE in controls"),
    "Astrocytes_Parkinson.ipynb": ("J. M. Barba-Reyes", "first round", "KEGG Parkinson's disease gene-set score by astrocyte subpopulation"),
    "Microglia_Parkinson.ipynb": ("J. M. Barba-Reyes", "first round", "KEGG Parkinson's disease gene-set score by microglia subpopulation"),
    "Astrocytes_GRNs_Analysis.ipynb": ("J. M. Barba-Reyes", "first round", "pySCENIC regulons in astrocytes"),
    "Glia_LIANA.ipynb": ("J. M. Barba-Reyes", "first round", "LIANA astrocyte × microglia communication (its specificity filter was inverted; see docs/KNOWN_ISSUES.md)"),
    "liana_deg_conditions.ipynb": ("S. Marco Salas", "exploratory", "LIANA + pyDESeq2 + decoupler by condition"),
    "liana_deg_Reactivity.ipynb": ("S. Marco Salas", "exploratory", "LIANA + pyDESeq2 by Reactive group"),
    "liana_deg_UPR.ipynb": ("S. Marco Salas", "exploratory", "LIANA + pyDESeq2 by UPR group"),
    "Glia_Braak_association_analysis.ipynb": ("J. M. Barba-Reyes", "first round", "CLR composition vs Braak stage (legacy column; redone in step 19)"),
    "3_match_modules_to_multiregion_pd.ipynb": ("S. Marco Salas", "first round", "Projects the modules onto the multi-region atlas; writes `multiregion_sc/*_with_modules.h5ad`"),
    "6_xenium_panel_sufficiency.ipynb": ("S. Marco Salas", "revision", "Figures of the panel-sufficiency checks 6–8"),
    "sccelffie.ipynb": ("S. Marco Salas", "exploratory", "scCellFie metabolic task scores"),
    "0_download_gse68719.ipynb": ("S. Marco Salas", "exploratory", "Downloads bulk RNA-seq GSE68719"),
    "1_signature_scoring.ipynb": ("S. Marco Salas", "exploratory", "Scores the programs in bulk RNA-seq (composition confounds it; not used)"),
    "_build_notebooks.py": ("S. Marco Salas", "revision", "Builds the executed notebooks of steps 01–09 and 19"),
}
for name in present:
    if re.match(r"^\d{2}_.*\.ipynb$", name) and name not in NB:
        NB[name] = ("S. Marco Salas", "revision", f"Executed notebook showing the results of step {name[:2]}")
PANEL_CHECKS = "Panel-sufficiency check (classifier, silhouette, UMAP/Harmony sweep, signature concordance or composition divergence)"
STATUS_WHY = {
    "manuscript": "in a figure panel or table, or needed to make one",
    "response-only": "cited in the point-by-point response only",
    "additional": "computed but not placed; kept as additional analysis",
    "superseded": "replaced by a later step; kept for traceability",
    "infrastructure": "assembles figures, tables or reports",
}


def status_key(s):
    return next((k for k in STATUS_WHY if str(s).startswith(k)), "?")


UPSTREAM = {"QC_full_pipeline.ipynb", "loompy_to_anndata.ipynb", "Astrocytes_Clustering_pipeline.ipynb", "Microglia_Clustering_pipeline.ipynb",
            "Astrocytes_Annotation_pipeline.ipynb", "Microglia_Annotation_pipeline.ipynb", "0_patient_stratification.ipynb",
            "3_match_modules_to_multiregion_pd.ipynb"}
REDONE = {"Astrocytes_Compositional_Analysis_CLR.ipynb": "08", "Microglia_Compositional_Analysis_CLR.ipynb": "08",
          "Astrocytes_DEA_scanpy_Region.ipynb": "05, 13", "Microglia_DEA_scanpy_Region.ipynb": "05, 13",
          "1_deg_between_patient_groups-Copy1.ipynb": "05, 13", "Glia_Braak_association_analysis.ipynb": "19, 24",
          "Glia_LIANA.ipynb": "31a–c"}


def nb_status(name, origin):
    if origin == "exploratory":
        return "additional (exploratory)"
    if re.match(r"^\d{2}_.*\.ipynb$", name):
        return "results display"
    if name in UPSTREAM:
        return "upstream (makes the input objects)" + ("; manuscript" if panels.get(name) else "")
    if name in REDONE:
        return f"first round; redone in step {REDONE[name]}" + ("; manuscript" if panels.get(name) else "")
    return "manuscript" if panels.get(name) else ("additional" if origin == "first round" else "response-only")


# ---- per-folder READMEs and the index
index = ["# analysis/", "",
         "Every file of the analysis, by folder, in the order of the paper. **Origin**:",
         "- `first round`: notebooks of the analysis before peer review;",
         "- `revision`: numbered steps added or redone during the revision;",
         "- `exploratory`: early trials, not used in the paper.",
         "",
         "**Paper** lists the panels each file makes (from `docs/FIGURE_TO_CODE.md`; RF = Response Figure, ST = Supplementary Table). "
         "**Status** is explained in `docs/ANALYSIS_CATALOGUE.md`.", ""]
by_folder = defaultdict(list)
for name, newp in sorted(present.items(), key=lambda x: x[1]):
    folder = newp.split("/")[1]
    if name.endswith(".md"):
        continue
    if name in NB:
        who, origin, what = NB[name]
        by_folder[folder].append((name, origin, who, what, fmt_panels(name), nb_status(name, origin)))
    elif name in set(d.script):
        r = d[d.script == name].iloc[0]
        by_folder[folder].append((name, "revision", "S. Marco Salas", cell(r.purpose), fmt_panels(name), status_key(r.status)))
    elif re.match(r"^[678][a-g]?_", name):
        by_folder[folder].append((name, "revision", "S. Marco Salas", PANEL_CHECKS, fmt_panels(name), "response-only"))
    elif folder in ("_shared", "_checks", "color_maps"):
        continue
    else:
        by_folder[folder].append((name, "?", "?", "?", fmt_panels(name), "?"))

order = list(SC_TOPICS)
for folder in order:
    rows = by_folder.get(folder, [])
    lines = [f"# {folder}", "", SC_TOPICS[folder], "",
             "| file | origin | author | what it does | paper | status |", "|---|---|---|---|---|---|"]
    for name, origin, who, what, pan, st in rows:
        lines.append(f"| [`{name}`]({name}) | {origin} | {who} | {what} | {pan} | {st} |")
    lines += ["", "Run order, inputs and outputs of the numbered steps: `docs/ANALYSIS_CATALOGUE.md` and `docs/PIPELINE_ORDER.md`. "
              "Panel-by-panel map: `docs/FIGURE_TO_CODE.md`."]
    (SC / "analysis" / folder / "README.md").write_text("\n".join(lines) + "\n")
    index += [f"## [{folder}]({folder}/)", "", SC_TOPICS[folder], "",
              "| file | origin | what it does | paper | status |", "|---|---|---|---|---|"]
    index += [f"| `{n}` | {o} | {w} | {p} | {s} |" for n, o, _, w, p, s in rows] + [""]
index += ["## [_shared](_shared/)", "", "`common.py` (paths, metadata loader, donor codes, unit table, BH correction, `glia_counts()` fix for the stored counts), "
          "`style.py` (Arial, editable-PDF settings, manuscript palettes), `color_maps/` (exported colour codes).", "",
          "## [_checks](_checks/)", "", "Small check scripts used during the revision: input audits (QC columns, counts layer, sex labels, label transfer), "
          "ID and font audits, quick looks at single results, and `getlibs.py`, which downloads the gene-set libraries that several steps need.", ""]
(SC / "analysis/README.md").write_text("\n".join(index) + "\n")
(SC / "analysis/_shared/README.md").write_text("# _shared\n\nShared code imported by every step: `common.py` (paths, metadata loader, donor codes, "
    "helpers), `style.py` (fonts, palettes, editable PDFs) and the manuscript colour maps (`color_maps/`). Scripts make this folder importable "
    "with one `sys.path` line at their top.\n")
(SC / "analysis/_checks/README.md").write_text("# _checks\n\nAd-hoc check scripts written during the revision. They are not pipeline steps, "
    "except `getlibs.py`, which downloads the gene-set libraries (Enrichr GO BP 2023, Reactome 2024, Hallmark 2020, KEGG 2021, WikiPathways 2024) "
    "that steps 22b, 24d, 28_fig4_de, 30b, 32b, 32e, 35a_reactivity, 35e, 36c, 43 and 58 read. The others audit inputs (QC columns, counts layer, "
    "sex labels, label transfer), donor IDs and fonts, or redraw single report figures.\n")

# ---- catalogue
lines = ["# Analysis catalogue (numbered steps)", "",
         "Every numbered script, by folder. Each row gives what the script does, which data it uses, what it writes, which steps must run first, "
         "the environment, where its output was used during the revision (working figure numbers; the final map is `docs/FIGURE_TO_CODE.md`) and its status:", ""]
lines += [f"- **{k}**: {v}." for k, v in STATUS_WHY.items()]
lines += ["", "Abbreviations: GLIA_H5AD = `complete_glia_with_patient_groups.h5ad`; GLIA_OBS = `Glia_OBS_1125_v2.csv`; META = donor metadata sheet (restricted); "
          "MODS = Hotspot module gene lists (`modules_sc/`); CELLSC = `results/02_cell_scores/glia_astro_micro_cell_scores.parquet`; XEN_DOM / XEN_SREPC / XEN_SREP = "
          "Xenium objects from the Xenium repository; FULLARD = multi-region atlas with module scores; EXTV = external datasets; DEIN/DEOUT = `results/05_de/inputs|out`. "
          "Environments: rsc = rapids_singlecell, mast_rev (R), deck_rev, liana (`envs/`).", ""]
counts = d.status.map(status_key).value_counts().to_dict()
lines += ["Counts by status: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())), ""]
for folder in ["_shared"] + order:
    sub = d[d.folder == folder].sort_values("script")
    if sub.empty:
        continue
    lines += [f"## {folder}", "", SC_TOPICS.get(folder, "Shared code."), "",
              "| script | what it does | modality | inputs | outputs | needs first | env / SLURM | used in | status | notes |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in sub.iterrows():
        lines.append("| " + " | ".join(cell(c) for c in [f"`{r.script}`", r.purpose, r.modality, r.main_inputs, r.outputs, r.upstream_scripts,
                                                          r.slurm_env, r.final_panels, r.status, r.notes]) + " |")
    lines.append("")
(SC / "docs/ANALYSIS_CATALOGUE.md").write_text("\n".join(lines) + "\n")

# ---- Xenium repo catalogue
xl = json.load(open(W / "_stage/layout_map_xe.json"))
xs = {Path(n).name: n for n in xl.values() if n and n.startswith("notebooks/") and n.endswith(".py")}
rows = d[d.script.isin(xs)].sort_values("script")
out = ["# Spatial analysis scripts", "",
       "Numbered steps of the shared pipeline that use the Xenium data, by folder. The same files are part of the full pipeline in "
       "Moldia/PD_striatial_scRNAseq, which also has `docs/FIGURE_TO_CODE.md`, `docs/PIPELINE_ORDER.md` and `docs/KNOWN_ISSUES.md`.", "",
       "| script | folder | what it does | inputs | outputs | needs first | paper | status |", "|---|---|---|---|---|---|---|---|"]
for _, r in rows.iterrows():
    out.append("| " + " | ".join(cell(c) for c in [f"`{r.script}`", f"`{Path(xs[r.script]).parent}`", r.purpose, r.main_inputs, r.outputs,
                                                     r.upstream_scripts, fmt_panels(r.script), status_key(r.status)]) + " |")
(XE / "docs").mkdir(exist_ok=True)
(XE / "docs/SPATIAL_SCRIPTS_CATALOGUE.md").write_text("\n".join(out) + "\n")
print("folders:", {k: len(v) for k, v in by_folder.items()})
print("unknown rows:", [(f, r[0]) for f, rs in by_folder.items() for r in rs if r[1] == "?"])
