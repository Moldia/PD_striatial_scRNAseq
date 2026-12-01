"""Build docs/ANALYSIS_CATALOGUE.md (snRNA-seq repo) and revision/README_spatial_catalogue (Xenium repo)
from the script inventory (_inventory/B_revision_scripts.csv). Raw donor IDs are replaced by codes."""
import csv
import re
from pathlib import Path

import pandas as pd

W = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_repos_integration")
PROJ = Path("/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum")
KEY = {r["raw_id"]: r["code"] for r in csv.DictReader(open(W / "_private/donor_codes.tsv"), delimiter="\t")}
ID_RE = re.compile(r"(?<![A-Za-z0-9.#/])(" + "|".join(sorted(KEY, key=len, reverse=True)) + r")(?![0-9.])")
anon = lambda s: ID_RE.sub(lambda m: KEY[m.group(1)], str(s))

d = pd.read_csv(W / "_inventory/B_revision_scripts.csv").fillna("")
d = d[d.location == "scripts"].copy()
d = d[d.script.isin(set(present0 := [p.name for p in (W / "PD_striatial_scRNAseq/revision/scripts").glob("*")]))].copy()
present = sorted(p.name for p in (W / "PD_striatial_scRNAseq/revision/scripts").glob("*") if p.suffix in {".py", ".R", ".html"})
missing = [p for p in present if p not in set(d.script)]
for p in missing:   # scripts added after the inventory was made
    doc = (PROJ / "revision/scripts" / p).read_text().split('"""')
    purpose = doc[1].strip().splitlines()[0] if len(doc) > 1 else "?"
    d.loc[len(d)] = dict(script=p, location="scripts", step=p.split("_")[0], purpose=purpose, modality="?",
                         main_inputs="?", outputs="?", upstream_scripts="?", slurm_env="?", final_panels="?",
                         status="infrastructure" if p.startswith(("66", "67")) else "?", notes="added after inventory")

THEMES = [  # (title, why it exists, regex on script name)
    ("Shared code", "Paths, metadata loader, donor codes, palettes and figure style used by every step.", r"^(common|style)\.py"),
    ("A. Donor metadata and cohort", "Reviewer requests for complete donor metadata, covariates and the cohort table (R1.1–1.4, R1.10, R3).",
     r"^(01_|33c_|35a_th|55_|36_pmi)"),
    ("B. Program scores and donor × region classification", "Re-derivation of the UPR-high / Reactive donor groups per donor × region with 11 classification schemes and a consensus (R1.8, R1.13, R3).",
     r"^(02_|02b_|03|04_|30_classification|47_classification|12_)"),
    ("C. Differential expression (MAST with donor random effect; edgeR pseudobulk)", "Replaces the original cell-level Wilcoxon DE; donor-aware models (R1.9, R3).",
     r"^(05|13|28_fig4|34_fig2|58|32d|32e|38b)"),
    ("D. Composition, subtype abundance and regions", "CLR composition with BH correction, caudate vs putamen, batch vs donor checks (R3, R1.8).",
     r"^(08_|28_batch|34[a-f]_|65_|64_)"),
    ("E. Program biology (UPR branches, KEGG PD, alternative reactivity sets, regulons)", "Follow-ups on what the programs are (R2.2, R1.11).",
     r"^(09|43|35a_reactivity|35b_score|35c_alt|35d_alt|61)"),
    ("F. Neuropathology: Lewy body Braak, amyloid, TH, nigral pathology, genetics, sex", "Co-pathology and clinical correlates (R1.3, R1.4, R1.10, R2 minor).",
     r"^(19_|24|20|22|23|35a_th|35b_th|35c_nig|35d_th|35e|39|42_|32_sex|46)"),
    ("G. External cohorts and multi-region atlas", "Replication of the programs in public PD datasets and the Fullard/Prashant multi-region atlas (R1.12, R2.4).",
     r"^(06|14_|16|17_|29_copath|29e|29f|29g|30[a-g]_menon|30d_compare|31_menon|33_menon|37_|40|52_fig6|54_)"),
    ("H. Astrocyte–microglia coupling and cell communication", "Correspondence of astrocyte and microglia states; corrected LIANA analysis (R1.16).",
     r"^(30a_state|30b_astro|30c_corr|31[a-c]_|36[a-d]_)"),
    ("I. Annotation quality, Xenium panel sufficiency and snRNA-seq vs Xenium agreement", "Cluster stability, reference benchmarks, label transfer to Xenium (R1.6, R1.8, R1.11).",
     r"^(26|29[a-d]_|59|63_)"),
    ("J. Xenium spatial analyses", "Spatial donor groups, sources of variation, vascular proximity, neurons, domains (R1.7, R1.8, R1.10).",
     r"^(19b|21_|27|32a|32b|32c|44|45_|48_|49|50|53_|56_|57_)"),
    ("K. Data audits", "Checks of the input objects that changed downstream analyses (counts layer, sex labels).", r"^(38[acd]_|41)"),
    ("L. Figures, tables, reports (infrastructure)", "Assembly of manuscript/response figures and tables, report, deck, audits. No new statistics.",
     r"^(10_|11_|15_|18_|25_|33_reorg|33b_|47_figure|51_|52_fig2e|35_fig2|60_|62_|66_|67_|99_)"),
]


def theme(s):
    for t, _, rx in THEMES:
        if re.search(rx, s):
            return t
    return "M. Other"


d["theme"] = d.script.map(theme)

STATUS_WHY = {
    "manuscript": "Produces, or is a required upstream step of, a placed main/Extended Data panel or Supplementary Table.",
    "response-only": "Cited in the point-by-point response (Response Figure or numbers in the text); not placed in the manuscript.",
    "additional": "Computed during the revision but not placed; kept as additional analysis (it informed decisions or answers follow-up questions).",
    "superseded": "Replaced by a later step (named in the row); kept so earlier numbers in the response history can be traced.",
    "infrastructure": "Builds figures, tables or reports from results; no new analysis.",
}


def status_key(s):
    return next((k for k in STATUS_WHY if str(s).startswith(k)), "?")


lines = ["# Analysis catalogue (revision code)", "",
         "Every script in `revision/scripts/`, grouped by question. Each row says what the script does, which data it uses, "
         "what it writes, which steps must run first, and where its output ends up. The **status** column says why the script is in "
         "the repository even when its result is not in the paper:", ""]
for k, v in STATUS_WHY.items():
    lines.append(f"- **{k}**: {v}")
lines += ["", "Abbreviations for inputs: GLIA_H5AD = snRNA-seq glia/non-neuronal object `complete_glia_with_patient_groups.h5ad`; "
          "GLIA_OBS = `Glia_OBS_1125_v2.csv`; META = donor metadata sheet (`Human_Samples_Combined_Metadata_v3.xlsx`, not public); "
          "MODS = snRNA Hotspot module gene lists (`modules_sc/`); CELLSC = `results/02_cell_scores/glia_astro_micro_cell_scores.parquet`; "
          "XEN_DOM / XEN_SREPC / XEN_SREP = Xenium objects (all cells with domains / grey-matter cells / GloScope representation) from the "
          "Xenium repository; FULLARD = multi-region atlas with module scores; EXTV = external datasets; DEIN/DEOUT = `results/05_de/inputs|out`. "
          "Environments: rsc = rapids_singlecell (Python), mast_rev (R), deck_rev, liana (see `envs/`). "
          "The `used in` column records where each output went during the revision and may use working figure numbers; `docs/FIGURE_TO_CODE.md` is the authoritative map to the final figures.", ""]

counts = d.assign(s=d.status.map(status_key)).groupby("s").size().to_dict()
lines += ["Counts by status: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())), ""]

order = [t for t, _, _ in THEMES] + ["M. Other"]
why = {t: w for t, w, _ in THEMES}
for t in order:
    sub = d[d.theme == t].sort_values("script")
    if sub.empty:
        continue
    lines += [f"## {t}", "", why.get(t, ""), "",
              "| script | what it does | modality | inputs | outputs | needs first | env / SLURM | used in | status | notes |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in sub.iterrows():
        cells = [f"`{r.script}`", r.purpose, r.modality, r.main_inputs, r.outputs, r.upstream_scripts, r.slurm_env,
                 r.final_panels, r.status, r.notes]
        lines.append("| " + " | ".join(anon(c).replace("|", "/").replace("\n", " ") for c in cells) + " |")
    lines.append("")

out = W / "PD_striatial_scRNAseq/docs/ANALYSIS_CATALOGUE.md"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text("\n".join(lines) + "\n")

# Xenium repo: same rows, restricted to the scripts published there
xe_scripts = {p.name for p in (W / "PD_striatal_xenium/revision/scripts").glob("*")}
xs = d[d.script.isin(xe_scripts)].sort_values("script")
xl = ["# Spatial revision scripts: catalogue", "",
      "Rows copied from the full catalogue in the snRNA-seq repository (`docs/ANALYSIS_CATALOGUE.md`).", "",
      "| script | what it does | modality | inputs | outputs | needs first | used in | status |", "|---|---|---|---|---|---|---|---|"]
for _, r in xs.iterrows():
    xl.append("| " + " | ".join(anon(c).replace("|", "/") for c in [f"`{r.script}`", r.purpose, r.modality, r.main_inputs, r.outputs,
                                                                       r.upstream_scripts, r.final_panels, r.status]) + " |")
(W / "PD_striatal_xenium/revision/CATALOGUE.md").write_text("\n".join(xl) + "\n")
print(d.theme.value_counts().to_string()); print("missing from inventory:", missing)
