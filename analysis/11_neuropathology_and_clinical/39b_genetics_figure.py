"""R2.1 figure (F40): genetic information available for the 56 donors and carrier status by donor group.
Reads results/39_genetics/ (39a). Writes figures/F40_genetics_carriers.pdf/.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from scipy import stats

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES  # noqa: E402
from style import apply_style, save_figure, GROUP_COLORS, CONDITION_COLORS, INK, MUTED  # noqa: E402

apply_style()
plt.rcParams.update({"xtick.labelsize": 6.5, "ytick.labelsize": 6.5})
IN = RESULTS / "39_genetics"
d = pd.read_csv(IN / "donor_genetics.csv")
bg = pd.read_csv(IN / "brain_bank_background_rates.csv")
GROUPS = ["UPR", "Reactive", "Other", "Unclassified"]
GLABEL = {"UPR": "UPR-associated", "Reactive": "Reactive", "Other": "Homeostatic", "Unclassified": "Unclassified"}
BANK = {"UK-BB": "Parkinson's UK\nBrain Bank", "Harvard": "MADRC\n(Harvard)", "NIH": "NIH\nNeuroBioBank"}

# tile states
C_NA, C_HOT, C_FULL, C_VUS, C_PATH = "#ffffff", "#d9d9d9", "#8c8c8c", "#f4a259", "#b2182b"
fig = plt.figure(figsize=(7.2, 7.4))
gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], width_ratios=[1, 1, 1], hspace=0.8, wspace=0.55)

# ---- A: genetic information per bank --------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 0])
cats = [("WGS + genotyping arrays", "#4d4d4d"), ("genotyping arrays only", "#a6a6a6"),
        ("APOE genotype only", "#d9d9d9"), ("none", "#f2f2f2")]


def cat(r):
    if r.wgs:
        return cats[0][0]
    if r.nba or r.lrrk2_array:
        return cats[1][0]
    if pd.notna(r.APOE):
        return cats[2][0]
    return cats[3][0]


d["data_cat"] = d.apply(cat, axis=1)
banks = ["UK-BB", "Harvard", "NIH"]
for i, b in enumerate(banks):
    left = 0
    for c, col in cats:
        n = int(((d.origin == b) & (d.data_cat == c)).sum())
        if n:
            ax.barh(i, n, left=left, color=col, edgecolor="white", linewidth=0.8, height=0.65)
            ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=6.5,
                    color="white" if col == "#4d4d4d" else INK)
        left += n
ax.set_yticks(range(3), [BANK[b] for b in banks], fontsize=6.5)
ax.invert_yaxis()
ax.set_xlabel("Donors", fontsize=7)
ax.set_title("Genetic information available", fontsize=7.5, loc="left")
ax.legend(handles=[Patch(color=c, label=l) for l, c in cats], fontsize=5.5, frameon=False, loc="lower right")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

# ---- B: donor x gene matrix (Parkinson's UK donors) ------------------------------------------------------------
ax = fig.add_subplot(gs[0, 1:])
u = d[d.origin == "UK-BB"].copy()
u["g"] = pd.Categorical(u.group, GROUPS, ordered=True)
u = u.sort_values(["g", "condition", "code"], ascending=[True, False, True]).reset_index(drop=True)
rows = ["WGS", "NeuroBooster array", "LRRK2 SNP array", "GBA1", "LRRK2", "SNCA", "Other PD genes"]


def tile(r, row):
    if row == "WGS":
        return C_FULL if r.wgs else C_NA
    if row == "NeuroBooster array":
        return C_FULL if r.nba else C_NA
    if row == "LRRK2 SNP array":
        return C_FULL if r.lrrk2_array else C_NA
    if row == "GBA1":
        return {"carrier": C_PATH, "non-carrier (WGS)": C_FULL, "non-carrier (NBA)": C_HOT}.get(r.GBA1, C_NA)
    if row == "LRRK2":
        return {"G2019S carrier": C_PATH, "rare variant (VUS)": C_VUS, "non-carrier (WGS)": C_FULL,
                "non-carrier (G2019S)": C_HOT}.get(r.LRRK2, C_NA)
    if row == "SNCA":
        return {"carrier": C_PATH, "no point variant (WGS)": C_FULL}.get(r.SNCA, C_NA)
    if row == "Other PD genes":
        if not r.wgs:
            return C_NA
        if r.PRKN_pathogenic:
            return C_PATH
        return C_VUS if isinstance(r.other_rare_variants, str) and r.other_rare_variants else C_FULL


for j, r in u.iterrows():
    for i, row in enumerate(rows):
        y = i + (0.35 if i >= 3 else 0)
        ax.add_patch(Rectangle((j, y), 0.92, 0.92, facecolor=tile(r, row), edgecolor="#bdbdbd", linewidth=0.4,
                               hatch="////" if tile(r, row) == C_NA else None))
    ax.add_patch(Rectangle((j, -1.25), 0.92, 0.5, color=GROUP_COLORS[r.group], linewidth=0))
    ax.add_patch(Rectangle((j, -0.65), 0.92, 0.5, color=CONDITION_COLORS[r.condition], linewidth=0))
# variant labels
lab = {("E4", "Other PD genes"): "SETX", ("E5", "Other PD genes"): "DNMT1", ("E10", "Other PD genes"): "PRKN",
       ("F4", "Other PD genes"): "COL4A1", ("F6", "Other PD genes"): "TBK1", ("F3", "LRRK2"): "L119P"}
for j, r in u.iterrows():
    for i, row in enumerate(rows):
        if (r.code, row) in lab:
            ax.text(j + 0.46, i + 0.35 + 0.46, lab[(r.code, row)], rotation=90, ha="center", va="center",
                    fontsize=5, color="white" if tile(r, row) == C_PATH else INK)
ax.set_xlim(-0.2, len(u))
ax.set_ylim(len(rows) + 0.6, -1.4)
ax.set_yticks([-1.0, -0.4] + [i + 0.46 + (0.35 if i >= 3 else 0) for i in range(len(rows))],
              ["Donor group", "Condition"] + rows, fontsize=6.5)
for t in ax.get_yticklabels()[5:8]:
    t.set_fontstyle("italic")
ax.set_xticks(np.arange(len(u)) + 0.46, u.code, rotation=90, fontsize=6)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_title("Parkinson's UK Brain Bank donors (n = 21)", fontsize=7.5, loc="left")
leg = [Patch(facecolor=C_FULL, edgecolor="#bdbdbd", label="assayed / no variant (whole gene, WGS)"),
       Patch(facecolor=C_HOT, edgecolor="#bdbdbd", label="no variant at genotyped sites (array)"),
       Patch(facecolor=C_VUS, edgecolor="#bdbdbd", label="rare variant of uncertain significance"),
       Patch(facecolor=C_PATH, edgecolor="#bdbdbd", label="pathogenic variant"),
       Patch(facecolor=C_NA, edgecolor="#bdbdbd", hatch="////", label="not assessed")]
leg2 = [Patch(color=GROUP_COLORS[g], label=GLABEL[g]) for g in GROUPS] + \
       [Patch(color=CONDITION_COLORS[c], label=c) for c in ("PD", "Control")]
l1 = ax.legend(handles=leg, fontsize=5.5, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.2))
ax.add_artist(l1)
ax.legend(handles=leg2, fontsize=5.5, frameon=False, loc="upper left", bbox_to_anchor=(0.58, -0.2), ncol=2)

# ---- C: expected GBA1 carriers among the genotyped PD donors -----------------------------------------------------
ax = fig.add_subplot(gs[1, 0])
n = int(((d.condition == "PD") & (d.GBA1 != "not assessed")).sum())
rate = bg.loc[(bg.resource == "NBA") & (bg.donors == "PD"), "GBA1_rate"].item()
k = np.arange(0, 6)
for p, col, off, lbl in [(rate, "#7f7f7f", -0.2, f"brain bank PD donors ({rate:.1%})"),
                         (0.15, "#252525", 0.2, "European PD cohorts (15%)")]:
    ax.bar(k + off, stats.binom.pmf(k, n, p), width=0.38, color=col, label=lbl)
ax.annotate("observed: 0", xy=(-0.2, stats.binom.pmf(0, n, rate) + 0.01), xytext=(0.5, 0.56), fontsize=6.5,
            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=INK), color=INK)
ax.set_xticks(k)
ax.set_xlabel(f"GBA1 carriers among {n} genotyped PD donors", fontsize=7)
ax.set_ylabel("Probability", fontsize=7)
ax.legend(fontsize=5.5, frameon=False, loc="center right", bbox_to_anchor=(1.05, 0.62))
ax.set_ylim(0, 0.62)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

# ---- D: age at onset (PD donors, all banks) ----------------------------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
o = d[(d.condition == "PD") & d.age_onset.notna() & d.group.isin(GROUPS[:3])]
rng = np.random.default_rng(0)
mk = {"UK-BB": "s", "Harvard": "o", "NIH": "^"}
for i, g in enumerate(GROUPS[:3]):
    s = o[o.group == g]
    for b, sb in s.groupby("origin"):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(sb)), sb.age_onset, s=14, marker=mk[b],
                   color=GROUP_COLORS[g], edgecolor=INK, linewidth=0.4, zorder=3)
    ax.hlines(s.age_onset.median(), i - 0.28, i + 0.28, color=INK, lw=1)
ax.axhline(50, ls="--", lw=0.6, color=MUTED)
ax.text(-0.45, 50.5, "early onset", fontsize=5.5, color=MUTED, ha="left", va="bottom")
p = stats.kruskal(*[o.loc[o.group == g, "age_onset"] for g in GROUPS[:3]]).pvalue
ax.set_title(f"Kruskal-Wallis p = {p:.2f}", fontsize=6.5)
ax.set_xticks(range(3), [GLABEL[g] for g in GROUPS[:3]], rotation=30, ha="right", fontsize=6.5)
ax.set_ylabel("Age at onset (years)", fontsize=7)
ax.legend(handles=[plt.Line2D([], [], marker=mk[b], ls="", color="white", markeredgecolor=INK, markersize=4,
                              label=BANK[b].replace("\n", " ")) for b in mk], fontsize=5.2, frameon=False,
          loc="upper left", bbox_to_anchor=(0, -0.32))
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

# ---- E: APOE e4 (MADRC donors) -----------------------------------------------------------------------------------
ax = fig.add_subplot(gs[1, 2])
a = d[d.apoe4_carrier.notna() & d.group.isin(GROUPS[:3])]
ct = pd.crosstab(a.group, a.apoe4_carrier).reindex(GROUPS[:3]).fillna(0)
frac = ct[1.0] / ct.sum(axis=1)
ax.bar(range(3), frac, color=[GROUP_COLORS[g] for g in GROUPS[:3]], edgecolor=INK, linewidth=0.4, width=0.6)
for i, g in enumerate(GROUPS[:3]):
    ax.text(i, frac[g] + 0.01, f"{int(ct.loc[g, 1.0])}/{int(ct.loc[g].sum())}", ha="center", va="bottom", fontsize=6)
p = stats.chi2_contingency(ct.values)[1]
ax.set_title(f"χ² p = {p:.2f}", fontsize=6.5)
ax.set_xticks(range(3), [GLABEL[g] for g in GROUPS[:3]], rotation=30, ha="right", fontsize=6.5)
ax.set_ylabel("APOE ε4 carriers (fraction)", fontsize=7)
ax.set_ylim(0, 0.5)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

for lbl, a_ in zip("ABCDE", fig.axes):
    a_.text(-0.02, 1.06, lbl, transform=a_.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
save_figure(fig, FIGURES / "39_genetics" / "F40_genetics_carriers")
print("saved", FIGURES / "39_genetics" / "F40_genetics_carriers.pdf", "n genotyped PD =", n, "rate", rate)
