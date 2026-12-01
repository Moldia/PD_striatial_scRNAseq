"""28. Donor-specific biology or batch? Subpopulation frequencies across sequencing batches in the snRNA-seq data (R1.8).

Reviewer question (R1.8): the frequencies of A0, AR1 and AR2 range from ~0 to ~1 across samples; how were donor-specific batch
effects distinguished from biological changes?

Structure of the data. The snRNA-seq object carries `Batch` (the key given to Harmony when each lineage was subclustered,
Juanma's Astrocytes_/Microglia_Clustering_pipeline notebooks) and `sample` (donor x region). `Batch` is lineage specific
(oligodendrocytes and most OPCs are Batch 0, astrocytes and microglia are Batches 1-5) and, within a lineage, a property of the
sample: all nuclei of a sample's astrocytes (or microglia) lie in one Batch. Astrocyte samples: Batch 3 (41 samples; 33 UK-BB, 8
Harvard) and Batch 4 (39 samples, all Harvard) hold most of them, each with control and PD donors and both regions; Batch 2 has
10 (NIH and Harvard), Batches 1 and 5 have 1 and 3. Batch is therefore partly confounded with brain bank, and with the sample.

What can still be tested: if the near-0 and near-1 frequencies were batch artefacts they would sort by Batch. We therefore
(i) give the range of each fraction inside each Batch that holds >= 10 samples, (ii) test Batch effects while holding the brain
bank fixed (Harvard samples in Batch 3 vs Batch 4) and brain bank effects inside a Batch (Batch 3: Harvard vs UK-BB),
(iii) test PD vs control inside each Batch, (iv) follow the donors whose caudate and putamen were processed in different Batches,
and (v) count how many donors and Batches contribute to each subpopulation. Tests are on sample-level fractions (>= MIN_CELLS
nuclei of the lineage), are exploratory, and are not donor-aware (the PD vs control question is addressed in step 08).

Outputs (results/28_batch_checks, figures/28_batch_checks):
  design_batches.csv            samples, donors, condition, region and brain bank per Batch and lineage
  sample_fractions.csv          subtype fractions per sample, with Batch
  within_batch_ranges.csv       distribution of each fraction inside each Batch with >= 10 samples
  batch_tests.csv               Kruskal-Wallis / Mann-Whitney tests listed above
  cross_batch_donors.csv        donors with samples in two Batches: fractions per sample
  subtype_concentration.csv     effective number of donors and Batches per subpopulation (inverse Simpson index)
  F28_batch_vs_donor.pdf/.png   summary figure
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import kruskal, mannwhitneyu
from pathlib import Path

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, FIGURES, GLIA_OBS  # noqa: E402
from style import apply_style, save_figure, SUBTYPE_COLORS, CONDITION_COLORS, INK, MUTED  # noqa: E402

OUT = RESULTS / "28_batch_checks"
FIG = FIGURES / "28_batch_checks"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
LINEAGES = {"Astrocytes": ["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs"], "Microglia": ["MH", "MH_HSP", "M1", "DAM"]}
KEY = {"Astrocytes": ["A0", "AR1", "AR2"], "Microglia": ["MH", "MH_HSP", "M1"]}
MIN_CELLS = 100         # nuclei of the lineage per sample
MIN_SAMPLES = 10        # samples a Batch needs to be summarised on its own
BIG = [3, 4]            # the two Batches that hold most astrocyte and microglia samples


def load():
    o = pd.read_csv(GLIA_OBS, index_col=0)
    o["Subject"] = o["Subject"].astype(str)
    return o


def sample_table(o):
    """One row per sample and lineage: Batch (all nuclei of a lineage in a sample share it), metadata, subtype fractions."""
    out = []
    for lineage, subs in LINEAGES.items():
        x = o[(o["population"] == lineage) & o["subpopulations"].isin(subs)]
        t = x.groupby(["sample", "subpopulations"]).size().unstack(fill_value=0).reindex(columns=subs, fill_value=0)
        n = t.sum(axis=1)
        f = t.div(n, axis=0)
        bt = pd.crosstab(x["sample"], x["Batch"])
        f["n"], f["lineage"] = n, lineage
        f["Batch"], f["batch_purity"] = bt.idxmax(axis=1), bt.max(axis=1) / bt.sum(axis=1)
        meta = x.groupby("sample").agg(Subject=("Subject", "first"), Region=("Region", "first"), Origin=("Origin", "first"),
                                       Condition=("Condition", "first"))
        out.append(f.join(meta)[lambda d: d["n"] >= MIN_CELLS].reset_index())
    f = pd.concat(out, ignore_index=True)
    f.to_csv(OUT / "sample_fractions.csv", index=False)
    print("samples with >= %d nuclei: " % MIN_CELLS + ", ".join(f"{l} {int((f.lineage == l).sum())} (min Batch purity "
          f"{f[f.lineage == l].batch_purity.min():.2f})" for l in LINEAGES))
    return f


def design(f):
    rows = []
    for (lineage, b), g in f.groupby(["lineage", "Batch"]):
        rows.append(dict(lineage=lineage, Batch=b, samples=len(g), donors=g["Subject"].nunique(), PD=int((g.Condition == "PD").sum()),
                         Control=int((g.Condition == "Control").sum()), Caudate=int((g.Region == "Caudate").sum()),
                         Putamen=int((g.Region == "Putamen").sum()), Harvard=int((g.Origin == "Harvard").sum()),
                         UKBB=int((g.Origin == "UK-BB").sum()), NIH=int((g.Origin == "NIH").sum())))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "design_batches.csv", index=False)
    print(d.to_string(index=False))


def within_batch_ranges(f):
    rows = []
    for lineage, subs in KEY.items():
        for b, g in f[f.lineage == lineage].groupby("Batch"):
            if len(g) < MIN_SAMPLES:
                continue
            for k in subs:
                rows.append(dict(lineage=lineage, Batch=b, subtype=k, samples=len(g), donors=g["Subject"].nunique(),
                                 origins=",".join(sorted(g["Origin"].unique())), min=g[k].min(), q25=g[k].quantile(.25),
                                 median=g[k].median(), q75=g[k].quantile(.75), max=g[k].max(),
                                 n_below_5pct=int((g[k] < .05).sum()), n_above_50pct=int((g[k] > .5).sum()),
                                 n_above_80pct=int((g[k] > .8).sum())))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "within_batch_ranges.csv", index=False)
    print(r.round(3).to_string(index=False))


def mw(a, b):
    return mannwhitneyu(a, b)[1] if len(a) >= 3 and len(b) >= 3 else np.nan


def batch_tests(f):
    rows = []
    for lineage, subs in KEY.items():
        g = f[f.lineage == lineage]
        for k in subs:
            big = [x[k].values for _, x in g.groupby("Batch") if len(x) >= 5]
            rows.append(dict(lineage=lineage, subtype=k, test="Kruskal-Wallis across Batches with >= 5 samples", n=sum(len(x) for x in big),
                             p=kruskal(*big)[1]))
            h = g[g.Origin == "Harvard"]
            rows.append(dict(lineage=lineage, subtype=k, test="Harvard samples only: Batch 3 vs Batch 4 (Mann-Whitney)",
                             n=int(h.Batch.isin(BIG).sum()), p=mw(h[h.Batch == 3][k], h[h.Batch == 4][k])))
            b3 = g[g.Batch == 3]
            rows.append(dict(lineage=lineage, subtype=k, test="Batch 3 only: Harvard vs UK-BB (Mann-Whitney)", n=len(b3),
                             p=mw(b3[b3.Origin == "Harvard"][k], b3[b3.Origin == "UK-BB"][k])))
            for b in BIG:
                gb = g[g.Batch == b]
                rows.append(dict(lineage=lineage, subtype=k, test=f"Batch {b} only: PD vs control (Mann-Whitney, sample level)",
                                 n=len(gb), p=mw(gb[gb.Condition == "PD"][k], gb[gb.Condition == "Control"][k])))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "batch_tests.csv", index=False)
    print(t.round(4).to_string(index=False))


def cross_batch_donors(f):
    rows = []
    for lineage, subs in KEY.items():
        g = f[f.lineage == lineage]
        nb = g.groupby("Subject")["Batch"].nunique()
        for d in nb[nb > 1].index:
            for _, r in g[g.Subject == d].iterrows():
                rows.append(dict(lineage=lineage, Subject=d, sample=r["sample"], Region=r.Region, Batch=r.Batch, n=r.n,
                                 **{k: round(r[k], 3) for k in subs}))
    c = pd.DataFrame(rows)
    c.to_csv(OUT / "cross_batch_donors.csv", index=False)
    print(c.to_string(index=False) if len(c) else "no donors with samples in two Batches")


def concentration(o):
    rows = []
    for lineage, subs in LINEAGES.items():
        x = o[(o["population"] == lineage) & o["subpopulations"].isin(subs)]
        for k in subs:
            g = x[x["subpopulations"] == k]

            def eff(col):
                p = g[col].value_counts(normalize=True)
                return float(1 / (p ** 2).sum()), float(p.iloc[0]), p.index[0]
            ed, td, nd = eff("Subject")
            eb, tb, nb = eff("Batch")
            rows.append(dict(subtype=k, lineage=lineage, cells=len(g), donors=g["Subject"].nunique(), effective_donors=ed,
                             top_donor=nd, top_donor_share=td, batches=g["Batch"].nunique(), effective_batches=eb, top_batch=nb,
                             top_batch_share=tb))
    c = pd.DataFrame(rows)
    c.to_csv(OUT / "subtype_concentration.csv", index=False)
    print(c.round(3).to_string(index=False))
    return c


def figure(o, f, conc):
    apply_style()
    fig = plt.figure(figsize=(15, 9.5))
    gs = fig.add_gridspec(2, 3, wspace=0.35, hspace=0.55, left=0.06, right=0.985, top=0.93, bottom=0.08)
    rg = np.random.default_rng(0)
    # a: astrocyte samples per Batch, by brain bank and condition
    ax = fig.add_subplot(gs[0, 0])
    g = f[f.lineage == "Astrocytes"]
    bs = sorted(g.Batch.unique())
    bottoms = np.zeros(len(bs))
    for origin, col in [("Harvard", "#4d4d4d"), ("UK-BB", "#ae54a0"), ("NIH", "#d9d9d9")]:
        v = np.array([int(((g.Batch == b) & (g.Origin == origin)).sum()) for b in bs])
        ax.bar(range(len(bs)), v, bottom=bottoms, color=col, label=origin, width=0.7)
        bottoms += v
    ax.set_xticks(range(len(bs))); ax.set_xticklabels([f"Batch {b}" for b in bs], fontsize=8)
    ax.set_ylim(0, bottoms.max() * 1.15); ax.set_ylabel("astrocyte samples"); ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("a  Astrocyte samples per Batch and brain bank", loc="left", fontsize=11)
    # b, c: sample fractions by Batch
    for j, (lineage, letter) in enumerate([("Astrocytes", "b"), ("Microglia", "c")]):
        ax = fig.add_subplot(gs[0, 1 + j])
        g = f[f.lineage == lineage]
        subs = KEY[lineage]
        batches = sorted(g.Batch.unique())
        w = 0.8 / len(subs)
        for i, k in enumerate(subs):
            for bi, b in enumerate(batches):
                y = g[g.Batch == b][k].values
                xs = bi + (i - 1) * w + (rg.random(len(y)) - 0.5) * w * 0.7
                ax.scatter(xs, y, s=14, color=SUBTYPE_COLORS[k], edgecolor="white", lw=0.3, rasterized=True, label=k if bi == 0 else None)
        ax.set_xticks(range(len(batches)))
        ax.set_xticklabels([f"Batch {b}\n(n = {int((g.Batch == b).sum())})" for b in batches], fontsize=8)
        ax.set_ylim(-0.03, 1.15); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_ylabel(f"fraction of {lineage.lower()} per sample")
        ax.legend(frameon=False, fontsize=8, loc="upper center", ncol=3)
        ax.set_title(f"{letter}  {lineage}: sample fractions by Batch", loc="left", fontsize=11)
    # d: inside Batch 3 and Batch 4, astrocytes, PD vs control
    ax = fig.add_subplot(gs[1, 0:2])
    g = f[f.lineage == "Astrocytes"]
    pos, xticks, labels = 0, [], []
    for b in BIG:
        for k in KEY["Astrocytes"]:
            for cond, off in [("Control", -0.18), ("PD", 0.18)]:
                y = g[(g.Batch == b) & (g.Condition == cond)][k].values
                ax.scatter(pos + off + (rg.random(len(y)) - 0.5) * 0.22, y, s=15, color=CONDITION_COLORS[cond],
                           edgecolor="#555555", lw=0.3, rasterized=True)
            xticks.append(pos); labels.append(k); pos += 1
        pos += 0.8
    ax.set_xticks(xticks); ax.set_xticklabels(labels, fontsize=8)
    for i, b in enumerate(BIG):
        ax.text(i * 3.8 + 1, 1.08, f"Batch {b} (n = {int((g.Batch == b).sum())} samples)", ha="center", fontsize=9, color=INK)
    ax.set_ylim(-0.03, 1.12); ax.set_ylabel("fraction of astrocytes per sample")
    ax.set_title("d  Within one Batch: control (green) and PD (yellow) samples", loc="left", fontsize=11, pad=14)
    # e: concentration
    ax = fig.add_subplot(gs[1, 2])
    c = conc.set_index("subtype").loc[["A0", "AR1", "AR2", "ARPs", "SVZCs", "WMAs", "MH", "MH_HSP", "M1", "DAM"]]
    x = np.arange(len(c))
    ax.bar(x, c["effective_donors"], width=0.65, color=[SUBTYPE_COLORS[k] for k in c.index], edgecolor="#555555", lw=0.4)
    ax.set_xticks(x); ax.set_xticklabels(c.index, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("effective number of donors (inverse Simpson)")
    ax.set_title("e  Donors contributing to each subpopulation", loc="left", fontsize=11)
    save_figure(fig, FIG / "F28_batch_vs_donor")
    plt.close(fig)


def main():
    o = load()
    f = sample_table(o)
    design(f)
    within_batch_ranges(f)
    batch_tests(f)
    cross_batch_donors(f)
    conc = concentration(o)
    figure(o, f, conc)


if __name__ == "__main__":
    main()
