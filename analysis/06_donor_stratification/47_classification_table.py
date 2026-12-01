"""Donor-group classification used throughout the revised manuscript, in one table (one row per donor x region sample).
snRNA-seq: final_group of script 03 (consensus of the astrocyte-based schemes, agreement >= 2/3; < 30 astrocytes
-> Unclassified, lower agreement -> Borderline), with the original rule (S0: AR1 > 10% -> UPR-high, otherwise
AR2 > 10% -> Reactive) and the donor-level labels of script 04 (both regions summarised; Discordant if UPR-high and
Reactive; script 20's "any region UPR-high, else any Reactive" rule gives the same labels, as no donor is discordant). Xenium: spatial donor group (GloScope Leiden, per replicate; script 27a).
Labels as in the manuscript (UPR -> UPR-high, Other -> Homeostatic); donors as manuscript codes.
Outputs results/03_classification/donor_group_classification_revision.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS, load_metadata, anon

OUT = RESULTS / "03_classification" / "donor_group_classification_revision.csv"
LAB = {"UPR": "UPR-high", "Other": "Homeostatic"}
VOTES = ["S2_order_free", "S3a_ctrl90", "S3b_gmm", "S4_binomial", "S8_bootstrap", "S5_scores_astro", "S5b_scores_astro_m22"]


def main():
    u = pd.read_csv(RESULTS / "03_classification" / "unit_classification_all_schemes.csv", dtype={"Subject": str})
    dl = pd.read_csv(RESULTS / "04_group_sensitivity" / "donor_level_groups.csv", dtype={"Subject": str}).set_index("Subject")
    m = load_metadata(cohort_only=False)
    sp = pd.read_csv(RESULTS / "27_spatial_multipanel" / "replicates.csv", dtype={"sample": str})
    sp["Region"] = sp.region
    t = u.merge(sp[["sample", "Region", "replicate", "spatial_group"]].rename(columns={"sample": "Subject"}),
                on=["Subject", "Region"], how="outer")
    t["Condition"] = t.Condition.fillna(t.Subject.map(m.condition))
    t["n_schemes_agreeing"] = [int(round(a * n)) if pd.notna(a) else np.nan for a, n in zip(t.agreement, t.n_votes)]
    r = pd.DataFrame({
        "donor": t.Subject.map(anon), "region": t.Region, "condition": t.Condition,
        "sex": t.Subject.map(m.sex), "age": t.Subject.map(m.age), "brain_bank": t.Subject.map(m.origin),
        "in_snRNA": t.unit.notna(), "n_astrocytes": t.n_Astrocytes, "n_microglia": t.n_Microglia,
        "pct_AR1": (100 * t.f_AR1).round(2), "pct_AR2": (100 * t.f_AR2).round(2),
        "snRNA_original_rule_S0": t.S0_original.replace(LAB),
        **{f"vote_{c}": t[c].replace(LAB) for c in VOTES},
        "snRNA_consensus": t.consensus.replace(LAB), "n_votes": t.n_votes, "n_schemes_agreeing": t.n_schemes_agreeing,
        "agreement": t.agreement.round(3),
        "snRNA_group": t.final_group.replace(LAB), "unclassified_reason": t.unclassified_reason,
        "microglia_check_S5c": t.S5c_scores_micro.replace(LAB), "multicellular_check_S6": t.S6_multicellular.replace(LAB),
        "snRNA_donor_group": t.Subject.map(dl.donor_group_revised).replace(LAB),
        "v1_donor_label_original_submission": t.Subject.map(dl.v1_label).replace(LAB),
        "in_xenium": t.replicate.notna(), "xenium_spatial_group": t.spatial_group,
    })
    r = r.sort_values(["condition", "donor", "region"]).reset_index(drop=True)
    r.to_csv(OUT, index=False)
    s = r[r.in_snRNA]
    print(len(r), "rows;", s.donor.nunique(), "snRNA donors;", r[r.in_xenium].donor.nunique(), "Xenium donors")
    print(pd.crosstab(s.snRNA_group, s.condition, margins=True))
    dd = s.drop_duplicates("donor")
    print(pd.crosstab(dd.snRNA_donor_group, dd.condition, margins=True))
    x = r[r.in_xenium]
    print(pd.crosstab(x.xenium_spatial_group, x.condition, margins=True))
    print(pd.crosstab(x.xenium_spatial_group, x.snRNA_group.fillna("not sequenced")))


if __name__ == "__main__":
    main()
