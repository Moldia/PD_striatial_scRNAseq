"""33c. Extended Data Table 12: clinical and pathological correlates of the donor groups (R2, clinical meaning of the donor groups), same layout as 33b.

Sheets: donor-level and sample-level comparisons of clinical/neuropathological variables between donor groups (46c, 12), UPR / Reactive scores vs clinical
severity in the Menon cohort (46), and UPR / Reactive scores of PD donors with and without dementia in the Wang and Kamath cohorts (29).
Output: revision/deliverables/Extended_Data_Tables/ED_Table_12_Clinical_correlates_donor_groups.xlsx (and the index is extended).
"""
import sys
import importlib.util
from pathlib import Path
import pandas as pd

sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import RESULTS  # noqa: E402

spec = importlib.util.spec_from_file_location("b33", next(__import__("pathlib").Path(__file__).resolve().parents[1].glob("*/33b_new_extended_data_tables.py")))
b33 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b33)


def main():
    R46 = RESULTS / "46_menon_clinical"
    dl = pd.read_csv(R46 / "donor_level_group_tests.csv")
    dl["table"] = dl["table"].astype(str).replace("nan", "")
    sl = pd.read_csv(RESULTS / "12_covariates" / "A_univariate_covariate_vs_group.csv")
    sl["summary"] = sl["summary"].astype(str)
    ct = pd.read_csv(RESULTS / "29_copathology" / "group_tests.csv")
    ct = ct[ct.dataset.isin(["wang2024_sn", "kamath2022_sn"]) & ct.score.isin(["score_upr", "score_reactive"])]
    sheets = {"Donor_level_group_tests": dl, "Sample_level_group_tests": sl, "Menon_clinical_tests": pd.read_csv(R46 / "clinical_tests.csv"),
              "Menon_clinical_summary": pd.read_csv(R46 / "clinical_summary.csv"), "Dementia_Wang_Kamath": ct}
    descr = {"Donor_level_group_tests": "PD donors counted once (UPR-associated, Reactive or Other donor group; donors unclassified in both regions excluded): Kruskal-Wallis (numeric) or chi-square (categorical) test across the three groups, UPR vs rest and Reactive vs rest (Mann-Whitney U or Fisher), group sizes and medians, and BH-adjusted omnibus q. Variables: age, PMI, disease duration, age at onset, LB and NFT Braak, Thal, CERAD, nigral depigmentation, LB density, sex, brain bank, APOE e4, CVD, deep brain stimulation or pallidotomy, infection or sepsis.",
             "Sample_level_group_tests": "The same comparisons on donor x region samples (all samples and PD samples; donors profiled in both regions contribute twice), as in Response Figures 3 and 11I-L.",
             "Menon_clinical_tests": "Menon et al. 2026, PD donors: Spearman correlation and age-, sex-, PMI- and depth-adjusted linear model of the donor-level UPR and Reactive scores of astrocytes and microglia (putamen PUT, substantia nigra SN, cingulate CING, temporal cortex MTG) with last MMSE (also tests <= 24 months before death), motor UPDRS off and on medication, years since diagnosis, age at diagnosis, dementia and years with dementia; n, rho, p, adjusted beta and p, and BH q over all tests (q_bh_all) and within the putamen.",
             "Menon_clinical_summary": "Number of tests, tests with nominal p < 0.05, smallest p and BH q, and largest absolute rho per clinical variable.",
             "Dementia_Wang_Kamath": "UPR and Reactive scores of PD donors without dementia vs PD with dementia (Wang et al., substantia nigra) or Lewy body dementia (Kamath et al., substantia nigra) and vs controls: group sizes, means, difference and Mann-Whitney p."}
    idx = b33.save(12, "Clinical and pathological correlates of the donor groups", "ED_Table_12_Clinical_correlates_donor_groups",
                   "Comparison of clinical and neuropathological variables between the UPR-associated, Reactive and Other donor groups, and association of the UPR and Reactive programs with cognitive and motor severity and dementia in external cohorts.",
                   "Response to reviewer 2 (clinical and pathological significance of the donor groups); Results and Discussion", sheets, descr)
    f = b33.OUT / "Extended_Data_Tables_index.xlsx"
    old = pd.read_excel(f)
    old = old[old["table"] != "Extended Data Table 12"]
    pd.concat([old, pd.DataFrame(idx)]).to_excel(f, index=False)


if __name__ == "__main__":
    main()
