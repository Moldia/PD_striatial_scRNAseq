"""Consolidate striatal TH immunohistochemistry into the donor metadata (Reviewer 1, comment 10: nigral neuron loss).

Input: TH-DAB quantification of caudate (CN) and putamen (PU) sections from Barba-Reyes et al. (QuPath pixel
classifier 'TH_Classifier2'; one measurement ROI per region and donor), provided by Sergio on 2026-10-20 and stored
in pd_striatum/TH_quantification/ (metadata_TH.csv = full QuPath export; TH_raw_data.csv = its TH % columns only).
Striatal TH+ area fraction measures the density of dopaminergic (nigrostriatal) terminals in the region that was
sequenced, i.e. the striatal consequence of nigral neuron loss.

Outputs
* results/35_th/th_by_donor_region.csv : tidy donor x region table (TH+ %, ROI area, ROI type, in cohort, codes)
* Human_Samples_Combined_Metadata_v3.xlsx : v2 + five TH columns (sheet 1) + Change_Log rows; v2 is left untouched
"""
import sys
import shutil
from pathlib import Path
import pandas as pd
import openpyxl
sys.path[:0] = sorted(str(_d) for _d in __import__("pathlib").Path(__file__).resolve().parents[1].iterdir() if _d.is_dir())  # all analysis folders (+ _shared): shared code and step modules are importable
from common import PROJECT, RESULTS, ANON_DONOR_IDS

SRC = PROJECT / "TH_quantification"
V2 = PROJECT / "Human_Samples_Combined_Metadata_v2.xlsx"
V3 = PROJECT / "Human_Samples_Combined_Metadata_v3.xlsx"
OUT = RESULTS / "35_th"
OUT.mkdir(parents=True, exist_ok=True)
NEW_COLS = {"TH+ area % (Pu)": ("PU", "th"), "TH+ area % (Cn)": ("CN", "th"),
            "TH+ area % (mean Pu/Cn)": (None, "th"),
            "TH ROI area mm2 (Pu)": ("PU", "area"), "TH ROI area mm2 (Cn)": ("CN", "area")}


def tidy():
    q = pd.read_csv(SRC / "metadata_TH.csv", index_col=0)
    raw = pd.read_csv(SRC / "TH_raw_data.csv", index_col=0)
    t = pd.DataFrame({"Subject": q["sample"].astype(str), "region_code": q["region"],
                      "Region": q["region"].map({"CN": "Caudate", "PU": "Putamen"}),
                      "condition_th_file": q["Condition"], "roi_name": q["Name"], "roi_type": q["ROI"],
                      "th_pos_pct": q["TH_Classifier2: Positive TH %"],
                      "roi_area_mm2": q["Area µm^2"] / 1e6})
    # the two exports must agree
    chk = raw.assign(Subject=raw["sample"].astype(str), region_code=raw["Class"].str[:2]).merge(
        t, on=["Subject", "region_code"])
    assert len(chk) == len(t) == 32 and (chk["TH_Classifier2: Positive TH %"] - chk.th_pos_pct).abs().max() < 1e-9
    t["code"] = t.Subject.map(ANON_DONOR_IDS)
    return t.sort_values(["Subject", "Region"]).reset_index(drop=True)


def write_v3(t):
    shutil.copyfile(V2, V3)
    wb = openpyxl.load_workbook(V3)
    ws = wb.worksheets[0]
    header = [c.value for c in ws[1]]
    sid_col = header.index("Subject ID") + 1
    wide = t.pivot(index="Subject", columns="region_code", values=["th_pos_pct", "roi_area_mm2"])
    first_new = ws.max_column + 1
    for j, name in enumerate(NEW_COLS):
        ws.cell(row=1, column=first_new + j, value=name)
    filled = set()
    for r in range(2, ws.max_row + 1):
        sid = str(ws.cell(row=r, column=sid_col).value)
        if sid not in wide.index:
            continue
        filled.add(sid)
        for j, (name, (reg, kind)) in enumerate(NEW_COLS.items()):
            key = "th_pos_pct" if kind == "th" else "roi_area_mm2"
            v = wide.loc[sid, key].mean() if reg is None else wide.loc[sid, (key, reg)]
            ws.cell(row=r, column=first_new + j, value=round(float(v), 4))
    assert filled == set(wide.index), set(wide.index) - filled
    log = wb["Change_Log"]
    log.append([])
    log.append(["=== 2026-10-20: striatal TH immunohistochemistry (v2 -> v3) ==="])
    log.append(["Column", "Source", "Applies to"])
    src = ("TH-DAB IHC of caudate and putamen (Barba-Reyes et al.), QuPath pixel classifier 'TH_Classifier2', one "
           "measurement ROI per region; TH_quantification/metadata_TH.csv")
    for name in NEW_COLS:
        log.append([name, src, f"{len(filled)} Harvard donors"])
    wb.save(V3)
    return filled


def main():
    t = tidy()
    t["in_cohort"] = None
    meta = pd.read_excel(V2, sheet_name=0)
    meta["Subject"] = meta["Subject ID"].astype(str)
    m = meta.set_index("Subject")
    t["in_cohort"] = t.Subject.map(m["In original 56-donor cohort"]).eq("Yes")
    t["condition_metadata"] = t.Subject.map(m["Disease"]).astype(str).str.replace("?", "", regex=False).str.strip()
    assert (t.condition_metadata.str.lower() == t.condition_th_file.str.lower()).all()
    t.to_csv(OUT / "th_by_donor_region.csv", index=False)
    filled = write_v3(t)
    print(t.to_string())
    print(f"v3 written: {V3.name}; TH columns filled for {len(filled)} donors "
          f"({t.drop_duplicates('Subject').in_cohort.sum()} in the 56-donor cohort)")


if __name__ == "__main__":
    main()
