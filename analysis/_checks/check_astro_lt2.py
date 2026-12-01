import pandas as pd, numpy as np, glob
D="deliverables/Extended_Data_Tables_revision/"
for f in sorted(glob.glob(D+"*.xlsx")):
    for s,d in pd.read_excel(f,sheet_name=None,header=None).items():
        m=d.astype(str).apply(lambda c:c.str.contains("pending|re-run|rerun|stale",case=False)).values
        for i,j in zip(*np.where(m)): print(f.split("/")[-1],s,i,j,str(d.iat[i,j])[:300])
for d in ["14_fullard_projection","31_menon2026_label_transfer","_superseded_2026-11-19_astro_label_transfer/14_fullard_projection","_superseded_2026-11-19_astro_label_transfer/31_menon2026_label_transfer"]:
    for ct in ["Astrocytes","Microglia"]:
        try:
            c=pd.read_csv(f"results/{d}/{ct}_label_transfer_reference_heldout_confusion.csv",index_col=0)
            print(d,ct,"diag", np.round(np.diag(c.values),2).tolist(), list(c.index))
        except Exception as e: print(d,ct,e)
