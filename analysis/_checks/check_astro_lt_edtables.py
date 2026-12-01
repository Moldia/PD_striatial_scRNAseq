import pandas as pd, sys
pd.set_option("display.width",250); pd.set_option("display.max_columns",30); pd.set_option("display.max_colwidth",60)
D="deliverables/Extended_Data_Tables_revision/"
for t in ["ED_Table_18_External_validation_benchmarking.xlsx","ED_Table_20_Neuropathology_correlates.xlsx"]:
    x=pd.ExcelFile(D+t); print("##",t,x.sheet_names)
for t,s in [("ED_Table_18_External_validation_benchmarking.xlsx","Label_transfer_PD_vs_ctrl"),("ED_Table_18_External_validation_benchmarking.xlsx","Label_transfer_Menon_adjusted"),("ED_Table_18_External_validation_benchmarking.xlsx","Menon_states_vs_copathology"),("ED_Table_20_Neuropathology_correlates.xlsx","Sex_label_transfer")]:
    try:
        d=pd.read_excel(D+t,sheet_name=s,header=None); print("\n###",t,s,d.shape); print(d.head(60).to_string())
    except Exception as e: print("ERR",t,s,e)
