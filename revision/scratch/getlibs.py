import gseapy, json
from pathlib import Path
out=Path('/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/revision/results/30_astro_microglia_unbiased/gene_sets')
for lib in ['GO_Biological_Process_2023','Reactome_Pathways_2024','MSigDB_Hallmark_2020','KEGG_2021_Human','WikiPathways_2024_Human']:
    try:
        d=gseapy.get_library(lib, organism='Human')
        json.dump(d,open(out/f'{lib}.json','w')); print(lib,len(d))
    except Exception as e: print(lib,'FAIL',repr(e)[:200])
