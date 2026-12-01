import h5py
D = "/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/"
for f in ["complete_glia_0925_with_obs", "complete_glia_0925", "adata_all_combined", "adata_all_combined_final",
          "adata_annotated_donor_groups_light", "adata_all_combined_10perc", "raw/adata_unprocessed"]:
    try:
        h = h5py.File(D + f + ".h5ad", "r"); o = h["obs"]; i = o.attrs["_index"]
        print("==", f, len(o[i]), sorted(o.keys()), flush=True)
    except Exception as e:
        print("==", f, "ERR", e, flush=True)
