"""Reviewer 1, comment 11 (extension): human basal ganglia astrocytes from the BICAN / HMBA basal ganglia release.

Reference: Fu, Kempynck, ... Lein, Bakken. Circuit-aligned specialization of human basal ganglia astrocytes.
Cell 189, 7512-7527 (2026), doi:10.1016/j.cell.2026.09.041 (BICAN basal ganglia package, 12 Nov 2026). The paper's
human snRNA-seq (10x Multiome) data are the HMBA-10xMultiome-BG dataset of the Allen Brain Cell (ABC) Atlas,
annotated with the HMBA basal ganglia consensus taxonomy (CCN20250428; ABC release 20261031). CC BY-NC 4.0.

Downloads (public S3, no credentials) into published_datasets/bican_hmba_bg/:
  expression_matrices/HMBA-10xMultiome-BG/20250630/HMBA-10xMultiome-BG-Human-raw.h5ad (16 GB)
  metadata/HMBA-10xMultiome-BG/20250630/{cell_metadata,library,donor}.csv
  metadata/HMBA-BG-taxonomy/20261031/{cell_to_cluster_membership,cluster_to_cluster_annotation_membership,
                                       cluster_annotation_term}.csv
and writes bican_hmba_bg_human_astro.h5ad: human nuclei of Subclass 'Astrocyte' (Groups 'Astrocyte' and 'ImAstro'),
raw counts, obs = cluster, group, donor, region of interest, anatomical division, sex, age.
"""
import subprocess
import time
from pathlib import Path
import pandas as pd
import anndata as ad

OUT = Path("/lustre/groups/ml01/datasets/projects/2025_pdstriatum_sergio.salas/published_datasets/bican_hmba_bg")
OUT.mkdir(parents=True, exist_ok=True)
S3 = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com"
FILES = {
    "HMBA-10xMultiome-BG-Human-raw.h5ad": "expression_matrices/HMBA-10xMultiome-BG/20250630/HMBA-10xMultiome-BG-Human-raw.h5ad",
    "cell_metadata.csv": "metadata/HMBA-10xMultiome-BG/20250630/cell_metadata.csv",
    "library.csv": "metadata/HMBA-10xMultiome-BG/20250630/library.csv",
    "donor.csv": "metadata/HMBA-10xMultiome-BG/20250630/donor.csv",
    "cell_to_cluster_membership.csv": "metadata/HMBA-BG-taxonomy/20261031/cell_to_cluster_membership.csv",
    "cluster_to_cluster_annotation_membership.csv": "metadata/HMBA-BG-taxonomy/20261031/cluster_to_cluster_annotation_membership.csv",
    "cluster_annotation_term.csv": "metadata/HMBA-BG-taxonomy/20261031/cluster_annotation_term.csv",
}


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def fetch():
    for name, rel in FILES.items():
        dst = OUT / name
        if dst.exists() and dst.stat().st_size > 0:
            continue
        log(f"downloading {rel}")
        subprocess.run(["curl", "-sS", "--fail", "--retry", "5", "-C", "-", "-o", str(dst) + ".part", f"{S3}/{rel}"], check=True)
        (OUT / (name + ".part")).rename(dst)


def main():
    fetch()
    mem = pd.read_csv(OUT / "cell_to_cluster_membership.csv", usecols=["cell_label", "cluster_alias"])
    ann = pd.read_csv(OUT / "cluster_to_cluster_annotation_membership.csv")
    ann = ann.pivot(index="cluster_alias", columns="cluster_annotation_term_set_name", values="cluster_annotation_term_name")
    astro_clusters = ann.index[(ann.Subclass == "Astrocyte") & ann.index.str.startswith("Human-")]
    log(f"{len(astro_clusters)} human astrocyte clusters: {ann.loc[astro_clusters, 'Group'].value_counts().to_dict()}")
    mem = mem[mem.cluster_alias.isin(astro_clusters)].set_index("cell_label")
    cm = pd.read_csv(OUT / "cell_metadata.csv", usecols=["cell_label", "donor_label", "library_label", "umi_count", "doublet_score"]).set_index("cell_label")
    lib = pd.read_csv(OUT / "library.csv").set_index("library_label")
    don = pd.read_csv(OUT / "donor.csv").set_index("donor_label")
    a = ad.read_h5ad(OUT / "HMBA-10xMultiome-BG-Human-raw.h5ad", backed="r")
    log(f"human matrix {a.shape}; var columns {list(a.var.columns)}; X {type(a.X)}")
    keep = a.obs_names.isin(mem.index)
    x = a[keep].to_memory()
    log(f"astrocyte nuclei kept: {x.n_obs}")
    obs = pd.DataFrame(index=x.obs_names)
    obs["cluster"] = mem.loc[obs.index, "cluster_alias"].values
    obs["group"] = ann.loc[obs.cluster, "Group"].values
    obs = obs.join(cm)
    obs["region"] = lib.loc[obs.library_label, "region_of_interest_name"].values
    obs["region_label"] = lib.loc[obs.library_label, "region_of_interest_label"].values
    obs["anatomical_division"] = lib.loc[obs.library_label, "anatomical_division_label"].values
    obs["sex"] = don.loc[obs.donor_label, "donor_sex"].values
    obs["age"] = don.loc[obs.donor_label, "donor_age"].values
    x.obs = obs.astype({c: "category" for c in ["cluster", "group", "donor_label", "region", "region_label", "anatomical_division", "sex", "age"]})
    if "gene_symbol" in x.var:
        x.var["gene_identifier"] = x.var_names
        x.var_names = x.var.gene_symbol.astype(str).values
    x.var.index.name = None
    x.var_names_make_unique()
    x.write_h5ad(OUT / "bican_hmba_bg_human_astro.h5ad", compression="gzip")
    log(pd.crosstab(x.obs.cluster, x.obs.region).to_string())
    log("done")


if __name__ == "__main__":
    main()
