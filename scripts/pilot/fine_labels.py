"""Panel % > 0 by Core GBmap fine labels (annotation_level_3/4), joined on observation_joinid.
Reads only obs columns of the remote h5ad (h5py + fsspec). Run after census_detectability.py with PILOT_GENES.
Run: ~/.venvs/census/bin/python scripts/pilot/fine_labels.py results/pilot/myeloid_cells_c888b684_panel.tsv.gz
Out: results/pilot/panel_fine.tsv (gene x fine type pct), results/pilot/panel_fine_rank.tsv (BDM vs MG per donor, depth)
"""
import sys, fsspec, h5py, numpy as np, pandas as pd
URL = "https://datasets.cellxgene.cziscience.com/861acfd8-25f0-418b-a445-aa96da232827.h5ad"  # Core GBmap, curation API 2026-11-27
OBSC = ["observation_joinid", "dataset", "donor_id", "cell_type", "assay", "is_primary_data", "raw_sum"]
def col(o, k):
    g = o[k]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]]); return cats[g["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]])
f = fsspec.open(URL, "rb", block_size=2**20, cache_type="blockcache").open(); o = h5py.File(f, "r")["obs"]
lab = pd.DataFrame({k: col(o, k) for k in ["observation_joinid", "annotation_level_3", "annotation_level_4"]})
c = pd.read_csv(sys.argv[1], sep="\t").merge(lab, on="observation_joinid", how="left")
genes = [g for g in c.columns if g not in OBSC + ["annotation_level_3", "annotation_level_4"]]
print("joined:", c.annotation_level_3.notna().mean().round(3), "| level_3 of CL myeloid:", c.annotation_level_3.value_counts().to_dict())
my = c[c.annotation_level_3.isin(["TAM-BDM", "TAM-MG", "Mono", "DC"])]
t3 = (my[genes] > 0).groupby(my.annotation_level_3).mean().mul(100).round(1).T
t4 = (my[genes] > 0).groupby(my.annotation_level_4).mean().mul(100).round(1).T
pd.concat([t3, t4], axis=1).to_csv("results/pilot/panel_fine.tsv", sep="\t")
print(pd.concat([t3, t4], axis=1).to_string())
bm = my[my.annotation_level_3.isin(["TAM-BDM", "TAM-MG"])].copy(); bm["terc"] = pd.qcut(bm.raw_sum, 3, labels=["low", "mid", "high"])
out = []
for g in genes:
    p = (bm[g] > 0).groupby([bm.donor_id, bm.annotation_level_3]).agg(["mean", "size"]).unstack()
    ok = p["size"].min(axis=1) >= 50; d = (p["mean"]["TAM-BDM"] - p["mean"]["TAM-MG"])[ok]
    dep = (bm[g] > 0).groupby([bm.terc, bm.annotation_level_3], observed=True).mean().unstack()
    s = np.sign(dep["TAM-BDM"] - dep["TAM-MG"])
    bdm_d = (bm[bm.annotation_level_3 == "TAM-BDM"].groupby("donor_id")[g].agg(lambda x: 100 * (x > 0).mean(), ))
    nb = bm[bm.annotation_level_3 == "TAM-BDM"].groupby("donor_id").size(); bdm_d = bdm_d[nb >= 50]
    out.append(dict(gene=g, bdm_pct=t3.at[g, "TAM-BDM"], mg_pct=t3.at[g, "TAM-MG"], bdm_mg_ratio=round(t3.at[g, "TAM-BDM"] / max(t3.at[g, "TAM-MG"], 0.1), 2),
                    frac_donors_bdm_ge5=round((bdm_d >= 5).mean(), 2), n_donors_bdm=len(bdm_d),
                    paired_donors=int(ok.sum()), donors_bdm_gt_mg=int((d > 0).sum()), median_diff_pts=round(100 * d.median(), 1),
                    depth_sign=f"{int(max((s > 0).sum(), (s < 0).sum()))}/3", depth_dir="BDM>MG" if (s > 0).sum() >= 2 else "MG>BDM"))
r = pd.DataFrame(out).sort_values("frac_donors_bdm_ge5", ascending=False); r.to_csv("results/pilot/panel_fine_rank.tsv", sep="\t", index=False)
print(r.to_string(index=False))
