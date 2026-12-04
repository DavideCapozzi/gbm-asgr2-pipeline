"""Which source datasets and donors are inside Core GBmap: answers "is dataset X independent of Core?".
Reads only obs columns of the remote Core GBmap h5ad (same route as fine_labels.py). Prints aggregates only.
Run: ~/.venvs/census/bin/python scripts/pilot/core_overlap.py [donor_prefix ...]
Out: results/pilot/core_datasets.tsv (source dataset x donors x cells x assay)
"""
import sys
import fsspec
import h5py
import numpy as np
import pandas as pd

URL = "https://datasets.cellxgene.cziscience.com/861acfd8-25f0-418b-a445-aa96da232827.h5ad"  # Core GBmap
WANT = ["dataset", "author", "study", "donor_id", "sample", "assay", "tissue"]


def col(o, k):
    g = o[k]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]])
        return cats[g["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]])


f = fsspec.open(URL, "rb", block_size=2**20, cache_type="blockcache").open()
obs = h5py.File(f, "r")["obs"]
keys = list(obs.keys())
print("obs columns:", keys)
o = pd.DataFrame({k: col(obs, k) for k in WANT if k in keys})
src = [c for c in ["dataset", "author", "study"] if c in o]
t = (o.groupby(src, dropna=False)
      .agg(n_donors=("donor_id", "nunique"), n_cells=("donor_id", "size"),
           assay=("assay", lambda x: "/".join(sorted(set(x)))))
      .reset_index().sort_values("n_cells", ascending=False))
t.to_csv("results/pilot/core_datasets.tsv", sep="\t", index=False)
print(t.to_string(index=False))
for p in sys.argv[1:] or ["R", "ND"]:
    d = o[o.donor_id.astype(str).str.match(rf"^{p}\d")]
    print(f"\n# donors matching ^{p}<digit>: {d.donor_id.nunique()}")
    by = src + ["donor_id"] + (["sample"] if "sample" in o else [])
    print(d.groupby(by).size().rename("n_cells").reset_index().to_string(index=False))
