"""Gate 3 part L: does panel-gene detection differ between TAM-BDM subtypes at equal depth, within donor?
Per gene: logistic  detected ~ C(level-4 subtype) + log(raw_sum) + C(donor), TAM-BDM cells only,
donors with >= 50 TAM-BDM cells; donors where the gene is constant (all 0 or all >0) are dropped (separation).
Pass rule (LEDGER Gate 3, fixed 2026-12-04): >= 2/3 module genes with a subtype term whose 95 % CI excludes 0.
Labels: annotation_level_3/4 read remotely from the Core GBmap h5ad obs (as fine_labels.py), joined on observation_joinid.
Run: ~/.venvs/census/bin/python scripts/pilot/within_lineage.py results/pilot/myeloid_cells_c888b684_panel.tsv.gz
Out: results/pilot/within_lineage_terms.tsv (gene x subtype log-OR, CI), results/pilot/within_lineage_genes.tsv
"""
import sys
import fsspec
import h5py
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

URL = "https://datasets.cellxgene.cziscience.com/861acfd8-25f0-418b-a445-aa96da232827.h5ad"  # Core GBmap
MODULE = ["LGALS3", "CLEC5A", "ASGR1"]
GENES = MODULE + ["CLEC10A", "ASGR2", "CLEC12A"]
MIN_DONOR_CELLS = 50


def col(o, k):
    g = o[k]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]])
        return cats[g["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]])


def load(path):
    f = fsspec.open(URL, "rb", block_size=2**20, cache_type="blockcache").open()
    o = h5py.File(f, "r")["obs"]
    lab = pd.DataFrame({k: col(o, k) for k in ["observation_joinid", "annotation_level_3", "annotation_level_4"]})
    c = pd.read_csv(path, sep="\t").merge(lab, on="observation_joinid", how="left")
    # no is_primary_data filter: all Core GBmap cells are False (atlas re-use), as in fine_labels.py
    b =c[c.annotation_level_3 == "TAM-BDM"].copy()
    n = b.groupby("donor_id").size()
    b = b[b.donor_id.isin(n[n >= MIN_DONOR_CELLS].index)]
    b["subtype"] = b.annotation_level_4.astype(str)
    b["log_umi"] = np.log(b.raw_sum)
    return b


def fit_gene(b, g, ref):
    d = b.assign(y=(b[g] > 0).astype(int))
    keep = d.groupby("donor_id").y.transform(lambda s: 0 < s.mean() < 1)
    d = d[keep]
    if d.donor_id.nunique() < 3:
        return None, dict(gene=g, n_cells=len(d), n_donors=d.donor_id.nunique(), note="too few donors")
    form = f"y ~ C(subtype, Treatment('{ref}')) + log_umi + C(donor_id)"
    full = smf.logit(form, d).fit(disp=0, maxiter=200, method="newton")
    red = smf.logit("y ~ log_umi + C(donor_id)", d).fit(disp=0, maxiter=200, method="newton")
    lr = 2 * (full.llf - red.llf); dfd = full.df_model - red.df_model
    ci = full.conf_int()
    grp = pd.factorize(d.donor_id)[0]  # sensitivity: donor-clustered SE (cells within donor not independent)
    cl = smf.logit(form, d).fit(disp=0, maxiter=200, method="newton", cov_type="cluster",
                                cov_kwds={"groups": grp}).conf_int()
    terms = [dict(gene=g, subtype=t.split("[T.")[1].rstrip("]"), ref=ref, log_or=round(full.params[t], 3),
                  ci_lo=round(ci.loc[t, 0], 3), ci_hi=round(ci.loc[t, 1], 3),
                  excludes_0=bool(ci.loc[t, 0] > 0 or ci.loc[t, 1] < 0),
                  cl_lo=round(cl.loc[t, 0], 3), cl_hi=round(cl.loc[t, 1], 3),
                  excludes_0_cl=bool(cl.loc[t, 0] > 0 or cl.loc[t, 1] < 0))
             for t in full.params.index if t.startswith("C(subtype")]
    pct = (d.y.groupby(d.subtype).mean() * 100).round(1).to_dict()
    summ = dict(gene=g, n_cells=len(d), n_donors=d.donor_id.nunique(),
                donors_dropped_constant=b.donor_id.nunique() - d.donor_id.nunique(),
                lrt_chi2=round(lr, 1), lrt_df=int(dfd), lrt_p=float(stats.chi2.sf(lr, dfd)),
                any_ci_excludes_0=any(t["excludes_0"] for t in terms),
                any_cl_excludes_0=any(t["excludes_0_cl"] for t in terms),
                log_umi_coef=round(full.params["log_umi"], 3), pct_by_subtype=pct)
    return terms, summ


def main(path):
    b = load(path)
    print("TAM-BDM cells:", len(b), "| donors:", b.donor_id.nunique())
    print("level-4 subtypes (cells):", b.subtype.value_counts().to_dict())
    ref = b.subtype.value_counts().index[0]
    rows, summ = [], []
    for g in GENES:
        t, s = fit_gene(b, g, ref)
        rows += t or []; summ.append(s)
    pd.DataFrame(rows).to_csv("results/pilot/within_lineage_terms.tsv", sep="\t", index=False)
    s = pd.DataFrame(summ); s.to_csv("results/pilot/within_lineage_genes.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False)); print(s.to_string(index=False))
    npass = int(s[s.gene.isin(MODULE)].any_ci_excludes_0.sum())
    print(f"\nGate 3 L: module genes with subtype CI excluding 0 = {npass}/3 -> {'PASS' if npass >= 2 else 'FAIL'}")
    ncl = int(s[s.gene.isin(MODULE)].any_cl_excludes_0.sum())
    print(f"Sensitivity (donor-clustered SE): {ncl}/3 -> {'PASS' if ncl >= 2 else 'FAIL'}")


if __name__ == "__main__":
    main(sys.argv[1])
