"""Gate 3 part P: CD301 (CLEC10A) protein by cell type in GSE163120 CITE-seq (GSM4972212, patients R2, R5, ND8).
Rules fixed in notes/LEDGER.md (Gate 3, P operational) before any CD301 value was seen:
ADT CLR per cell (Seurat margin 2); TAM cluster = MG if mean CLR(TMEM119) - mean CLR(CD49d) > 0 else BDM;
background = per-cell max CLR of the isotypes; per patient with >= 50 cells per type:
above isotype = median(CD301 - bg) in cDC2 > 0; above TAM-MG = median CD301 cDC2 > median CD301 TAM-MG. Pass >= 2/3.
Inputs (data/raw/GSE163120/): ADT matrix + author annotation from GEO; RNA panel rows streamed from the RNA CSV.
Run: ~/.venvs/census/bin/python scripts/pilot/adt_protein.py
Out: results/pilot/adt_by_type.tsv, adt_gate_p.tsv, adt_rna_auc.tsv (aggregates only)
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

D = "data/raw/GSE163120/"
ADT_F = D + "GSM4972212_Citeseq_Human.GBM.R2_5_ND8.filtered.ADT.feature.bc.matrix.csv.gz"
ANN_F = D + "GSM4972212_annot.Citeseq_Human.GBM.R2_5_ND8.csv.gz"
RNA_F = D + "GSM4972212_RNA_panel.csv.gz"
ISO = ["IgG2a-Mouse-k", "IgG2b-Mouse-k", "IgG2b-Rat-k", "IgG1-Rat-k", "IgG2a-Rat-k", "IgG-Hamster"]
SHOW = ["CD301", "CD371", "Mac2", "CD206", "CD169", "CD209", "TMEM119", "CD49d", "CD1c", "HLA-DR"]
PAIRS = {"CD301": "CLEC10A", "CD371": "CLEC12A", "Mac2": "LGALS3", "CD206": "MRC1", "CD169": "SIGLEC1", "CD209": "CD209"}
TAMS = ["TAM 1", "TAM 2", "TAM 3", "TAM 4", "TAM 5", "Proliferating TAM"]
MIN = 50


def clr(m):
    """Seurat CLR, margin 2 (per cell): log1p(x / exp(mean(log1p(x))))."""
    return np.log1p(m / np.exp(np.log1p(m).mean(axis=0)))


def load():
    adt = pd.read_csv(ADT_F, index_col=0)
    ann = pd.read_csv(ANN_F).set_index("cell")
    rna = pd.read_csv(RNA_F, index_col=0)
    cells = adt.columns.intersection(ann.index)
    c = clr(adt[cells].astype(float)).T
    c["bg"] = c[ISO].max(axis=1)
    c = c.join(ann[["cluster", "sample"]])
    c = c.join((rna.reindex(columns=cells).T > 0).add_prefix("rna_"))
    return c


def label_tams(c):
    t = c[c.cluster.isin(TAMS)].groupby("cluster")[["TMEM119", "CD49d"]].mean()
    t["type"] = np.where(t.TMEM119 - t.CD49d > 0, "TAM-MG", "TAM-BDM")
    print("TAM cluster calls (mean CLR):\n", t.round(3).to_string())
    c["type"] = c.cluster.map(t.type).fillna(c.cluster)
    return c


def gate_p(c):
    rows = []
    for p, d in c.groupby("sample"):
        dc, mg = d[d.type == "cDC2"], d[d.type == "TAM-MG"]
        ok = len(dc) >= MIN and len(mg) >= MIN
        rows.append(dict(patient=p, n_cDC2=len(dc), n_TAM_MG=len(mg), evaluable=ok,
                         cDC2_minus_iso=round((dc.CD301 - dc.bg).median(), 3),
                         cDC2_CD301=round(dc.CD301.median(), 3), MG_CD301=round(mg.CD301.median(), 3),
                         above_iso=bool((dc.CD301 - dc.bg).median() > 0),
                         above_MG=bool(dc.CD301.median() > mg.CD301.median())))
    g = pd.DataFrame(rows)
    g["pass"] = g.evaluable & g.above_iso & g.above_MG
    return g


def auc(c):
    rows = []
    for t in ["cDC2", "TAM-BDM", "TAM-MG"]:
        d = c[c.type == t]
        for a, r in PAIRS.items():
            pos, neg = d.loc[d["rna_" + r], a], d.loc[~d["rna_" + r], a]
            v = mannwhitneyu(pos, neg).statistic / (len(pos) * len(neg)) if len(pos) >= 10 and len(neg) >= 10 else np.nan
            rows.append(dict(type=t, adt=a, rna=r, n_rna_pos=len(pos), n=len(d), auc=round(v, 3)))
    return pd.DataFrame(rows)


def main():
    c = label_tams(load())
    keep = ["cDC2", "cDC1", "pDC", "Mono 1", "Mono 2", "TAM-BDM", "TAM-MG"]
    m = c[c.type.isin(keep)]
    by = m.groupby("type")[SHOW].median().round(2)
    by["n"] = m.groupby("type").size()
    by["CD301_minus_iso"] = (m.CD301 - m.bg).groupby(m.type).median().round(2)
    by.to_csv("results/pilot/adt_by_type.tsv", sep="\t")
    print("\nmedian CLR by type:\n", by.to_string())
    print("\ncells per patient x type:\n", pd.crosstab(m.type, m["sample"]).to_string())
    g = gate_p(c); g.to_csv("results/pilot/adt_gate_p.tsv", sep="\t", index=False)
    print("\n", g.to_string(index=False))
    a = auc(c); a.to_csv("results/pilot/adt_rna_auc.tsv", sep="\t", index=False)
    print("\nRNA>0 -> ADT AUC:\n", a.to_string(index=False))
    n = int(g["pass"].sum())
    print(f"\nGate 3 P: patients passing = {n}/{len(g)} -> {'PASS' if n >= 2 else 'FAIL'}")


if __name__ == "__main__":
    main()
