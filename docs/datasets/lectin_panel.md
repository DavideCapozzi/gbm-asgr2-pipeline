# Lectin panel — prior + data + targetability (session 5, 2026-11-27)

Data: Core GBmap (Census 2025-11-08, c888b684), 134,032 myeloid cells, 15 genes (`scripts/pilot/panel_genes.txt`).
Fine labels: Core GBmap `annotation_level_3/4` read remotely from the h5ad obs, joined on `observation_joinid` (100 % joined; CL "macrophage" = TAM-BDM, "microglial cell" = TAM-MG, 1:1).
Scripts: `census_detectability.py` → `pilot_checks.py --rank` (`results/pilot/panel_rank.tsv`) → `fine_labels.py` (`results/pilot/panel_fine.tsv`, `panel_fine_rank.tsv`).
Prior = Europe PMC TITLE_ABS hits `glioma AND gene AND (macrophage OR microglia OR myeloid)` / same + single-cell (`scripts/lit/prior_counts.sh`).

Columns: rank = order by `frac_donors_ge5` in the best CL type (donors with ≥ 50 cells); BDM/MG % = cells > 0 in TAM-BDM / TAM-MG; donors BDM>MG = of 53 donors with ≥ 50 cells in both; depth = BDM−MG sign agrees in 3 UMI terciles.

| rank | gene | family | prior (gm / sc) | Pace S1 | ADT GSM4972212 | best type (%) | frac donors ≥5 % | BDM % | MG % | BDM/MG | donors BDM>MG | depth | best fine subtype (%) | targetability |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | CLEC7A | C-type | 2 / 2 | yes (hub) | — | Mono 70.0 | 1.00 | 61.7 | 53.4 | 1.16 | 34 | 3/3 | DC1 / cDC1 80.4 | β-glucan ligands; not assessed |
| 2 | LGALS3 | galectin | 6 / 4 | yes | Mac2 | Mono 69.3 | 1.00 | 50.2 | 19.0 | **2.64** | **50** | 3/3 | Mono anti-infl 75.9 | not assessed (soluble/intracellular) |
| 3 | SIGLEC10 | Siglec | 3 / 2 | yes (hub) | — | MG 41.3 | 1.00 | 38.9 | 41.3 | 0.94 | 17 | 3/3 MG>BDM | cDC1 56.5 | not assessed |
| 4 | CLEC4A | C-type | 0 / NA | yes (hub) | — | DC 33.7 | 1.00 | 20.4 | 11.7 | 1.74 | 34 | 3/3 | cDC2 47.8 | not assessed |
| 5 | CD33 | Siglec | 6 / 1 | yes | — | Mac 32.7 | 0.98 | 32.7 | 31.4 | 1.04 | 27 | 3/3 MG>BDM | TAM-BDM MHC 44.2 | (CD33 antibodies exist, not assessed) |
| 6 | SIGLEC9 | Siglec (control) | 3 / 2 | yes | — | Mac 24.7 | 0.97 | 24.7 | 21.3 | 1.16 | 28 | 2/3 | TAM-BDM INF 30.1 | control |
| 7 | CLEC5A | C-type | 2 / 1 | yes | — | Mono 36.4 | 0.96 | 31.3 | 12.9 | **2.43** | **45** | 3/3 | Mono hypoxia 69.7 | not assessed |
| 8 | ASGR1 | C-type (ASGPR) | 0 / 0 | ? (list truncated) | — | Mono 39.4 | 0.92 | 16.8 | 3.0 | **5.60** | **49** | 3/3 | Mono anti-infl 41.8 | ASGPR major subunit; see ASGR2 |
| 9 | SIGLEC7 | Siglec | 1 / 1 | yes (hub) | — | Mac 21.4 | 0.91 | 21.4 | 13.4 | 1.60 | 39 | 3/3 | TAM-BDM MHC 29.8 | not assessed |
| 10 | CLEC12A | C-type (control) | 1 / 1 | yes (hub) | CD371 | Mono 30.8 | 0.88 | 12.1 | 5.3 | 2.28 | 33 | 3/3 | cDC1 33.3 | lineage control |
| 11 | **CLEC10A** | C-type (MGL) | 0 / 0 | yes | CD301 | DC 35.7 | 0.86 | 6.2 | 0.9 | 6.89 | 34 (median +0.6 pt) | 3/3 | **cDC2 56.0**; TAM-BDM MHC 19.2 | **preclinical**: Tn/GalNAc glycan vaccines and glycomimetic peptides (E28, E29); off-tumour = peripheral/skin DCs, M2a macrophages |
| 12 | MRC1 | C-type (lineage ref.) | 2 / 0 | ? | CD206 | Mono 40.9 | 0.85 | 18.5 | 4.4 | 4.20 | 42 | 3/3 | Mono anti-infl 65.7 | lineage reference |
| 13 | SIGLEC1 | Siglec (lineage ref.) | 1 / 1 | ? | CD169 | Mono 17.9 | 0.65 | 15.9 | 8.5 | 1.87 | 35 | 3/3 | TAM-BDM INF 40.4 | lineage reference |
| 14 | **ASGR2** | C-type (ASGPR) | 0 / 0 | yes (hub) | none | Mono 9.9 | 0.62 | 3.3 | 1.5 | 2.20 | 35 (median +0.2 pt) | 3/3 | **cDC2 15.1**; Mono naive 13.1 | **clinical chemistry, liver only**: GalNAc-siRNA conjugates via hepatocyte ASGPR (E26); no brain/GBM attempt (E30); liver = on-target off-tumour sink |
| 15 | CD209 | C-type | 0 / 0 | yes | CD209 | Mono 8.7 | 0.23 | 4.0 | 0.6 | 6.67 | 31 | 3/3 | Mono anti-infl 18.9 | not assessed |

Reading: ASGR2 and CLEC10A are in the bottom third (rank 14, 11 of 15). Above both, with depth 3/3 and BDM/MG ≥ 2: **LGALS3, CLEC5A, ASGR1** (non-control) plus the control CLEC12A. Paired per donor they are BDM > MG in 50, 45, 49 of 53 donors; ASGR2 and CLEC10A only 35 and 34, with median gaps of 0.2 and 0.6 points. CLEC10A and ASGR2 peak in cDC2 (56 %, 15 %), not in TAMs.
Limit: BDM/MG ratios can restate the lineage split (skeptic, session 3); the within-lineage fine subtypes (Mono hypoxia, TAM-BDM MHC, cDC2) are the non-trivial signal. One dataset only; not yet replicated.
