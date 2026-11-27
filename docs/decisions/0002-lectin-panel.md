# ADR 0002 — Lectin panel after Gate 1 (2026-11-27, session 5)

## Decision
**(a′) curated lectin module**, with ASGR2 and CLEC10A kept as **targetable receptors** read at subtype level and checked at the protein level next:
1. Module = LGALS3, CLEC5A, ASGR1 (+ CLEC12A control). Each ranks above ASGR2 and CLEC10A, has depth sign 3/3 and BDM/MG ≥ 2, and is BDM > MG in ≥ 45/53 paired donors (Core GBmap).
2. ASGR2 and CLEC10A are kept because they are targetable, not because they are detectable. Their mRNA is weak in TAMs (frac donors ≥ 5 % in TAM-BDM: 0.12 and 0.26; median paired gap 0.2 and 0.6 points), and both peak in cDC2 (15 %, 56 %). Their protein is known (E4 flow, E7 IF). Next step for CLEC10A: CD301 ADT in GSM4972212 (reserve (c), E12). ASGR2 has no ADT, and ASGR1 (the ASGPR major subunit, 5.6× BDM/MG) serves as its proxy.
3. Not chosen: continue (a) unchanged (fails: neither is in the top third); pivot (c) alone (fails: three lectins have mRNA signal); stop (fails: LGALS3, CLEC5A and ASGR1 lie beyond the lineage references MRC1, SIGLEC1 and CLEC12A, with depth 3/3).

## Numbers (Gate 1 criteria as proposed in the session-5 prompt, unchanged)
`results/pilot/panel_rank.tsv`, `results/pilot/panel_fine_rank.tsv`, table `docs/datasets/lectin_panel.md`. Core GBmap: 134,032 myeloid cells (61,134 TAM-BDM, 54,722 TAM-MG, 14,215 Mono, 3,961 DC), 65 donors with ≥ 50 TAM-BDM, 53 with ≥ 50 in both BDM and MG.

## Targetability (A7, literature level)
- ASGPR (ASGR1/ASGR2): the GalNAc ligand chemistry is clinical, but only for hepatocyte delivery (E26, E27). Nothing in brain or GBM (E30). Any systemic GalNAc conjugate meets the liver first (on-target off-tumour sink); BBB untested.
- MGL (CLEC10A): preclinical only. Tn-MUC1 glycopeptide vaccines with a GalNAc glycocluster target MGL on DCs (E28, mice), and glycomimetic peptides bind human CLEC10A at nM (E29, murine ovarian model). In GBM the Tn–MGL axis is immunosuppressive (E6–E9). Off-tumour: peripheral and skin DCs, M2a macrophages.

## What would overturn it
- Replication (A6: glioma cohort atlas h5ad, or GSE182109): LGALS3/CLEC5A/ASGR1 BDM > MG in < 2/3 of donors → module drops to lineage restatement → (c) or stop.
- A within-lineage test (BDM subtypes only, depth-matched) shows no subtype structure → the module only restates BDM vs MG.
- CD301 ADT not above background in cDC2 / TAM-BDM in GSM4972212 → CLEC10A targetability claim loses its sc protein support.
No `skeptic` run: the prompt requires one only for pivot or stop.
