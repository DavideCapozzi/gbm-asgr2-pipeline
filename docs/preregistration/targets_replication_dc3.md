# Pre-registration v2: blind replication of the state result (A) and the DC3 check (B)

Written 2026-12-10 (session 11), before any readout of a target, panel or set gene in GSE163120. Frozen by the commit
that adds it. **v1 (`targets_atlas_state.md`) applies to everything not listed here.**

## 1. Cohort and label map
GSE163120 (Pombo Antunes 2021, PMID 33782623), human CD45+ cells, IDH-wild-type, raw Cell Ranger counts (GEO).
Files: GSM4972211 (newly diagnosed, 7 patients) and GSM4972210 (recurrent, 5 samples). Prep:
`scripts/pilot/tasrep_prep_gse163120.R`. Patient `R4` = samples `R4` + `R4 n.c.` (taken as one patient from the
names). Stratum rGBM for the recurrent file (dropped in S2). Genes = those present in both files; nCount = all genes
of the cell's file.

| author label | compartment | basis |
|---|---|---|
| Monocytes | Mono | author label |
| TAM 1 | BDM | monocyte-derived TAM: outnumbers TAM 2 at recurrence (GEO summary) |
| TAM 2 | MG | microglia-derived TAM; P2RY12, TMEM119 high |
| DC 2 (recurrent) | cDC2 | FCER1A 88 % |
| DC (newly diagnosed) | cDC2 | coarse cluster, mostly cDC2 with some cDC1 |
| prol. TAM; DC 1 (cDC1), DC 3 (migratory), DC 4 (pDC); lymphoid, mast | excluded | mixed origin / other lineage |

## 2. A: replication of C (state), new cohort only
Run: `TAS_COHORTS=GSE163120 TAS_TAG=tasrep_`. Rules, verbatim from the session prompt:

> - Per ciascuno dei 4 test (ASGR2 e CLEC10A x C1, C2):
>   - **REPLICATO:** almeno 5 pazienti valutabili (>= 20 positive e >= 20 negative in Mono+BDM), stima
>     DerSimonian-Laird con lo stesso segno della scoperta (tutti < 0), BH q < 0.05 sui 4 test.
>   - **NON REPLICATO:** almeno 5 pazienti, ma segno opposto oppure q >= 0.05.
>   - **NON VALUTABILE:** meno di 5 pazienti.
> - Si riporta anche il numero di pazienti con segno negativo.
> - L'ipotesi principale è ASGR2-C1. Se non è valutabile in GSE163120, si passa al ripiego 1 nella stessa sessione,
>   se c'è tempo; altrimenti resta per la sessione 12.
> - **A sulla coorte nuova:** solo descrittivo, perché in Core GBmap le % per etichetta sono già state viste.

"Patients" = patients used in the pooled estimate (evaluable and converged). The `tier` column of a one-cohort run is
not used. Secondary, decides nothing: the three cohorts together (`TAS_TAG=tas3_`).

## 3. B: CLEC10A and MHC-II without DC3-like cells
Verbatim from the session prompt:

> - Punteggio DC per cellula, da geni di identità DC scelti dalla letteratura, ciascuno con il suo ID e il titolo.
> - Il punteggio deve escludere MHC-II, CD74, CIITA, i geni dei pannelli e il bersaglio.
> - Esclusione: le cellule Mono/BDM con un punteggio DC sopra il 10° percentile delle cDC2 dello stesso paziente.
> - Poi si ripete B (pannello AP) per CLEC10A in Mono e BDM.
> - **"Robusto alle DC3"** se il pannello AP resta CONFERMATIVO secondo la regola v1. **"Spiegato dalle DC3"** se
>   scende a ESPLORATIVO.
> - Sensibilità, che non decide: il punteggio DC usato come covariata a livello di cellula.

**DC score** = mean log1p(counts / nCount x 1e4) over **FCER1A** and **FLT3**.
- FCER1A: PMID 32610077, "Transcriptional and Functional Analysis of CD1c+ Human Dendritic Cells Identifies a
  CD163+ Subset Priming CD8+CD103+ T Cells"; PMID 31474513, "Single-Cell Analysis of Human Mononuclear Phagocytes
  Reveals Subset-Defining Markers and Identifies Circulating Inflammatory Dendritic Cells".
- FLT3: PMID 32735845, "Differential IRF8 Transcription Factor Requirement Defines Two Pathways of Dendritic Cell
  Development in Humans".

**Operational choices** (fixed here):
- "Above" = strictly greater. A patient with < 20 cDC2 cells takes the percentile of all cDC2 cells of the cohort.
- Run: the three cohorts, `TAS_DC_EXCLUDE=1 TAS_TAG=tasdc_`; baseline = the same without exclusion (`tas3_`).
- Direction (v1 §5 iii) with three cohorts: same sign in every cohort with >= 2 evaluable patients, at least two
  such cohorts. With two cohorts this is v1 unchanged.
- The result to explain is MHC-II, so "AP panel stays CONFIRMATORY" = at least one of HLA-DRA, -DRB1, -DPA1, -DPB1,
  -DQA1, -DQB1 is CONFIRMATORY with logFC > 0. Judged separately in Mono and BDM. A compartment whose baseline does
  not meet this is **NON VALUTABILE**. The number of genes kept and their logFC before / after are reported.
- Covariate sensitivity: per patient, all cells kept, `MHC-II score ~ CLEC10A+ [+ DC score] + log(nCount)`,
  DerSimonian-Laird over patients.
- Limit: with single-UMI data a DC3 cell with no FCER1A / FLT3 count is not removed.

## 4. Seen before writing (disclosure)
- All session 10 results (GSE182109 + GSE162631), which set the predicted directions.
- Core GBmap includes the GSE163120 RNA: % > 0 of both targets by fine label was seen. The axis, hypoxia and
  positive-vs-negative contrasts were never computed there, so A (replication) is blind for C only.
- This session, GSE163120: GEO metadata; cells per patient x author label; integer check on the first 2000 rows of
  each file; per author label % > 0 of P2RY12, TMEM119, CX3CR1, FCER1A, FLT3, CLEC9A, BATF3, LILRA4, CCR7, LAMP3.
  No target, panel or set gene was read.
- Cell Ranger `aggr` was used by the authors (it may down-sample reads between libraries).

## 5. Fixes
As v1 §8.
