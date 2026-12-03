# Flags for review

Items raised rather than resolved, per CLAUDE.md "What to flag rather than fix".

## F1. `cell-eval2` is not Arc's cell-eval (deviation from PROJECT.md Section 2.2)

**RESOLVED 2026-12-02: reviewer confirmed Arc's `cell-eval`, pinned 0.8.2. PROJECT.md Section
2.2 has been corrected from `cell-eval2` to match.**

**CPU-only claim: VERIFIED for cell-eval 0.8.2** (the original claim came from cell-eval2's docs).
- Declared dependencies: anndata, igraph, pdex, polars, pyarrow, pyyaml, scanpy, tqdm. No torch,
  cupy, jax or tensorflow. No `cuda` or `device` references in the package source.
- `scripts/check_cell_eval_cpu.py` ran `MetricsEvaluator` with profile `full` (including the pdex
  Wilcoxon DE step) with `CUDA_VISIBLE_DEVICES=-1`, Python 3.11.18. It completed in 8.9 s on a
  small synthetic fixture (300 genes, 5 perturbations plus control, 80 cells each) and no GPU
  library was imported. Output: `results/env_checks/cell_eval_cpu.json`.
- The fixture is synthetic and exists only to exercise the code path. It is not data and none of
  its numbers are results.
- Limit of this check: it shows the code path runs on CPU, not how long it takes on real data
  (many thousand cells, ~18k genes). Runtime on real data is untested.

**Metrics cell-eval 0.8.2 provides** (registered names): pearson_delta, mse, mae, mse_delta,
mae_delta, discrimination_score_l1/l2/cosine, pearson_edistance, overlap_at_N/50/100/200/500,
precision_at_N/50/100/200/500, de_spearman_sig, de_direction_match, de_spearman_lfc_sig,
de_sig_genes_recall, de_nsig_counts, pr_auc, roc_auc, clustering_agreement.

**Not provided by cell-eval, so ours to implement per PROJECT.md 2.2:** the Ahlmann-Eltze L2 on the
1,000 most highly expressed control genes, and the PerturBench rank metric (0 perfect, 0.5 random).
cell-eval's `pearson_delta` and `mse` have not yet been checked against the Ahlmann-Eltze
formulas (not read in this step). Do that before Gate 3 and decide whether both versions are reported.

PROJECT.md says `pip install cell-eval2`. On PyPI (checked 2026-12-02):

| Package | Summary | Authors | First upload | Latest |
|---|---|---|---|---|
| `cell-eval` | Evaluation metrics for single-cell perturbation predictions | Arc Institute (arcinstitute.org emails) | 2025-05-22 | 0.8.2 |
| `cell-eval2` | Clean, streamlined, GPU-accelerated reimplementation of cell-eval | none listed | 2026-08-20 | 0.22.0 |

`env/requirements.txt` pins `cell-eval==0.8.2` (the Arc package). `cell-eval2`
is a separate, third-party reimplementation; using it would change what the
metrics are. Decision needed: confirm `cell-eval`, or justify `cell-eval2`.
Also confirm `cell-eval` 0.8.2 runs on CPU as PROJECT.md assumes (not yet
tested; no data has been touched).

## F2. Which LINCS release was CellGemma fine-tuned on is not stated

**STATUS 2026-12-02: coverage is enumerated for both public GEO releases (below, and
`results/gate0b/`). Which release CellGemma used is NOT resolved: no public source names it.**

Checked: the gemma.ai model card, the Hugging Face README for `google/cellgemma-e4b` and its file
listing (archived in `data/provenance/cellgemma_hf_card/`), the Google blog post, and a web search
for a technical report (none found). None gives a GEO accession, release date, data level
(Level 3 versus Level 5), gene space, or the L1000 train/test cell lines. The card states only
that fine-tuning data was "pseudobulked, subsetted to protein-coding genes, library-size
normalized, and log1p transformed", and describes L1000 as a bulk chemical screen.

Benchmark rows on the card for L1000: Unseen Pert./Cell, Unseen Perturbation, Unseen Cell Line
(Pearson delta 0.38, 0.34, 0.15; mean-shift 0.28, 0.18, 0.13). An Unseen Cell Line split exists,
so some L1000 lines were held out for that evaluation. Whether they include PC3 or VCaP is not
stated.

What the audit does support: under either GEO release, PC3 and VCAP have extensive compound
coverage and LNCAP has limited coverage (Phase II only). So the accurate wording is that these
lines exist in LINCS and may or may not have been in CellGemma's training split.

**Decoder gene space (fetched 2026-12-02 with reviewer approval, archived in
`data/provenance/cellgemma_l1000_decoder/`; analysis `results/gate0b/decoder_gene_space.md`):**
- `decoders/l1000/mean_delta_global.json` has 11,923 genes. It is NOT landmark-only (978).
- Against the LINCS 12,328-gene table (identical in Phase I and II): 946 of 978 landmark genes,
  9,690 of 10,174 best-inferred (BING) genes, 1,986 genes in the table with neither flag, and 247
  decoder genes absent from the table. The absent ones and the 32 "missing" landmarks look like
  HGNC symbol updates (e.g. ATP5F1A, a newer name; AARS missing, newer AARS1), but matching was by
  symbol only, not Entrez ID, so this is not verified.
- Reading: the decoder is in the inferred-gene (12,328-type) space, which exists in Level 3/4/5 of
  both GEO releases. This does NOT distinguish Phase I from Phase II (or the 2020 CLUE release).
- Config: input_dim 12, hidden_dims [32, 32, 32]. `controls_sample.json` (65 MB) not fetched.
- Consequence for Gate 1/2: any prostate evaluation with this decoder must be restricted to this
  11,923-gene list, and the L1000 decoder is a bulk-assay decoder (model card: does not transfer
  to single-cell).

## F4. Validation data: few prostate lines, no single-cell replicates (checked 2026-12-02)

**RESOLVED 2026-12-02 by stating the limit, per reviewer.** PROJECT.md now uses a treatment-induced
AR suppression axis (GSE215943 anchor) with a cross-line comparison as secondary, and states in
Sections 1 and 11 that neuroendocrine states are not covered.

**Answer 1, GSE215943 assay: single-cell.** GEO title "[scRNA-seq]", library source "transcriptomic
single cell", 10x Chromium and NovaSeq 6000, Cell Ranger matrices (record archived as
`data/provenance/validation_metadata/GSE215943_record_extract.txt`). LNCaP, 5 uM enzalutamide for 4,
7 and 14 days, one sample each, plus ONE DMSO sample (harvested at 70-80% confluency; harvest day not
stated) shared by all three time points. It is a subseries of GSE215945, whose siblings are GSE215653
(bulk mRNA-seq, LNCaP, 3 DMSO and 3 enzalutamide day 14: replicates for the day-14 endpoint) and
GSE216118 (CUT&RUN). Authors' title frames it as therapy-induced neuroendocrine differentiation; the
GEO metadata has no neuroendocrine annotation.

**Answer 2, one time-boxed search (GEO DataSets query set, 3 web searches; not exhaustive):**
- No single-cell drug perturbation with matched controls found for NCI-H660, LASCPC-01 or 22Rv1.
- PC3 (AR-null): GSE306429 (Science 2025, 104 compounds, 24 h, duplicate plates, library-matched
  controls, 1.26 M cells; compound identities not in GEO sample metadata, so enzalutamide, abiraterone,
  docetaxel and others are unconfirmed) and GSE270568 (docetaxel, DMSO controls, 393 PC3 cells).
- DU145 and PC3: GSE140440 and GSE149681, docetaxel-sensitive versus resistant (resistance model).
- Baseline only (no perturbation): GSE264518 (22Rv1, DU145, PC3, LNCaP and others), GSE251977 (H660,
  DU145, VCaP, LNCaP).
- Genetic, not drug: GSE225021 (C4-2B toward neuroendocrine states), GSE239276 (LNCaP FOXA2).
- DU145 with ligands: GSE147405.
- Not examined: GSE252883 (Epiregulon superseries; 38 samples), any bioRxiv-only datasets.
- GSE306429 and GSE270568 are now vetted (F6 below). The others are not. Raw metadata for all
  shortlisted series is in `data/provenance/validation_metadata/`; summary in `results/gate0d/candidates.md`.

Original F4 findings follow.

From GEO sample metadata only (`results/validation_replicates/`, archived in
`data/provenance/validation_metadata/`; no expression data read).

- Single-cell series contain only LNCaP, VCaP and LNCaP-derived lines. GSE168733: 3 samples
  (LNCaP enzalutamide 168 h, VCaP DMSO, VCaP enzalutamide 48 h). GSE168668: 4 LNCaP samples
  (DMSO, enzalutamide 48 h, RES-A, RES-B). GSE215943: 4 LNCaP samples (DMSO, enzalutamide 4, 7, 14
  days). PC3, DU145, 22Rv1 and NCI-H660 are in none of them.
- One library per condition in every single-cell series. Replicates (3 per condition) exist only in
  GSE169305 (bulk VCaP, 5 conditions) and GSE168666 ("FARE-seq", 8 LNCaP conditions; assay type not
  verified).
- GSE168733 has no DMSO control at 168 h for its LNCaP 168 h sample (accession GSM5161289 is
  absent from the listing; reason unknown). The only LNCaP DMSO controls are 48 h samples in
  GSE168668. Gate 2 must decide what counts as a matched control.
- PROJECT.md describes GSE215943 as supplying the low-AR, neuroendocrine end. Its metadata shows
  LNCaP under enzalutamide for 4 to 14 days; it does not itself show a neuroendocrine state.
- Effect: the AR-activity axis may rest on very few distinct cell states, and the continuous
  regression in Section 8 may have little leverage at the low-AR end. Needs a decision before
  Stage 1: widen the validation sets (other GEO series with PC3, DU145, 22Rv1 or NCI-H660), or
  state the limit.

## F6. PC3 candidates vetted, and contamination audit of every dataset we would use (Gate 0e, 2026-12-02)

Scripts: `scripts/gate0e_gse306429_compounds.py` (with `--cells`), `gate0e_gse270568_pc3.py`,
`gate0e_contamination_overlap.py`. Outputs: `results/gate0e/`. Provenance:
`data/provenance/validation_metadata/GSE306429_pseudobulk_obs.csv`, `data/provenance/emeraldbay/`.

**Bytes transferred (cap 40 MB per read, report threshold 50 MB, none reached).** GSE306429
pseudobulk `obs` table: 2,431,157 bytes of a 120 MB file. Six `obs` columns of the per-cell file:
4,872,709 bytes of 25,588,029,957. No expression matrix was read. GSE270568 and the others used
metadata already archived. EmeraldBay cell-line and drug tables: 25 KB.

### GSE306429 (Science 2025, PMID 41129612), PC3 arm

- **Compounds.** 104 compounds across 10 lines; 85 non-DMSO compounds in PC3. **None of the five
  named in PROJECT.md (abiraterone, enzalutamide, docetaxel, cabazitaxel, olaparib) is present, nor
  bicalutamide, flutamide or goserelin.** Rucaparib and veliparib (PARP inhibitors, the class of
  olaparib) are present but are different drugs.
- **AR-pathway relevance (my reading from general knowledge; compound annotations not checked).**
  Compounds that act on AR or its chaperone in AR-positive cells: AZD-3514 (reported AR
  down-regulator), the HSP90 inhibitors geldanamycin and NVP-AUY922 (AR is an HSP90 client), BET and
  HDAC inhibitors (known to alter AR signalling). Dexamethasone and calcitriol act through other
  nuclear receptors. PC3 is AR-null, so none of these can produce an AR-suppression contrast there.
  The AR score of PC3 under any of them is expected to stay near zero. NOT verified: no expression data read.
- **PC3 cells.** 149,381 of 1,257,778 cells (10 lines). DMSO 16,383 (replicate 1: 7,842; replicate 2:
  8,541). Treated 132,998 over 173 compound x dose x replicate rows; median 754 cells per row, 10th
  to 90th percentile 560 to 1,014. Two rows under 50 cells: doxorubicin 0.1 uM replicate 1 (2 cells)
  and ibudilast 3 uM replicate 1 (28 cells).
- **Conditions.** 96 distinct compound x dose conditions (85 compounds; 8 compounds at more than one
  dose; range 0.0001 to 10 uM), one timepoint (24 h). 77 have both replicates, 75 have both
  replicates at 50 cells or more.
- **Control structure.** DMSO is on every PC3 plate: 20 wells over 6 plates (ILD1-004: 6, ILD1-008: 6,
  ILD2-005, -006, -017, -018: 2 each). Replicate 1 is plates ILD1-004, ILD2-005, ILD2-006; replicate 2
  is ILD1-008, ILD2-017, ILD2-018. So controls are in-plate and replicate-matched, which supports
  "library-matched". DMSO is recorded as dose 1.0 in the `dose_uM` field; what that means for a vehicle
  is not stated. Assay: 10x with TotalSeq-B hashtags, demultiplexed to wells (GEO processing text).
- **Contamination, named corpora.**
  - LINCS L1000 (fine-tuning, bulk). **67 of 85 PC3 compounds matched by name to a LINCS PC3
    signature** (lower bound: alphanumeric match only; for example Rapamycin versus sirolimus and
    Sunitinib Malate versus sunitinib are unresolved). The 18 unmatched are listed in
    `results/gate0e/gse306429_contamination_overlap.json`. So the compound-by-line pairs are largely
    exposed at the bulk level IF the PC3 split was in training (F2: not stated). The assay differs (bulk,
    inferred-gene space, 6 h or 24 h).
  - EmeraldBay (fine-tuning). Its 52 lines include no prostate line (Lung 14, Bowel 9, Pancreas 8, and
    others); no PC3. Of 27 drugs in its metadata table, one matches a GSE306429 PC3 compound
    (dabrafenib). Drug-table note: 91 treatments including combinations are described, 27 drugs listed.
  - Tahoe-100M: no prostate line (Gate 0), so no PC3 exposure. Compound overlap on other lines not
    checked (drug list not archived). SciPlex 3: lines A549, K562, MCF7 only, so no PC3 exposure; compound
    overlap not checked.
  - TISCH2: not in the 190-dataset catalogue; PMID 41129612 not in the catalogue.
  - Norman, Nadig and Replogle, VCC, Parse 10M PBMC, Dong PBMC: genetic or cytokine screens in other
    cell types; no PC3.
- **Contamination, scBaseCount (pre-training).** GEO public 2025-10-23, submitted 2025-08-25, so it
  precedes the Hugging Face model page (created 2026-09-27) by about 11 months. scBaseCount was
  launched 2025-02 (bioRxiv 2025.02.27) and is described as autonomously updated, built from public 10x
  data on SRA. Whether the CellGemma pre-training snapshot post-dates 2025-10 is NOT stated. The data is
  10x. Whether its reads are on SRA (a requirement for scBaseCount) was not checked. The card says the
  pre-training data are "non-perturbation"; how drug-treated samples were screened out is NOT stated.
  Exposure is therefore possible and unresolved; if present it would be to unperturbed-style expression
  of treated PC3 cells, not to a labelled drug response.

### GSE270568 (public 2024-09-13), PC3 arm

- 605 cells in total, one GEO sample per cell: PC3 393, MDA-MB-231 212. **Smart-seq2, plate-based,
  full length, HiSeq 4000, hg19 htseq counts. Not 10x, no UMIs.**
- PC3 groups: DMSO 111, cis_DPT1 68, cis_D10 55, doc_D1 45, doc_D10 89, doc_progeny_1 12,
  doc_progeny_2 13. Compounds: **docetaxel (in PROJECT.md's list) and cisplatin (not in it)**.
- Design: chemotherapy for 72 h, then recovery for 1 or 10 days in drug-free medium. These are
  post-treatment recovery states and derived surviving populations ("progeny"), not acute responses.
  Doses are not in the sample metadata. No batch or replicate field in the metadata; replicate structure
  is unknown. Controls: DMSO cells (111 PC3), no stated plate or batch.
- Contamination: not in TISCH2. LINCS has PC3 signatures for both drugs (cisplatin 18 in Phase I;
  docetaxel 2 + 2 in Phase I, 6 in Phase II; bulk). Not 10x, so by the scBaseCount description
  (10x data from SRA) it should not be in scBaseCount; I read that description from search snippets and
  the preprint's body was not checked. CELLxGENE and HCA inclusion not checked.
- Fit to the decoders: the card says decoders do not transfer across assays with different
  normalization or technology; this Smart-seq2 set has neither 10x nor Tahoe-like chemistry.

### Primary datasets (contamination check, from archived metadata)

| Dataset | Assay (GEO) | Public | In TISCH2 | Compound exposure in fine-tuning corpora | scBaseCount |
|---|---|---|---|---|---|
| GSE215943 (LNCaP, enzalutamide 4/7/14 d) | 10x Chromium scRNA-seq | 2022-10-28 | No | Enzalutamide: LINCS VCAP 8, PC3 2 + 6, LNCaP 0 (bulk). No prostate line in Tahoe, EmeraldBay or SciPlex | Eligible (10x, 28 months before the Feb 2025 launch); inclusion unknown |
| GSE168668 (LNCaP DMSO, enzalutamide 48 h, RES-A/B) | 10x v3 scRNA-seq | 2021-08-17 | No | as above | Eligible; inclusion unknown |
| GSE168733 (LNCaP ENZ 168 h, VCaP DMSO, VCaP ENZ 48 h) | **Drop-seq** (Dolomite), not 10x | 2021-08-16 | No | as above | By the 10x-only description, not eligible (not verified in the body) |

New facts from this check: **GSE168733 is Drop-seq, not 10x.** The ΔAR axis would therefore mix
technologies (10x, Drop-seq) within the VCaP and 168 h LNCaP conditions, and the VCaP 48 h pair is
the only VCaP contrast. Also, the GEO `library_source` for GSE168668 and GSE168733 reads
"transcriptomic" (not "transcriptomic single cell"), though the titles say scRNA-seq and the
protocols describe 10x and Drop-seq. I treat both as single-cell on the protocol text.

GSE140440 and GSE149681 (DU145 and PC3, docetaxel-sensitive versus resistant): public 2020-09-01 and
2023-04-01. Not vetted for compounds or cells. No vehicle arm, so I would not use them as ΔAR conditions.

### Does PC3 give the AR suppression axis a usable low-AR anchor?

**As a graded suppression axis: no. As a baseline-level anchor and a null-contrast control: yes, with
a stated limit.**
- Primary graded axis, unchanged: 5 treated conditions (GSE215943 x 3, GSE168668 x 1, GSE168733 VCaP
  x 1), in 3 lines, 2 technologies.
- PC3 adds, by data: GSE306429 gives 96 compound x dose conditions (85 compounds, 24 h, in-plate DMSO),
  and GSE270568 gives 6 treated groups (4 recovery, 2 progeny). All sit at one AR state: a low baseline
  with ΔAR expected near 0. Up to 102 conditions are added, but at one x position, so they add no leverage
  for a slope on ΔAR. They would inflate the condition count without informing the question.
- What they can do: (a) give the cross-line secondary a low-AR line (3 lines instead of 2), (b) act
  as a null contrast. If CellGemma error in PC3 tracks perturbation magnitude as it does in LNCaP and
  VCaP, error is not specifically about AR suppression. This is a pre-specifiable comparison, not an
  extension of the axis.
- Limit and confound: PC3 low AR is a lineage state, not a treatment-induced one. Pooling PC3 into the
  graded axis would reintroduce the line-identity confound the redesign removed. Also, none of the
  PROJECT.md drugs is in GSE306429, so the drug-matched comparison (enzalutamide in PC3 and in LNCaP)
  cannot be made. The only drug shared across lines is docetaxel (GSE270568 PC3 only, no AR-positive arm).
- Not verified: PC3's AR score in these data. No expression data were read.

Decision needed: whether GSE306429 enters as a null-contrast set (with the per-condition counts above,
excluding the two under-50-cell rows) and GSE270568 stays out (Smart-seq2, post-recovery design, no
replicates, no doses). Also whether Gate 1 should first check scBaseCount SRA coverage of GSE306429.

## F5. Mao et al. model count

The Section 1 request said Mao et al. (arXiv:2604.27646) benchmarked 11 models. The arXiv v2 abstract
(23 Nov 2026) says nine VC models, and v1 gives no count. PROJECT.md says nine. If 11 comes from the
paper body (for example counting baselines), update the wording after reading it.

## F3. TISCH2 contains prostate cohorts (Gate 0c, 2026-12-02)

Source: TISCH2 gallery catalogue, archived in `data/provenance/tisch2/` (retrieved 2026-12-02).
Output: `results/gate0c/`. Catalogue: 190 datasets, 51 cancer-type prefixes.

**TISCH2 has 6 PRAD datasets: 53 patients, 208,469 cells. All 6 have Treatment = None in the
catalogue. Observational tumour scRNA-seq, not drug perturbation.**

| Dataset | Patients | Cells | Platform | Sample | Paper |
|---|---|---|---|---|---|
| PRAD_GSE176031 | 11 | 18,807 | Drop-seq | Primary | Nat Commun, epithelial cell states |
| PRAD_GSE137829 | 6 | 8,640 | 10x | Primary | Commun Biol, luminal-neuroendocrine transdifferentiation |
| PRAD_GSE141445 | 13 | 33,441 | 10x | Primary, Metastatic | Nat Cell Biol, cell types in progression |
| PRAD_GSE143791 | 16 | 36,850 | 10x | Metastatic | Cancer Cell, bone metastases |
| PRAD_GSE150692 | 1 | 6,710 | 10x | Primary | eLife, mouse and human prostate atlas |
| PRAD_GSE172301 | 6 | 104,021 | 10x | Primary | J Pathol, mouse and human prostate fibroblasts |

Distinction that matters:
- Catalogue treatment labels exist for 40 of 190 datasets (Immunotherapy 31, Targeted therapy 6,
  Chemotherapy 2, Immunotherapy/Chemotherapy 1), across 21 cancer types. **None is prostate.**
- The model card describes the TISCH2 fine-tuning data as "clinical cohorts treated with clinical
  therapies". If only the 40 treatment-labelled cohorts were used, CellGemma saw no prostate from
  TISCH2. If all 190 were used, it saw 208k prostate tumour cells, but as untreated tumour
  profiles. Which of the two is NOT stated and cannot be settled from public text.
- Either way, no TISCH2 prostate cohort contains a drug perturbation with matched controls. At
  most the model has seen prostate baseline cell states, including a luminal-neuroendocrine
  transdifferentiation cohort (GSE137829) and a metastatic cohort (GSE143791), which sit on the
  progression axis this project uses. That does not break the lineage-transfer framing for drug
  response, but "the model has never seen prostate" would be false under the all-190 reading.
  Methods should say "no prostate drug-perturbation data in single-cell form" instead.
- Caveat on the catalogue field: Treatment = None means none is recorded in the TISCH2 catalogue.
  Patients in the underlying papers may have had prior therapy (for example the bone-metastasis
  cohort). Not checked against the papers.
- No overlap with planned validation data: GSE168733, GSE168666/7/8, GSE169305, GSE215943 and
  PMID 33664492 are all absent from the TISCH2 catalogue.

Decision needed: whether to treat the "all 190" reading as a sensitivity case, and whether
Methods wording changes as above. A further audit (not done) would be asking the CellGemma
authors, or checking the training split files, which cohorts were used.

The CellGemma model card (archived in `data/provenance/cellgemma_model_card/`)
describes L1000 only as a "high-throughput bulk chemical screen profiling
thousands of small molecules across a broad panel of human cancer cell lines".
It does not name the release (GEO Phase I GSE92742, Phase II GSE70138, or the
2020 CLUE expansion) or the data level. Gate 0b audits both GEO releases. The
2020 CLUE release is not audited (large download, outside GEO).

The same card reports "L1000 Unseen Cell Line" benchmark rows, which implies
some L1000 cell lines were held out in at least one evaluation split. Whether
PC3 or VCaP were among them cannot be read from the card. The claim in
PROJECT.md Section 6 ("the model has seen prostate lines in bulk data") should
be checked against the model's training split files before it goes in Methods.

## F7. GDSC-ranking design: feasibility checks (2026-12-02)

Proposal under test: give CellGemma untreated expression of several prostate lines, predict each
line's response to one drug, rank lines by predicted suppression of a proliferation signature, and
compare with GDSC sensitivity; success is beating a "generally most sensitive line" baseline.
Scripts `scripts/gate0f_*.py`, outputs `results/gate0f/`. No CellGemma or pipeline work done.

**Source change.** cancerrxgene.org returns HTTP 410 (snapshot in `data/provenance/gdsc_cmp/`) and
points to Sanger Cell Model Passports. Files used: GDSC1 and GDSC2 fitted dose response (release
27Oct23) and the model list (2026-10-13); sizes and SHA-256 in `data/provenance/gdsc_cmp/MANIFEST.json`.
Methods must cite Cell Model Passports. Raw per-concentration zips (63.3 and 117.2 MB) not downloaded
by decision: fitted AUC primary, IC50 secondary, max concentration from the fitted table.
Fitted tables carry SANGER_MODEL_ID and name, not COSMIC ID; COSMIC IDs come from the model list.

**Step 1, coverage (usable = AUC and LN_IC50 present; RMSE <= 0.3 changes no count).** Models by
COSMIC ID: LNCaP-Clone-FGC 907788, VCaP 1299075, PC-3 905934, DU-145 905935, 22RV1 924100, NCI-H660
1330975 (one model each).
- LNCaP+VCaP+PC3 together: GDSC1 318 drugs, GDSC2 269, 494 distinct names in either, 93 in both.
- Adding DU145 and 22Rv1: GDSC1 317, GDSC2 269 (no loss). NCI-H660 is GDSC2 only: 179 drugs, 164 shared with all five.
- Metrics: AUC, LN_IC50, Z_SCORE, RMSE, MIN_CONC, MAX_CONC. No per-concentration viability in the fitted tables.
- No enzalutamide, abiraterone or cabazitaxel in GDSC. Bicalutamide in GDSC1 only (two entries, max 1.024 and 10 uM;
  AUC 0.88 to 0.98, essentially no response); GDSC2 has it only in NCI-H660. AZD3514 (target AR) is in GDSC1: AUC LNCaP 0.82,
  PC3 0.92, VCaP 0.92. Docetaxel, olaparib, cisplatin are present.
- Baseline diagnostic on GDSC alone (line most sensitive to the other drugs, LNCaP in every case, picks the truly most sensitive
  line): GDSC2 3 lines 171/269 = 0.64 (chance 0.33), 5 lines 0.49 (chance 0.20); GDSC1 3 lines 0.47, 5 lines 0.31. The baseline is
  strong, especially in GDSC2. Max concentration spans 0.008 to 4000 uM across drugs (median 10).

**Step 2, GSE211721.** Bulk RNA-seq (TruSeq stranded polyA), 10 samples = 2 biological replicates each of LNCaP, VCaP, DU145,
PC3, DuCaP; untreated, exponential growth, RPMI with 5 to 10% FBS (per-line serum not stated). GEO holds one RSEM TPM file (GRCh38,
Gencode v33, duplicate symbols averaged), no counts; reads on SRA PRJNA871891. No 22Rv1 or NCI-H660. Not single-cell, and TPM is
length-normalised, so CellGemma's count-based top-1000 ranking would not be reproduced exactly; decoders do not transfer bulk to single-cell.

**Step 3, names (no PubChem or InChIKey in these files; name-level only, lower bound).** GDSC three-line drugs (494 to 495 names) matched to
GSE306429 PC3 compounds: 28 clean + 1 probable (JNK-9L) = 29 of 85; GDSC1 21, GDSC2 19. To LINCS PC3: 219 clean + 3 probable = 222.
In GDSC and GSE306429 and LINCS PC3: 27. Rapamycin and VX-11e match GSE306429 but not LINCS PC3 by name (rapamycin is likely sirolimus in LINCS).

**Step 4, proliferation-signature inference.** No study found linking change in a Hallmark E2F or proliferation signature to GDSC AUC
or viability across a panel. Indirect support only (E2F targets fall under CDK4/6 inhibitors; a static E2F score tracks CDK-inhibitor
sensitivity in breast cancer). Counter-evidence: transcriptional change without growth effect (Niepel 2017), and a shared
viability/cell-death component that confounds signatures (NAR 2019). Treat as an untested assumption. Abstracts only were read.
