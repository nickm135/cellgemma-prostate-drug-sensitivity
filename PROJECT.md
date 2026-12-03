# PROJECT.md

**Working title:** Predicting differential drug sensitivity in prostate cancer cell lines with CellGemma

**Lead:** Nicholas Mykhaylov (see the manuscript for the corresponding-author address), McMaster University
**Status:** Final design recorded 2026-12-02. Audits (Gates 0 to 0f) complete. Predictor pre-specification (Section 3) is committed separately, before any model is fitted. The pilot (Section 4) and the full panel (Section 5) have been run and scored (Section 15). Open items are in `docs/FLAGS.md` and the overnight decisions are in `docs/NIGHT_LOG.md`.
**Target:** Royal Society Open Science (Registered Report route preferred)

The earlier design (a treatment-induced androgen receptor suppression axis scored with cell-eval) is superseded; its text is in git history up to commit `9e1bede`, and the reasons it was dropped are in Section 6.

---

## 1. The study

### Research question

For a drug held out of the downstream training set, does adding CellGemma's predicted gene-expression response improve identification of whether PC3 or VCaP is more sensitive?

### Why these two lines

Hormone therapy works in prostate cancer and then stops working. Enzalutamide improved survival in men whose disease had progressed after chemotherapy (Scher et al., N Engl J Med 2012;367:1187-97, PMID 22894553), yet resistance follows. Acquired resistance to AR-targeted drugs falls into three groups: restored AR signalling, AR bypass signalling, and complete AR independence (Watson, Arora and Sawyers, Nat Rev Cancer 2015;15:701-11). In one 84-patient series, most castration-resistant tumours collected before enzalutamide and abiraterone were AR-pathway active (85%), with AR-null, non-neuroendocrine "double-negative" tumours the exception, and AR inhibition can shift tumours towards that AR-null state (Bluemn et al., Cancer Cell 2017;32:474-89). Full texts of these were not read for this document; confirm figures before submission.

VCaP expresses the androgen receptor. PC3 lacks it. PC3 is therefore an example of AR-independent prostate cancer, one route advanced disease can take. It is not a general stage of progression, and most castration-resistant disease retains AR. The two lines differ in AR biology, so a drug that depends on AR signalling is expected to separate them, and a cytotoxic or pathway-specific drug may separate them for other reasons. The question is whether CellGemma's predicted transcriptional response carries information about which line a drug hurts more, beyond what the drug's chemistry already tells.

### What kind of test this is

**The design is supervised. It is not a test of zero-shot viability prediction.** CellGemma is frozen and used as a feature generator. A downstream predictor is trained on the viability differences of other drugs and asked about a new drug (a held-out scaffold fold). A gain from CellGemma means its predicted expression difference between the two lines adds information that chemistry alone does not, in this trained setting. It does not mean CellGemma predicts viability by itself.

**Two lines support a claim about PC3 and VCaP, not about prostate cancer progression.** Nothing here speaks to castration-resistant or neuroendocrine disease as a stage. **No neuroendocrine claim is made.** **Whether scBaseCount pre-training exposed CellGemma to any of the data used here is unresolved** (Section 8).

### What the work does not do

It identifies no drug, proposes no therapy and makes no claim about treating any patient. An expression-prediction model cannot support such a claim. See Section 12.

---

## 2. Design

### 2.1 Panel and endpoint

- **Panel:** 154 compounds, frozen. File `study/frozen/primary_panel.csv`. Each row has a verified structure (SMILES and full InChIKey), a GDSC2 drug ID, the shared measured library concentrations in µM (7 for 142 compounds, 8 to 21 for the rest), and fitted AUC in PC-3, VCaP and LNCaP-Clone-FGC. The panel was built from GDSC release 27Oct23 (GDSC2) as follows (`study/frozen/README.md`): 274 three-line screening IDs with ordinary library titration wells, 211 after requiring identical full library-dose grids and matching fitted bounds, 154 after requiring an independently retrieved SMILES that matches the Sanger InChIKey, keeping the smallest eligible ID per key.
- **Endpoint (external viability):** GDSC2 fitted AUC. The target for each drug is `auc_PC-3 - auc_VCaP`. A negative value means PC3 is more sensitive (lower AUC); positive means VCaP is. In the panel PC3 is more sensitive for 49 compounds and VCaP for 105. IC50 is not used. Per-concentration viability is not used (fitted curves only; the raw packages were deliberately not downloaded).
- **GDSC source:** Sanger Cell Model Passports. cancerrxgene.org now returns HTTP 410 (`data/provenance/gdsc_cmp/`).

### 2.2 Folds

Five scaffold-held-out folds, frozen in the `fold` column of `study/frozen/baseline_predictions.csv` (sizes 31, 31, 31, 31, 30; 147 Murcko scaffold groups across 154 compounds; no scaffold spans two folds). All three arms use these folds. Fold assignments are not recomputed.

### 2.3 Arms, scored on identical held-out drugs

| Arm | Definition | Result in the frozen baseline file |
|---|---|---|
| Usual-more-sensitive-line baseline | In each fold, predict the line that is more sensitive for the majority of training-fold drugs | 105/154 (68.2%) |
| Chemistry only | Predictor on a 2048-bit Morgan fingerprint (radius 2) of each compound | 100/154 (64.9%) |
| Chemistry plus CellGemma | Same predictor on the fingerprint plus CellGemma's predicted PC3 minus VCaP expression-difference features | not yet run |

Credit for a drug is 1 if the predicted and observed signs agree and 0 otherwise (ties would earn 0.5; none occur in the frozen file). Accuracy is mean credit.

### 2.4 Inputs to CellGemma

- **Controls:** native bulk LINCS L1000 Level 3 vehicle (DMSO) profiles at 24 h from the shared project prefixes for PC3 and VCAP. Phase I has 19 shared projects (CPC001 to CPC014, CPC019, CPC020, ERG012, ERG014, ERG015); Phase II has one project shared by PC3 and LNCAP only, and is not used. The inventory is `study/frozen/lincs_controls.csv`. Project prefixes identify comparable runs, not shared physical plates.
- **Control profile construction (decided 2026-12-02, one baseline per line):** for each line, average the DMSO profiles within each plate, average plates with equal weight within each project, then average the 19 projects with equal weight. This gives one baseline vector per line. Stability is checked by leaving out one project at a time.
- **Model:** CellGemma `google/cellgemma-e4b` at bf16, the released `l1000` ExpressionDecoder and its `mean_delta_global.json`. The decoder constrains every analysis to its 11,923-gene space (Section 8).
- **Prompt:** the fixed template from the model card, one prompt per (compound, line, concentration), with `Drug name:`, `Drug SMILES:` and `Concentration:` in µM.
- **Concentrations:** every shared GDSC library concentration of the compound, exactly as in the frozen panel (1,180 concentrations in all, so 2,360 line-by-concentration predictions for the full grid).
- **Feature per compound:** for each concentration, the decoded log-fold-change vector for PC3 minus that for VCaP, integrated over log concentration by the trapezoid rule and divided by the log-concentration range. This is the frozen `read_features` in `study/frozen/compare.py`.
- **Required file format:** `decoded_lfc.csv` with `inchi_key`, `cell_line` (labels `PC-3` and `VCaP`), `dose_uM` and one column per gene; exactly one vector per compound, line and concentration; no missing grid points; all values finite.

### 2.5 Primary output

The paired difference in accuracy, chemistry plus CellGemma minus chemistry only, on the same 154 held-out drugs, with a 95% interval from resampling drugs with replacement (10,000 resamples, fixed seed), preserving the pairing across arms. The same is reported for chemistry plus CellGemma minus the line baseline, and chemistry minus the line baseline. A second interval resamples whole scaffolds (the original study plan) and is reported alongside; the drug-level interval is primary, as specified on 2026-12-02. No pass or fail threshold is set.

### 2.6 Secondary outputs

- Correlation (Spearman) between predicted and observed signed AUC difference, per arm.
- Accuracy within thirds of |AUC difference| (cut points computed once from the frozen 154 and then fixed), because 36 drugs have |difference| below 0.01 and 63 below 0.02, so their signs are close to noise.
- Negative controls, run through the same evaluator: (a) matched mean-shift-only outputs in place of decoded model outputs (the decoder's mean shift is dataset-wide, so this feature may carry no drug information and then should reproduce chemistry only; verify that), and (b) CellGemma feature rows permuted across drugs.
- Leave-one-project-out stability of the control baseline.
- **Mean-shift correlation diagnostic (added at the user's request on 2026-12-02, before any panel output exists; interpretation fixed in `docs/NIGHT_LOG.md` entry 14).** For each compound, the Pearson and Spearman correlation across the 11,923 genes between its CellGemma feature (the frozen trapezoid feature) and the mean-shift-only feature, summarised across compounds (n, mean, median, quartiles, range, number positive). The same on the integrated per-line log-fold change. A diagnostic only: no threshold, and it changes nothing else.

### 2.7 Detectable effect

N = 154 drugs in five folds bounds what the paired comparison can detect. Reported with the result: the paired accuracy difference detectable at 80% power and two-sided alpha 0.05 is about 2.8 x sqrt(d/154), where d is the fraction of drugs on which the two arms disagree (for d = 0.1, 0.2, 0.3 this is about 7, 10 and 12 percentage points), inflated by the ratio of the scaffold-resampled to the drug-resampled interval width. d is taken from the observed predictions. The gap between the baseline (105) and chemistry only (100) is 5 drugs, so a gain that must also exceed the baseline is a demanding test.

---

## 3. Pre-specified predictor

Committed before any model is fitted, on 2026-12-02. Nothing in this section may be changed after the first CellGemma prediction is saved; a change before then is recorded in `docs/FLAGS.md` with its reason.

**One deviation from the stated defaults, and why.** The default was L2-regularised logistic regression. The primary predictor here is instead the frozen ridge regression in `study/frozen/compare.py` (L2-regularised linear regression on the signed AUC difference, the sign of the prediction being the call). Reason: the chemistry-only arm (100/154) and the line baseline (105/154) in the frozen baseline file were produced by that code, and the three arms must be scored by one pipeline on identical footing. Switching the primary model class would recompute the comparator after the design was frozen. L2-regularised logistic regression is run as a pre-specified secondary analysis on all arms (below).

**Primary predictor (frozen, identical for every arm).**

- Model: `sklearn.linear_model.Ridge(alpha=1, solver="lsqr", tol=1e-8)` (scikit-learn 1.9.1), target `auc_PC-3 - auc_VCaP`, call = sign of the prediction.
- Chemistry block: 2048-bit Morgan fingerprint, radius 2, from the panel SMILES.
- CellGemma block: the full 11,923-gene feature vector of Section 2.4 (trapezoid-integrated PC3 minus VCaP decoded log-fold change). No gene selection. No dimensionality reduction.
- Standardisation (the frozen `normalize`): for each block, centre on the training-fold mean and divide by one scalar, the training-fold root-mean-square row norm. No per-gene variance scaling, because that would weight low-signal genes equally with informative ones; this is my reading of "standardised" and is stated so it can be challenged before fitting.
- Hyperparameters: none are tuned. `alpha = 1` is fixed as in the frozen code.
- Arms: chemistry only (chemistry block), chemistry plus CellGemma (both blocks, each normalised separately and concatenated), and the line baseline.

**Secondary predictor: L2-regularised logistic regression.** Target is the sign of the AUC difference. Same blocks, same standardisation, same frozen outer folds. The inverse regularisation strength C is chosen by nested cross-validation inside each outer training fold only: inner 5-fold `GroupKFold` on Murcko scaffold groups, grid C in {0.001, 0.01, 0.1, 1, 10, 100}, selected by inner accuracy, ties going to the smaller C, then refit on the whole outer training fold. Outer held-out folds are never used to choose C. Reported for all three arms with the same paired intervals.

**Missing predictions.** A compound whose CellGemma output is missing for any line or concentration is not imputed. The three arms are compared on the compounds that are complete, and the number excluded is reported with their identities. A generation that yields no parsable gene tokens is kept as produced (the decoder then returns the mean-shift baseline with no residual) and counted.

**Inference settings.** One generation per (compound, line, concentration), `do_sample=True`, temperature 0.7, `max_new_tokens=8192` (the model card's evaluation setup), bf16. The random seed is the first 8 bytes of the SHA-256 of `"{inchi_key}|{cell_line}|{dose_uM:.12g}"` read as an integer, so a rerun on the same device type reproduces the sample. Device type, precision, seed, model revision and control profile IDs are saved with every prediction.

**Uncertainty.** Percentile bootstrap, 10,000 resamples, seed 20261202, resampling drugs with replacement and keeping each drug's arm results paired; the scaffold-resampled interval uses the same settings over scaffold groups.

**Nothing else is fitted or reported as a result** beyond the arms, secondary outputs and negative controls named in Section 2 and this section.

---

## 4. Pilot

Purpose: verify the pipeline on one compound before any panel run. A pilot result is a result, whatever its size.

1. **Compound and concentration are chosen on data availability only, before looking at its GDSC outcome.** Among panel compounds that have LINCS Phase I 24 h signatures in both PC3 and VCAP at a common LINCS concentration, in projects that also hold 24 h DMSO controls for both lines, take the compound with the most matched treated profiles (ties: lowest InChIKey). The concentration is the LINCS concentration, since the pilot compares against measured LINCS responses.
2. **Run:** native LINCS controls from a shared project, the released `l1000` decoder and its mean-shift baseline. Save the decoded expression changes for both lines.
3. **Report:** compound, concentration, control profile IDs, model revision, output file.
4. **Verify:** gene order against the decoder dictionary; expression scale of the controls against the decoder's own control sample (`controls_sample.json`, `l1000` entry); fold-change direction (predicted LFC is predicted expression minus control expression); all outputs finite.
5. **Compare** predicted changes with the measured LINCS responses for the same compound and concentration in both lines. Metric, fixed now: Pearson correlation between predicted and measured change over the shared gene space, per line, and the fraction of the 100 genes with the largest measured changes whose predicted sign agrees. A weak correlation on one drug is a result. The measured change is defined here, before any model output exists: the mean of the treated Level 3 instances minus the same control baseline vector used as the model input, in the decoder's gene order. Data source for the pilot: LINCS 2020 beta Level 3 range reads (`scripts/pilot_inputs.py`); instance IDs come from the Phase I `sig_info` signatures.
**Pilot result (2026-12-02, fludarabine 10 uM, LINCS CPC020, CPU bf16, one sample per line).** Verification passed: gene order equals the decoder dictionary, LFC equals predicted expression minus control, all values finite, control scale 7.55 and 7.49 against the decoder's training mean of 7.73 (batch-norm statistics; the `controls_sample.json` `l1000` entry could not be located). Against measured LINCS change over 11,923 genes: Pearson 0.269 (PC3) and 0.055 (VCaP); top-100 measured genes with matching predicted sign 63/100 and 52/100. The mean-shift-only vector gave 0.313 and 0.057, and 67/100 and 51/100. No implementation error was found and nothing was tuned. Details: `results/pilot/pilot_report.md`, `docs/NIGHT_LOG.md` entry 10. The pilot is reported in the manuscript as an observation (`docs/manuscript/pilot_observation.md`).

**Recorded deviation (user decision 2026-12-02).** Verification item 2 (control scale against `controls_sample.json`, `l1000` entry) was done with the decoder's batch-normalisation statistics instead, because the entry could not be located within the 50 MB download limit. The user accepted the substitute.

6. Demonstrable implementation errors are fixed. The pipeline is not tuned until one drug looks good.

## 5. Panel run and scoring

1. Time one inference on CPU with 32 GB RAM before provisioning a GPU. Project wall-clock for the full grid (2,360 inferences) and for a single-concentration reduction (308 inferences).
2. Run the frozen panel with a checkpoint after every compound. All inferences use one device type and one precision (bf16); CPU and GPU outputs are not mixed within a panel run.
3. Score the three arms on identical held-out drugs with the frozen `study/frozen/compare.py` logic and report the paired differences with intervals (Section 2.5).
4. Independent reproduction and measured-expression comparisons proceed separately and are not part of the primary result.

**Timing recorded 2026-12-02.** One CPU inference took 337 to 410 s (prefill about 116 s, decoding 0.25 s per token). The full grid of 2,360 inferences would take about 245 hours on this CPU and the 308-inference reduction about 32 hours (`results/panel/timing.json`). The panel run therefore needs a GPU (`docs/GPU_RUNBOOK.md`).

**Decision recorded 2026-12-02 (user).** One rented 24 GB bf16-capable GPU is authorised, expected cost under 20 USD including storage. The full frozen grid of 2,360 inferences is run to completion and scoring; the 308-inference reduction is not adopted. The run is not stopped early on how the mean-shift comparison looks. Stops are for technical failure, a result that cannot be diagnosed, or anything that would modify the frozen analysis.

**Compute constraint recorded 2026-12-02.** The full grid is 2,360 inferences. A reduction to one concentration per compound and line would be 308 and would change the feature definition from the frozen trapezoid to a single-concentration difference. That reduction is not adopted; it needs a decision before any inference is run, and if taken it must be pre-specified in Section 3 first.

---

## 6. What was ruled out, with evidence

- **Disease-progression axis across cell lines.** Single-cell drug-perturbation data with matched controls exist for LNCaP and VCaP (enzalutamide; GSE215943, GSE168668, GSE168733) and PC3 (GSE306429, which contains no AR-targeting drug), and none were found for NCI-H660, LASCPC-01 or 22Rv1 (`docs/FLAGS.md` F4; `results/gate0d/`; one time-boxed search, not exhaustive). There is no graded low-AR single-cell drug series to build an axis on.
- **Per-cell AR gradient within GSE215943 (former Analysis B).** Infeasible. CellGemma predicts one vector per baseline cell, and stratifying treated cells by post-treatment AR conditions on the outcome. GSE215943 also has one library per condition (one DMSO, and one sample each at 4, 7 and 14 days), so the sample-level random effect and any per-day estimate rest on single libraries.
- **E2F proliferation signature as the primary endpoint.** Measured validation scored 3/10 at matched dose and 10/26 against fitted AUC; the published Szalai et al. score reached 9/16 and 14/28 (`study/frozen/README.md`, `measured_e2f_*.csv`, `measured_published_score.csv`). Each still has to be re-reported against the line baseline on identical drugs. In addition, no study was found linking a change in a Hallmark E2F or proliferation signature to GDSC AUC (`docs/FLAGS.md` F7), and there is counter-evidence of transcriptional change without growth effect.
- **The 67-versus-18 LINCS compound split in GSE306429 PC3 (former Analysis A).** Only 14 conditions in the 18-compound group carry a replicate noise floor (61 conditions in the 67-compound group), too few to test (`docs/FLAGS.md` F6).
- **Any drug-discovery or treatment claim.** Outside what an expression-prediction model can support.

## 7. Deferred extensions (not current scope; both await the primary result)

- **More lines.** Six-line GDSC coverage exists. Adding DU145 and 22Rv1 costs one drug (317 / 269 / 493 versus 318 / 269 / 494 drugs in GDSC1 / GDSC2 / either, with LNCaP, VCaP and PC3). NCI-H660 is in GDSC2 only (179 drugs; 164 shared with the other five). Source `results/gate0f/`.
- **DepMap as a uniform-protocol baseline-input source** for lines absent from LINCS (DU145, 22Rv1, NCI-H660, and LNCaP in Phase I) and from GSE211721. GSE211721 holds untreated bulk RNA-seq (RSEM TPM) for LNCaP, VCaP, DU145, PC3 and DuCaP, two replicates each, but no 22Rv1 or NCI-H660; it is length-normalised TPM, not counts.

---

## 8. Contamination statement

- **LINCS L1000 is in CellGemma's fine-tuning data.** LINCS inputs, and any comparison against measured LINCS expression, therefore sit on potentially seen data and cannot be evidence of generalisation.
- **GDSC viability is external,** from a different assay, and is not in the CellGemma corpora listed on the model card.
- **Whether PC3 or VCaP fell in CellGemma's held-out L1000 split is unresolved** (`docs/FLAGS.md` F2). The model card reports an "Unseen Cell Line" L1000 split but does not say which lines. Which LINCS release was used is also not stated.
- **scBaseCount pre-training exposure is unresolved.** The card says pre-training used non-perturbation data; how treated samples were excluded is not stated.
- **The `l1000` decoder constrains all work to its 11,923-gene space.** It is the inferred-gene space, not landmark-only. The card says decoders do not transfer across assays with different normalisation or technology, with bulk L1000 versus single-cell as its own example; the inputs here are bulk L1000, so the assay matches. Whether Level 3 normalisation matches the decoder's training scale is checked in the pilot (Section 4).
- The Tahoe-100M, EmeraldBay and SciPlex 3 corpora contain no prostate line; TISCH2 may contain 208,469 untreated prostate tumour cells (`docs/FLAGS.md` F3, F6; Section 10).

## 9. Limitations

- **Fold column versus scikit-learn.** Re-deriving the folds with `GroupKFold(n_splits=5)` on the Murcko scaffold groups, as the frozen `compare.py` does, gives a different partition under the pinned scikit-learn 1.9.1 than the frozen `fold` column (99 instead of 100 chemistry-only credits). The stored fold column is the design and is used throughout; `compare.py` is untouched. Anyone running `compare.py` as shipped will get slightly different folds (`docs/NIGHT_LOG.md` entry 12).
- **Control instances.** 27 of 2,381 Phase I DMSO control instances (ERG014 VCaP 14 of 54, ERG015 PC3 13 of 46) are absent from the LINCS 2020 beta file and were not imputed.
- **Two lines only.** PC3 and VCaP.
- **Supervised, not zero-shot** (Section 1).
- **No androgen-receptor drugs in GDSC for these lines.** Enzalutamide, abiraterone and cabazitaxel are absent. Bicalutamide is in GDSC1 only (two entries, 1.024 and 10 µM) with essentially no response (AUC 0.88 to 0.98). AZD3514 (target AR) is in GDSC1 only. The AR biology that motivates the pair is therefore barely probed by the drugs available.
- **GDSC gives fitted curves only,** no per-concentration viability.
- **N = 154 across five folds** bounds the detectable effect (Section 2.7).
- **Label noise.** 36 of 154 drugs have |AUC difference| below 0.01.
- **Concentration range.** GDSC library concentrations run from 1e-5 to 2000 µM; 141 of 1,180 are below 0.01 µM and 21 are above 20 µM. The range of concentrations LINCS used for these lines has not yet been tabulated (to do before the panel run); predictions outside the range seen in training are extrapolation.
- **Sampling noise.** CellGemma's recommended generation is stochastic (temperature 0.7); one sample per prompt is used.
- **Panel selection.** The 154 compounds are the GDSC2 compounds with full dose-grid agreement and structures, not a random sample of drugs.
- **Baseline exposure.** The control inputs come from LINCS (Section 8).
- **No neuroendocrine claim,** and scBaseCount pre-training exposure is unresolved.
- **Cell lines are not patients.** Transcriptional response and viability in a line are not clinical efficacy.

---

## 10. Audit record (Gates 0 to 0f, 2026-12-02)

Evidence is in `data/provenance/` and `results/`; the narrative is in `docs/FLAGS.md`.

**What CellGemma was trained on** (model card, archived): fine-tuning on Tahoe-100M, SciPlex 3, EmeraldBay, LINCS L1000, Norman CRISPRa, Nadig and Replogle, Virtual Cell Challenge, Parse 10M PBMC, Dong PBMC and TISCH2; pre-training on CZ CELLxGENE, Human Cell Atlas, scBaseCount and WikiCrow.

- **Gate 0, Tahoe-100M:** all 1,000 cell-line rows checked; no prostate line, no prostate organ row.
- **Gate 0b, LINCS:** PC3 23,123 (Phase I) and 12,031 (Phase II) compound signatures; VCAP 34,753 (Phase I); LNCAP 707 (Phase II). Unique compounds: PC3 12,099; VCAP 15,852; LNCAP 59; 19,622 in any prostate line. DU145, 22Rv1, C4-2, NCI-H660, LAPC4 and MDA-PCa-2b are not in LINCS. The `l1000` decoder has 11,923 genes (946 of 978 landmark, 9,690 of 10,174 best-inferred, matched by symbol).
- **Gate 0c, TISCH2:** 6 PRAD cohorts, 53 patients, 208,469 cells, all untreated in the catalogue (GSE176031, GSE137829, GSE141445, GSE143791, GSE150692, GSE172301). Of 190 datasets, 40 carry a treatment label and none is prostate. Which cohorts CellGemma used is not stated.
- **Gate 0e, PC3 candidates:** GSE306429 (10x with hashtags, 104 compounds at 24 h, 10 lines): PC3 has 149,381 cells, 85 non-DMSO compounds, 96 compound-by-dose conditions, 16,383 DMSO cells with DMSO on every plate; none of abiraterone, enzalutamide, docetaxel, cabazitaxel or olaparib is present; 67 of 85 PC3 compounds have LINCS PC3 signatures (name match, lower bound). GSE270568 (Smart-seq2, PC3 393 cells, 72 h drug then recovery) is not used. EmeraldBay has 52 lines and none is prostate.
- **Gate 0f, GDSC (release 27Oct23, Cell Model Passports, checksums in `data/provenance/gdsc_cmp/MANIFEST.json`):** LNCaP, VCaP and PC3 together have 318 (GDSC1) and 269 (GDSC2) usable drugs, 494 distinct names, 93 in both. A fixed "generally most sensitive line" ordering (LNCaP) picks the truly more sensitive of the three lines for 64% of GDSC2 drugs (chance 33%). 29 of the 85 GSE306429 PC3 compounds appear among the GDSC three-line drugs by name.

## 11. Methods provenance

- **Baseline philosophy.** Simple, strong baselines are mandatory (Ahlmann-Eltze, Huber and Anders, Nature Methods 2025;22:1657-61, doi:10.1038/s41592-025-02772-6; Mao et al., VCBench, arXiv:2604.27646, v2 states nine models). The line baseline and the chemistry-only arm are this study's simple baselines.
- **Pilot comparison metrics** are those fixed in Section 4. cell-eval 0.8.2 (`env/`) remains pinned for any later measured-expression work; it is not part of the primary result.
- **Precision.** One model, one precision (bf16), one device type per panel run.
- **Environment.** Exact pins in `env/requirements.txt`; RDKit 2026.9.3 was added on 2026-12-02 (`env/requirements.txt` and the lock). The CellGemma inference environment is separate: `env/requirements.cellgemma-venv.txt`.

## 12. What this project is not

It does not identify a drug, propose a therapy, or make any claim about treating prostate cancer in any individual. It evaluates whether a prediction tool adds information about differential sensitivity between two cell lines. Any language suggesting otherwise must be removed before submission. Claims beyond the data belong in the Discussion, labelled as implication, not finding.

## 13. Target journal and compute

- **Journal:** Royal Society Open Science, which judges soundness and not impact. Registered Report route preferred; fallback a standard submission with an OSF preregistration. Fee waiver via the McMaster OCUL agreement (corresponding author must use an @mcmaster.ca address; confirm with the university's scholarly communications office for a 2027 acceptance). Fallback journal: Biology Open. Data, code and materials open under CC0 or CC-BY. Open peer review.
- **Compute:** CellGemma at bf16 needs about 15.5 GB of weights (three safetensors shards, 4.95 + 6.07 + 4.44 GB). The local RTX 3070 (8 GB) cannot hold it; this machine has 31.9 GB RAM. Weights are not downloaded without authorisation (CLAUDE.md rule 3). On 2026-12-02 they were downloaded to this machine (31.9 GB RAM, CPU, outside the repo) to run inference on CPU, as the user's overnight instruction asked; this reading is flagged for review in `docs/NIGHT_LOG.md` entry 4. A rented GPU is authorised (one 24 GB bf16-capable GPU, under 20 USD including storage; 2026-12-02), and the panel runs on it as one device type. The weights download to this machine was confirmed as within intent by the user. Licence: Apache 2.0.

## 14. Key references

- Ahlmann-Eltze C, Huber W, Anders S. Nature Methods 2025;22(8):1657-1661. doi:10.1038/s41592-025-02772-6
- Mao X et al. VCBench. arXiv:2604.27646 (v2 23 Nov 2026)
- Scher HI et al. N Engl J Med 2012;367:1187-97. PMID 22894553
- Watson PA, Arora VK, Sawyers CL. Nat Rev Cancer 2015;15:701-11. doi:10.1038/nrc4016
- Bluemn EG et al. Cancer Cell 2017;32:474-89. doi:10.1016/j.ccell.2017.09.003
- Iorio F et al. Cell 2016 (GDSC). doi:10.1016/j.cell.2016.06.017
- Szalai B et al. Nucleic Acids Res 2019 (published viability scorer). doi:10.1093/nar/gkz805
- CellGemma model card, gemma.ai/models/cellgemma/model-card; Hugging Face `google/cellgemma-e4b` (archived in `data/provenance/`)

## 15. Result (2026-12-02 to 2026-12-03)

Panel run: 154 compounds, 2,360 inferences, one RTX 4090, bf16, batches of 28, 49,424 s (`docs/NIGHT_LOG.md` entries 15 to 17; configuration in `results/panel/RUN_CONFIG.json`). All generations parsed; 90 reached the 8,192-token cap and were kept. Scored once with the frozen code (`results/scoring/scores.json`), nothing changed after the numbers appeared.

| Arm (ridge, primary) | Correct of 154 | Accuracy |
|---|---|---|
| Line baseline | 105 | 68.2% |
| Chemistry only | 100 | 64.9% |
| Chemistry plus CellGemma | 97 | 63.0% |

Chemistry plus CellGemma minus chemistry only: -3 drugs (-1.9 percentage points), 95% interval from resampling drugs -6.5 to +2.6 (scaffold resampling the same). Against the line baseline: -8 drugs (-5.2 points), -10.4 to 0.0. The logistic secondary predictor gave 105, 105 and 100. Negative control (a), a constant mean-shift feature, reproduced chemistry only (100); negative control (b), CellGemma rows permuted across drugs, gave the same 97 as the real feature. The paired accuracy difference detectable at 80% power was about 6.6 points. CellGemma's predicted expression difference between PC3 and VCaP did not improve identification of the more sensitive line in this supervised setting. The mean-shift correlation diagnostic and the other secondary outputs are in `docs/NIGHT_LOG.md` entry 17. Not run: leave-one-project-out stability of the control baseline (needs one full panel run per left-out baseline).

## 16. Added control arm and pipeline checks (specified 2026-12-03, after the primary result)

**Status and honesty note.** No positive control is written anywhere in Sections 1 to 15 or in `docs/FLAGS.md`; the closest text is Section 5 item 4 ("measured-expression comparisons proceed separately"). This section was added at the user's request on 2026-12-03, after the primary result (Section 15) was known. It is therefore a post hoc control arm, reported as such. It does not modify the frozen panel, folds, scoring rules or the primary result, and none of it feeds back into them. Everything below was fixed before any measured profile was fetched.

### 16.1 Positive control: measured LINCS differences in place of predicted ones

Question: with the identical classifier, folds and scoring, does the measured expression difference between PC3 and VCaP identify the more sensitive line better than chemistry alone? This is a ceiling check on whether an expression-difference feature can carry the signal at this sample size, whatever CellGemma predicts.

- **Compounds (availability only; AUC never used to choose):** panel compounds whose InChIKey matches a Phase I `pert_info` entry (52 of 154; no name matching), with 24 h `trt_cp` Level 3 instances in PC3 and VCAP in the 19 shared Phase I projects of `study/frozen/lincs_controls.csv`, at a dose present in both lines. Metadata counts before any fetch: 39 compounds, one common dose each (10 uM for 32), 258 PC3 and 237 VCAP instances.
- **Measured change:** for each compound, line and common dose, the mean of the treated Level 3 instances (LINCS 2020 beta, `level3_beta_trt_cp_n1805898x12328.gctx`, range reads of only the rows needed) minus the same control baseline vector that was the model input (`results/baseline/control_baseline.npz`), in the decoder gene order of the 11,923 genes (same alignment code as the pilot). This is the definition fixed in Section 4.
- **Feature:** PC3 minus VCaP measured change, combined over the common doses by the frozen rule (trapezoid over log dose divided by the log range). With one common dose this reduces to the difference at that dose, on the same scale.
- **Classifier and scoring:** the code of `scripts/score.py` (`evaluate`, ridge primary, logistic secondary, drug-level and scaffold-level paired bootstrap, 10,000 resamples, seed 20261202) with the stored fold of each compound. Training and testing use only the 39 compounds, for every arm, so all arms are on identical footing. Arms: line baseline; chemistry only; chemistry plus measured (the control arm); chemistry plus CellGemma's predicted feature (existing outputs, same 39 compounds); chemistry plus the measured rows permuted across the 39 drugs. The full-panel numbers (Section 15) are repeated as reference.
- **Reading it:** n = 39 gives a very wide interval (the detectable difference is of the order of 15 points or more), so the arm cannot show a small gain. A result at or below chemistry only means expression differences do not help in this design at this size; it says nothing by itself about CellGemma. LINCS is part of CellGemma's fine-tuning data (Section 8), so predicted and measured values are not independent of that corpus.

### 16.2 Pipeline verification on the existing outputs (no model run)

1. **Identity and order:** every checkpoint's InChIKey equals its file name and the panel row; stored doses equal the frozen grid; each record's seed equals `seed_for(inchi_key, line, dose)`; records cover every (dose, line) once.
2. **Re-decode:** the stored generated text of every record (2,360) is parsed and decoded again with that record's own line baseline and must reproduce the stored vector at `lfc[dose index, line index]` (line index 0 = PC-3, 1 = VCaP); the same text decoded with the other line's baseline must not.
3. **Assembled file:** `decoded_lfc.csv` rows equal the checkpoint vectors for the same (InChIKey, line, dose).
4. **Feature and sign:** an independent recomputation of PC3 minus VCaP (trapezoid over log dose divided by the range) from the checkpoints equals the frozen `read_features` output; the target convention (`auc_PC-3 - auc_VCaP`, negative means PC3 more sensitive) matches the panel counts (49 PC3, 105 VCaP); and a synthetic check through the scoring chain (a feature built from the true sign gives accuracy near 1, the same feature negated gives accuracy near 0) shows no sign inversion in ridge, credit or folds.
5. **Line attribution from outputs:** a generated gene list should overlap more with the top-1000 expressed genes of the line it was prompted for than with the other line's top-1000, because the prompt's Source section lists those genes. Reported over all 2,360 records. (Dose and compound attribution cannot be read from the text; they rest on items 1 and 2 and on the code, where one tuple carries compound, dose, line and seed through prompt, seed and storage.)

### 16.3 Stress-response spot check

Fixed before looking at any gene-level output. For each record the statistic is the mean predicted log-fold change over a gene set, expressed as a z-score against 2,000 random same-size gene sets drawn from the same vector; per compound it is averaged over concentrations and both lines. Gene sets (those present in the 11,923): DNA damage and p53 targets (CDKN1A, GADD45A, MDM2, BAX, BBC3, DDB2, XPC, FAS, TNFRSF10B, SESN1, PPM1D); heat shock and proteotoxic (HSPA1A, HSPA1B, HSPA6, HSPB1, DNAJB1, HSP90AA1, HMOX1, BAG3); unfolded protein response and integrated stress (DDIT3, ATF3, ATF4, HSPA5, HERPUD1, TRIB3, XBP1); immediate early (FOS, JUN, EGR1). Expected-direction compounds, chosen by mechanism before looking: DNA damage set up for SN-38, Topotecan, Teniposide, Mitoxantrone, Dactinomycin, Bleomycin (50 uM), Gemcitabine, Cytarabine, Oxaliplatin, Temozolomide, Nutlin-3a (-); heat shock set up for Tanespimycin and Bortezomib; UPR set up for Bortezomib. Reference compounds with no expected stress response: Erlotinib, Vismodegib, Zoledronate, alpha-lipoic acid, N-acetyl cysteine, glutathione, Lenalidomide. Reported: sign and z of every cell of this table; the rank comparison of the expected-direction group against the reference group; and, for compounds that have measured data (16.1), the same statistic on the measured change. Both lines are TP53 deficient, so p53-target responses are not expected in the measured data for p53-dependent drugs; this is stated in advance. "Plausible" is a judgement, so numbers are reported and no pass mark is set.

### 16.4 Results (2026-12-03; code `scripts/positive_control_*.py`, `scripts/verify_pipeline_*.py`, `scripts/stress_spotcheck.py`; outputs in `results/positive_control/` and `results/verification/`)

**Positive control (39 compounds, ridge, stored folds; 258 PC3 and 237 VCaP instances, 20 of 495 listed instances absent from the beta file and not imputed; 76.3 MB of range reads).** Correct of 39: line baseline 24 (61.5%), chemistry only 14 (35.9%), chemistry plus measured 16 (41.0%), chemistry plus CellGemma predicted 22 (56.4%), chemistry plus the measured rows permuted 18 (46.2%). Chemistry plus measured minus chemistry only: +2 drugs, drug-resampled 95% interval -7.7 to +17.9 points; minus line baseline: -8 drugs, -41.0 to 0.0. The permuted-measured arm scored higher than the real measured arm. Logistic: 24, 23, 24, 23 and 24. The control therefore did not show that a measured PC3 minus VCaP expression difference improves on chemistry only in this design at this size, and it did not beat the line baseline. With n = 39 the intervals are about 25 to 35 points wide, so the control cannot detect a modest gain; it also means the design has not been shown able to detect an expression-derived gain, whatever its source. On these 39, chemistry plus predicted CellGemma minus chemistry only was +8 drugs (interval +5.1 to +35.9) but minus line baseline -2; this is a post hoc subset, the full-panel result in Section 15 is unchanged and primary, and the subset difference is not interpreted as evidence for CellGemma.

**Pipeline verification (all pass).** Identity, grid and seed checks passed for all 154 compounds and 2,360 records. Re-decoding every stored generation with its own line's baseline reproduced the stored vector to a maximum absolute difference of 3.8e-6; the other line's baseline never did (smallest difference 0.58). The assembled `decoded_lfc.csv` equals the checkpoints (max relative difference 5e-9). An independent hand-written trapezoid equals the frozen `read_features` output (max difference 8e-9); swapping the lines negates it exactly. Target convention and counts match (49 PC3, 105 VCaP). A signal planted from the true outcome sign was recovered through the real folds at 99.4% and the same rows shuffled gave the baseline 68.2%. Generated gene lists overlap the prompted line's top-1000 expressed genes more than the other line's in 1,960 of 2,360 records (20.6% against 17.6%; 380 the other way). The classifier is invariant to a global feature sign, so a sign convention could not have changed an accuracy; the checks target row and line misassignment, and found none. Compound and dose attribution cannot be read from the text; they rest on the seed and re-decode checks and on the code carrying one tuple through prompt, seed and storage.

**Stress-response spot check (z of the mean predicted change of a gene set against random same-size sets; sets and compounds fixed beforehand).** Mixed. Proteotoxic and UPR genes: Bortezomib heat shock z 4.5 and UPR z 4.4 (PC3 and VCaP both positive), against a reference-group median of -1.6 and -0.6; Tanespimycin heat shock z 0.2 (PC3 -1.7, VCaP +2.3; measured 0.5). DNA damage and p53 targets: not reproduced. Of 11 expected compounds only Topotecan was positive (z 1.4); the expected group median was -1.16 against -1.09 for the reference group (Mann-Whitney p = 0.64). For the four DNA-damaging drugs with measured data, the measured z was positive (Cytarabine 4.2, Gemcitabine 3.2, Temozolomide 1.2, Dactinomycin 0.2) while the predicted z was negative or near zero (-1.1, -0.3, -1.7, -1.6). Reference compounds sit below zero on every set, which reflects the shared mean-shift vector, so only differences from the reference group are meaningful.

## 17. Sampling-variance check (specified 2026-12-03, after the primary result; post hoc, new analysis)

**Status and honesty note.** The primary run used one sample per line and concentration (Section 9, "Sampling noise"). This check asks whether the null primary result could be an artifact of that, or whether the model has little line-specific signal to find. It was requested on 2026-12-03 after Sections 15 and 16 were known, so it is post hoc. It touches nothing frozen: the panel, folds, scoring rules, the primary result and every existing output are unchanged, and it writes only to `results/variance_check/`. It does not rescore the classifier. Everything below was fixed before any sample of this check was generated.

### 17.1 Design

- **Scope:** 10 compounds, one dose (10 uM), 5 independent samples per line (PC-3, VCaP), so 100 generations. Nothing else is run.
- **Compounds (data availability only; AUC never read):** panel compounds whose frozen common library grid contains 10 uM and that have measured LINCS Phase I 24 h instances in both PC3 and VCAP at 10 uM (`results/positive_control/measured_features.json`), ranked by the number of matched instances, ties by lowest InChIKey. 14 compounds qualify; the first 10 are used (`scripts/variance_check_select.py`, `results/variance_check/selection.json`): PD173074, Ruxolitinib, KU-55933, ZM447439, Motesanib, Entinostat, PCI-34051, NU7441, SB216763, Navitoclax. 10 uM is on each compound's frozen grid, so the prompts equal the panel prompts at that dose. The selector saw no panel output; the author had seen the panel results generally but not used them.
- **Configuration:** that of `results/panel/RUN_CONFIG.json`: bf16, CUDA, torch 2.15.0+cu132, temperature 0.7, top-k 64, top-p 0.95, max_new_tokens 8192, batched per-row seeded sampler, batch 28, prefill chunk 1024, same prompts, control baseline and `l1000` decoder. Any difference (for example a different GPU model) is recorded in `results/variance_check/RUN_CONFIG.json` and reported. Only the seeds differ: seed for replicate k (1 to 5) is the first 8 bytes of SHA-256 of `"{inchi_key}|{cell_line}|{dose_uM:.12g}|variance_rep{k}"`, distinct from every panel seed (asserted). The schedule is 100 items in compound order, cut into batches of 28 (the last batch holds 16). The original panel sample at 10 uM is not used.
- **Definitions** (`scripts/variance_check_analyse.py`; G = 11,923 genes). v[r, L] is the decoded log-fold change of sample r in line L. shift_L is the decoder's mean-shift log-fold change for the line (baseline minus control, no gene residual) and M = shift_PC3 - shift_VCaP, the mean-shift difference used in Section 2.6. d_r = v[r, PC-3] - v[r, VCaP]; e_r = d_r - M, the line-specific component (the difference of the parts produced by the generated gene lists). D_n and E_n are averages of d and e over a subset of n sample indices (n = 1: the 5 single samples; n = 3: all 10 subsets; n = 5: the one full average). Pairing sample r of one line with sample r of the other is arbitrary; averages do not depend on it.

### 17.2 Pre-specified outputs (per compound, then median and range over the 10; no pass mark)

1. **Within-line variance:** per gene, the sample variance (ddof 1) across the 5 samples, in each line; reported as the gene-mean variance and its root, next to the across-gene variance of a single sample's vector. Also the mean pairwise Jaccard overlap of the named gene sets across replicates within a line, and between the two lines.
2. **Difference vector at n = 1, 3, 5:** the expected noise energy of D_n, (sum over genes of the PC-3 and VCaP within-line variances) / n, with its per-gene root; and the observed squared norm of D_n and of E_n, averaged over subsets.
3. **Correlation with M:** Pearson and Spearman across genes between D_n and M, averaged over the subsets of each size; the change with n; and, as the comparison, the Pearson value expected if E were pure sampling noise (norm of the centred M divided by the root of itself plus the noise energy, using the measured noise).
4. **Stable or noise:** (a) the unbiased estimate of the squared norm of the stable line-specific component, S = ||E_5||^2 - noise energy of D_5, its fraction of ||E_5||^2, and ||E_5||^2 over the noise energy of D_5; (b) split-half correlations between disjoint subsets (1 against 1, all 10 pairs; 2 against 3, all 10 splits), for D and for E; (c) an exact permutation test of the line label: the 10 residual vectors (v minus shift_L) are pooled and the 5 / 5 assignments (252) are enumerated, statistic the squared norm of the difference of group means, per-compound p, the count below 0.05 and Fisher's combined p across the 10 compounds; (d) reliability of E at n = 1, 3, 5 as S / (S + noise energy at n), floored at zero. All five use the same 5 samples, so the n = 5 values have no separate noise estimate beyond the formula.

How it will be read, fixed now: if S is near zero (negative estimates are reported as they are), ||E_5||^2 is near the noise energy, the permutation p-values are spread over (0, 1) and the split-half correlations of E are near zero, the line-specific component stays at noise level at 5 samples per line, and averaging does not rescue a signal that is not there. If S is a large fraction of ||E_5||^2, the permutation p-values are small and the split-half correlations of E are clearly positive, the sampled difference carries a stable line-specific component that a single sample dilutes, and the single-sample primary feature is a noisy version of it. Mixed results are reported as mixed. Ten compounds at one dose cannot support a statement about the whole panel; it is a check of mechanism, and it does not change or rescore the primary result.

**Scope limits.** Single dose, 10 compounds, one device, 5 samples. It measures sampling noise of the generator at fixed prompts; it does not measure whether any stable component predicts viability.

### 17.3 Results (2026-12-03; code `scripts/variance_check_run.py`, `scripts/variance_check_analyse.py`; outputs in `results/variance_check/`; no frozen item touched, `verify_frozen.py` passes)

**Run record.** 100 generations (10 compounds, 10 uM, 5 samples per line) on one NVIDIA L40 (16 vCPU, 250 GB RAM), 4 batches (28, 28, 28, 16), 1,955 s in total (741, 300, 303 and 607 s; the long batches contain samples that ran to 8,192 and 7,541 tokens). The panel used an NVIDIA GeForce RTX 4090. The L40 is the only recorded difference from `results/panel/RUN_CONFIG.json` (bf16, torch 2.15.0+cu132, temperature 0.7, top-k 64, top-p 0.95, 8,192 new tokens, batch 28, prefill chunk 1024, same prompts, baseline and decoder); it is stored in `results/variance_check/RUN_CONFIG.json`. A first pod that was CPU-starved by other tenants was destroyed by the user before any compound had a checkpoint; nothing from it was kept or mixed in. All 100 outputs were parsable; 2 reached the token cap (both Ruxolitinib) and were kept as generated. All 23 output files were copied to this machine and their SHA-256 match the pod's. Values below are the median over the 10 compounds with the range in brackets; the table in `per_compound.csv` has each compound.

1. **Within-line variance.** Per-gene variance across the 5 samples: PC-3 0.024 [0.016, 0.069], VCaP 0.015 [0.007, 0.135], that is a per-gene root of 0.15 [0.13, 0.26] and 0.12 [0.09, 0.37]. A single sample's vector has across-gene variance 0.172 (PC-3) and 0.154 (VCaP), so the sample-to-sample variance is about 14% and 10% of the across-gene spread. The named gene sets overlap little between replicates (Jaccard 0.38 within PC-3, 0.37 within VCaP) and far less between the two lines (0.06, the same for same-index and different-index pairs, as expected).
2. **The difference vector at n = 1, 3, 5.** Expected noise energy of D_n (sum over genes): 442 [276, 1,819] at n = 1, 147 [92, 606] at n = 3, 88 [55, 364] at n = 5 (per-gene root 0.19, 0.11, 0.09). Observed squared norm of D_n: 1,720 [587, 3,883], 1,031 [256, 2,767], 801 [180, 2,712]. E_n has the same norm as D_n to three figures, because the centred mean-shift difference M has squared norm 0.5, negligible beside them: the sampled difference between lines is almost entirely the line-specific component.
3. **Correlation with M.** Pearson of D_n with M: 0.022 [-0.021, 0.069] at n = 1, 0.028 [-0.027, 0.113] at n = 3, 0.030 [-0.028, 0.132] at n = 5; it rose with averaging in 9 of 10 compounds but by a median of 0.008 only, and it stays below what pure noise in E would give (0.034, 0.059 and 0.076, because noise dilutes the M share more at small n). Spearman fell with averaging: 0.60 [0.43, 0.75], 0.49 [0.28, 0.56], 0.45 [0.25, 0.50]. The fall is reported as observed and no explanation was specified or tested. Averaging does not pull the difference toward the mean-shift difference.
4. **Stable or noise.** Estimated stable energy S = ||E_5||^2 minus the noise energy of D_5: 471 [60, 2,630], a fraction 0.78 [0.34, 0.97] of ||E_5||^2; ||E_5||^2 over the noise energy 4.5 [1.5, 33]. Split-half correlation of E: 0.42 [0.11, 0.86] for 1 against 1 and 0.64 [0.22, 0.94] for 2 against 3 (D gives the same values). Permutation test of the line label (252 assignments; the smallest attainable p is 2/252 = 0.0079, because a split and its complement give the same statistic): 9 of 10 compounds p = 0.0079, ZM447439 p = 0.079; Fisher combined p = 3e-11. Reliability of E: 0.41 [0.09, 0.87] at n = 1, 0.68 [0.24, 0.95] at n = 3, 0.78 [0.34, 0.97] at n = 5.

**Reading, by the rule fixed in 17.2.** For 9 of 10 compounds the line-specific component is a stable, non-noise component of the sampled output: the stable fraction is large, the label permutation rejects, and the split-half correlations are clearly positive. ZM447439 is mixed (stable fraction 0.34, ||E_5||^2 only 1.5 times the noise, p = 0.079), and Navitoclax, Motesanib and Entinostat have 5-sample reliabilities of 0.50, 0.54 and 0.65. A single sample is a noisy view of that component (median reliability 0.41, range 0.09 to 0.87), more so for some compounds than others. So the single-sample primary feature is a noisy version of a component that exists for most of these compounds, and the sampled output does not simply lack line-specific signal. That component is nearly uncorrelated with M at every n (Pearson at most 0.13), consistent with the 154-compound diagnostic of Section 15.

**What this does not show.** It shows reproducibility at fixed prompts of the difference between the two lines' generations, not that the difference is correct (the measured comparison in Section 16.4 and `figS2` found no agreement with measured differences), not that it differs between compounds (a shared line-conditioned pattern would also be stable; the cross-compound similarity of E_5 was not pre-specified and was not computed), and not that it predicts viability. It does not show that averaging would change the primary accuracy; that needs several samples for all 154 compounds and every dose, which was not authorised (the panel cost about 14 GPU hours per pass). The primary result of Section 15 is unchanged, and no sample of this check was fed to the classifier. Ten compounds, one dose, one device, 5 samples, with the GPU model different from the panel run; all numbers are descriptive.


### 17.4 Cross-compound similarity (specified 2026-12-03, after the 17.3 results; post hoc; this text was written before the statistics were computed)

**Question.** Section 17.3 shows that the line-specific component of the sampled difference is reproducible at fixed prompts. It does not show whether that component differs between compounds or is largely one vector shared by all 10, a constant line offset such as the line-conditioned prompt (control profile, top-1000 genes) could produce. This was not in the 17.2 outputs. It uses only the 10 existing checkpoints; no model is run and nothing frozen is touched.

**Definitions** (G = 11,923 genes; `scripts/variance_check_cross_compound.py`). For compound i and replicate r, e[i,r] is the line-specific vector of 17.1 (d minus M). E5_i is its mean over the 5 replicates; noise_i is the sum over genes of the PC-3 and VCaP within-line variances of compound i, so the noise energy of E5_i is noise_i / 5; S_i = ||E5_i||^2 - noise_i / 5 is the stable energy of 17.2 output 4a; rel_i is the 5-sample reliability S_i / (S_i + noise_i / 5), floored at zero. All correlations are Pearson across genes.

**Pre-specified outputs (no pass mark).**
1. *Within against between, single samples.* w_i = mean correlation between e[i,r] and e[i,s] over the 10 replicate pairs of compound i. b_ij = mean correlation between e[i,r] and e[j,s] over the 25 sample pairs of compounds i and j. Reported: median and range of w over the 10 compounds, median and range of b over the 45 compound pairs, and the ratio of the two medians. A ratio near 1 means a sample of one compound resembles a sample of another as much as it resembles another sample of the same compound.
2. *Five-sample means.* c_ij = correlation between E5_i and E5_j for the 45 pairs, next to the value expected if every compound had the same stable vector, approximately sqrt(rel_i x rel_j) (a noise ceiling, approximate because it assumes equal stable vectors up to noise). Reported: median and range of c_ij, of the ceiling, and of c_ij over the ceiling.
3. *Shared against compound-specific energy.* C = mean over compounds of E5_i. The unbiased estimate of the squared norm of the common stable vector is ||C||^2 minus (1 / 100) times the sum over compounds of noise_i / 5. Reported: that estimate, the mean of S_i, and their ratio f (the share of the average stable energy that is common; values outside 0 to 1 are reported as they are), plus for each compound the correlation between E5_i and the mean of the other nine E5_j.
4. *Permutation of compound labels.* T = sum over i of ||E5_i - C||^2. The 50 vectors e[i,r] are reassigned to compounds at random 10,000 times (seed 20261203), keeping 5 per compound; p = (number of T values at least the observed + 1) / 10,001. This is a descriptive test, because compounds differ in noise level, which the permutation does not model.

**How it will be read, fixed now.** If the ratio in 1 is near 1, c_ij is near its ceiling, f is near 1 and the label permutation does not reject, the stable component is largely one shared line offset, and it carries little information about the compound. If the ratio is well below 1, c_ij is well below its ceiling, f is small and the permutation rejects, the component is mainly compound-specific. Intermediate values are reported as a mixture of a shared part and a compound-specific part, with the shared part given by f. The estimators are checked on simulated data with `--selftest` before the real data are read. Ten compounds at one dose bound any statement to this check; it does not test whether either part predicts viability.

**17.4 Results (2026-12-03; `scripts/variance_check_cross_compound.py`; outputs `results/variance_check/cross_compound.json` and `cross_compound_matrices.csv`; self-test passed on simulated shared-only, specific-only and mixed data; no frozen item touched).** Values are medians with the range in brackets.
1. *Single samples.* Within a compound (replicate pairs) w = 0.42 [0.11, 0.86]. Between two different compounds (45 pairs, 25 sample pairs each) b = 0.053 [-0.081, 0.818], and 34 of the 45 pair means are positive. The ratio of the medians is 0.13.
2. *Five-sample means.* c = 0.11 [-0.16, 0.92] against a noise ceiling of 0.71 [0.41, 0.97] if all compounds had the same stable vector; c over the ceiling is 0.14 [-0.28, 0.95]. Seven of 45 pairs have c above 0.5 and 13 are negative.
3. *Shared against specific energy.* The estimated common stable energy is 371 against a mean stable energy of 971, so f = 0.38. Leave-one-out correlation of E_5 with the mean of the other nine: 0.39 [-0.12, 0.85].
4. *Compound-label permutation.* T = 7,437 against a permuted median of 2,514, p = 1.0e-4 (the smallest 10,000 permutations allow; descriptive, because noise levels differ between compounds).

**Reading, by the rule fixed above.** The ratios (0.13, 0.14) are far below 1 and the permutation rejects, so the stable component is mainly compound-specific across the 45 pairs; f = 0.38 puts a sizeable shared part on top, so by the rule this is a mixture, with the shared part about 38% of the average stable energy. The shared part is not spread evenly. Reading the matrices (an observation made after the pre-specified outputs, not itself pre-specified): KU-55933, PCI-34051 and SB216763 have five-sample correlations of 0.88 to 0.92 with each other (their ceilings are 0.96 to 0.97, so they reach 91 to 95% of it), Ruxolitinib correlates at 0.60 to 0.61 and Entinostat at 0.47 to 0.50 with them, and these five compounds hold 89% of the summed stable energy (8,680 of 9,709). The other five share little with that group: PD173074 and NU7441 correlate at 0.60 with each other (Motesanib 0.31 to 0.33 with both), and ZM447439 and Navitoclax resemble no other compound (largest 0.10 and 0.22). Target annotations for the five compounds were not checked, so whether they are mechanistically unrelated is not established here; a shared pattern across five different compounds is, however, not specific to any one of them. Why they share it was not tested (for example the line-conditioned prompt, or properties of the generated list such as its length). Consequences: a constant line offset is not the whole story, since most pairs are dissimilar, and the line-specific component is not uniformly drug-specific either. It remains a check on 10 compounds at one dose; it does not show that any part predicts viability.
