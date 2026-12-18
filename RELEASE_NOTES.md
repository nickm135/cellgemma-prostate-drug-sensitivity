# Release notes: what this public snapshot omits or changes relative to the private working repository

The study was run in a private working repository with its full history. This snapshot was built from an explicit allowlist into
a new repository with a single root commit. Nothing was changed in any result. Omitted or changed material, by category:

**Omitted: GDSC-derived data (Sanger CC BY-NC-ND 4.0).** The downloaded workbook; the fitted AUC columns of `study/frozen/primary_panel.csv`;
`study/frozen/baseline_predictions.csv` and the five other GDSC-bearing frozen audit tables (`gdsc1_coverage.csv`, `gdsc2_coverage.csv`,
`measured_e2f_auc_exploratory.csv`, `measured_e2f_exact_dose.csv`, `measured_published_score.csv`); `results/gate0f/gdsc1_prostate_rows.csv`,
`gdsc2_prostate_rows.csv` and `gdsc_named_drugs.csv`; every per-drug table that carries continuous AUC differences or from which outcome
signs can be read (`results/scoring/per_drug_*.csv`, `results/positive_control/per_drug_*.csv`, `results/manuscript/s1_per_drug_credits.csv`);
and Fig. S1. `study/released/` holds the panel and folds without those values; `scripts/restore_gdsc.py` rebuilds them locally.

**Changed: aggregate outputs.** `results/scoring/scores.json` and `results/positive_control/scores.json` omit the two GDSC-derived cut points
(`abs_auc_difference_third_cuts`); `scripts/score.py` now writes to `results/scoring_check/` by default.

**Omitted: third-party content.** Archived web pages, GEO sample tables (which carry personal contact details), TISCH2 and Tahoe metadata, the archived model card
and decoder weights, LINCS signature tables and per-project baseline files. `data/provenance/` keeps manifests only (URLs, dates, SHA-256), except the two small CellGemma L1000 decoder files (`config.json`, `mean_delta_global.json`; Apache 2.0, Google) that scoring reads.
`results/gate0c/tisch2_all_datasets.csv` and `results/pilot/pilot_inputs.npz` are omitted.

**Omitted: working files.** Manuscript drafts in `docs/manuscript/` (the manuscript is distributed separately), `scripts/make_release_skeleton.py`
(needs the restricted files), the assembled `decoded_lfc.csv`, and the private repository's Git history.

**Redacted.** Local user-directory paths (model folder is now `CELLGEMMA_MODEL_DIR`), a third-party scholarly-communications mailbox in `PROJECT.md`,
and the author's address in `PROJECT.md` (it is in the manuscript).

**Retained, flagged.** The library concentrations used in each prompt (`common_uM`, `common_library_uM`, `n_shared_*` in `study/released/primary_panel.skeleton.csv`, and `doses_uM` in every checkpoint) were derived by the frozen audit (`study/frozen/audit.py`) from the per-well concentrations of the GDSC2 public raw-data table; they are screening-design parameters and model inputs, not fitted responses, and no response value can be read from them. Whether the CC BY-NC-ND terms reach these design values has not been confirmed with Sanger.
`results/baseline/control_baseline.npz` and `results/positive_control/measured_features.npz` are averages derived from LINCS; the LINCS 2020 beta licence terms were not verified.


## Addendum for v1.1.0 (amendment analyses of 2026-12-17)

Added: scripts/amendment2_stage1b.py, 1c, 2, 3, 4 and scripts/amendment3_measured_line_specificity.py; study/amendments/2026-12-17/; results/amendment_2026-12-17/;
sections 18 and 19 appended to PROJECT.md (verbatim from the private repository).

Omitted or changed: the per-drug annotation table (written to results/amendment_2026-12-17/local_only/, git-ignored, GDSC-derived); the drug name and target string of the single
hormone-related compound in the stage 1c output; the per-drug summary of that compound in the stage 3 output; the Hallmark gene-set file (fetch from source; hash recorded in INPUTS.json);
results/positive_control/blocks/ (per-instance LINCS Level 3 rows, 26 MB; rebuild with scripts/positive_control_fetch.py; licence of the LINCS 2020 beta release not verified).
The released stage 4 output includes a Phase II metadata check added after the amendment text was written (disclosed in the file).
No result of the original study changed.
