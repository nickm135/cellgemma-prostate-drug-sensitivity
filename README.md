# CellGemma features did not improve prediction of differential drug sensitivity in two prostate cancer cell lines

Code, checkpoints and outputs for an independent, supervised test of CellGemma (`google/cellgemma-e4b`) in the androgen-unresponsive PC-3 and the androgen-sensitive, AR-expressing VCaP prostate cancer cell lines. For 154 compounds with fitted GDSC2 dose-response curves in both lines, CellGemma was prompted for each line at every shared library concentration (2,360 generations, one NVIDIA RTX 4090, bf16), and the predicted PC-3 minus VCaP log-fold change was integrated over log dose into one feature per compound. A ridge classifier on a 2,048-bit Morgan fingerprint, with and without that feature, predicted the sign of the GDSC2 fitted-AUC difference for drugs held out in five scaffold-grouped folds. Adding the CellGemma feature did not help: 97 of 154 calls correct against 100 for chemistry alone (difference -1.9 percentage points, 95% bootstrap interval -6.5 to +2.6), and 105 for a line baseline. Per-line predictions correlated strongly with the decoder's mean-shift vectors (median 0.82 for PC-3, 0.88 for VCaP) and the between-line difference was nearly uncorrelated with the mean-shift difference (median 0.03). A sampling-variance check (5 samples per line, 10 compounds, 10 uM) found a stable line-specific component for 9 of the 10. The panel, folds and scoring rules were fixed and checksummed (`study/frozen/SHA256SUMS.txt`) before any model output existed; `PROJECT.md` is the protocol and `docs/FLAGS.md` and `docs/NIGHT_LOG.md` record departures and decisions.

Preprint: [to be added when posted]. Archive DOI: none yet.

## What is, and is not, in this repository

| In the repository | Where |
|---|---|
| Protocol, flags, night log | `PROJECT.md`, `docs/FLAGS.md`, `docs/NIGHT_LOG.md`, `CLAUDE.md` |
| Code, tests, environment pins | `src/`, `scripts/`, `tests/`, `env/`, `Dockerfile` |
| Frozen scoring code and checksums | `study/frozen/*.py`, `study/frozen/SHA256SUMS.txt` |
| 154-compound panel without outcome data (identifiers, structures, library doses) and folds | `study/released/` |
| The 2,360 saved CellGemma generations and decoded log-fold changes, one checkpoint per compound | `results/panel/compounds/` |
| Control baseline, controls, verification, variance checks, aggregate scores | `results/` |
| Figures 1-4, S2, S3 | `docs/manuscript/figures/` |
| Sources, retrieval dates and SHA-256 values of third-party inputs; the decoder's gene list and mean shifts that scoring reads | `data/provenance/*/MANIFEST*.json`, `data/provenance/cellgemma_l1000_decoder/` |

**Not included, by design.** The GDSC data are published by the Wellcome Sanger Institute under [CC BY-NC-ND 4.0](https://depmap.sanger.ac.uk/documentation/data-usage-policy/) (attribute Genome Research Limited). This repository therefore contains no fitted AUC values, no outcome signs, no per-drug result tables from which they can be read, and not the downloaded workbook. You download the pinned file yourself and rebuild the restricted inputs locally (below); they are git-ignored. Also not included: model weights, the CellGemma technical report, and third-party LINCS, Tahoe-100M, TISCH2 and EmeraldBay files. Fig. S1 (per-drug calls) is in the manuscript but not in the repository for the same reason. See `LICENSE-DATA`.

## Reproduce the reported scores (CPU only, no model, no GPU; about 30 minutes, mostly the download)

Needs conda and about 2 GB of disk. Checked on 2026-12-03 from a clean checkout of the release commit.

```
conda env create -f env/environment.yml
conda activate vcprostate
python scripts/fetch_gdsc.py          # GDSC2_fitted_dose_response_27Oct23.xlsx, 22,112,537 bytes, from Cell Model Passports; size and SHA-256 are checked
python scripts/restore_gdsc.py        # rebuilds study/frozen/primary_panel.csv and baseline_predictions.csv locally
python scripts/verify_frozen.py       # "frozen inputs verified"
pytest                                # 23 passed, 1 skipped (the skipped test needs the model weights)
python scripts/assemble_decoded_lfc.py            # results/panel/decoded_lfc.csv (347 MB, git-ignored)
python scripts/score.py --out results/scoring_check
python scripts/sanitize_outputs.py compare results/scoring_check results/scoring
```

The source is `https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx` (SHA-256 `0e99120a14a003dcbd3c27c020f1cfd35e38ee091067a2406f66c0d4dbc1c899`, recorded in `data/provenance/gdsc_cmp/MANIFEST.json`). The server is slow (about 30 KB/s when we used it) and fetching resumes after a dropped connection. `restore_gdsc.py` reads the three fitted AUC columns for PC-3, VCaP and LNCaP, rebuilds the two frozen files, checks the panel against its frozen SHA-256, and recomputes the line prior, chemistry-only calls and credits with the frozen folds; it reports 49 compounds where PC-3 is more sensitive, 105 where VCaP is, and no ties. Expected primary result in `results/scoring_check/scores.json`: line baseline 105, chemistry only 100, chemistry plus CellGemma 97 of 154. `scores.json` omits the two cut points that define the thirds of |AUC difference|, because they are GDSC-derived; `sanitize_outputs.py compare` removes them from your local file before comparing.

The variance analyses rerun with `python scripts/variance_check_analyse.py` and `python scripts/variance_check_cross_compound.py` (outputs in `results/variance_check/`), and the manuscript figure data and figures with `python scripts/manuscript_figdata.py` then `python scripts/manuscript_figures.py` (these also write the git-ignored per-drug files; Fig. S2b needs the LINCS blocks that `scripts/positive_control_fetch.py` downloads).

## Regenerate the generations (one GPU)

The generations used one NVIDIA RTX 4090 (24 GB), bf16, PyTorch 2.15.0+cu132 and Transformers 5.25.0, one device type for the whole panel. Batch composition changes numerics, so exact reproduction needs the recorded schedule and `results/panel/RUN_CONFIG.json`.

1. Fetch the weights (Apache 2.0, about 15.5 GB) with `powershell -File scripts/fetch_cellgemma.ps1 -Dest <weights folder>` and check them with `python scripts/verify_weights.py <weights folder>`.
2. On the GPU machine follow `docs/GPU_RUNBOOK.md`. The panel ran as `python scripts/panel_run.py --device cuda --batch-size 28 --prefill-chunk 1024` (about 49,000 s). Scripts that load the model read the folder from `CELLGEMMA_MODEL_DIR` (default `cellgemma-e4b`); `variance_check_run.py` takes `--model-dir`.
3. Repeat the steps above from `assemble_decoded_lfc.py`.

## Rebuild the third-party inputs

Scripts are in the order used; each documents its source at the top. `gate0_*` audit the model's training data, `gate0f_*` fetch GDSC and reconcile drugs, `build_baseline.py` builds the control baseline from LINCS Level 3 vehicle profiles, `pilot_*` run the pilot, `positive_control_*` and `verify_pipeline_*` run the post hoc checks. Inputs are fetched from their sources and not stored here.

## Licences

Code: MIT (`LICENSE`). Original text, figures and outputs: CC BY 4.0 (`LICENSE-DATA`, `LICENSES/CC-BY-4.0.txt`). Third-party material keeps its own terms (`LICENSE-DATA`). Copyright 2026 Nicholas Mykhaylov.

## Citing

Cite the preprint and the exact commit of this repository (the commit SHA is given in the manuscript's Data and Code Availability section). GDSC: Iorio et al., Cell 166:740-754 (2016); Yang et al., Nucleic Acids Res 41:D955-D961 (2013). Cell Model Passports: van der Meer et al., Nucleic Acids Res 47:D923-D929 (2019).
