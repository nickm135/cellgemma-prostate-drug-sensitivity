# Differential drug sensitivity in prostate cancer cell lines

## What is ready

The primary contrast is lower GDSC2 viability AUC in PC-3 versus VCaP. The panel contains 154 compounds with verified structures and complete dose coverage in those two lines and LNCaP. Each row includes SMILES, full InChIKey, GDSC drug ID, shared measured concentrations in µM and fitted AUC by line. LNCaP is reserved for a secondary comparison with PC-3 within LINCS Phase II.

The October 2023 release 8.5 tables yield 337 three-line fitted screening IDs in GDSC1 and 278 in GDSC2. All have a shared positive concentration observed in titration wells. These are 318 and 269 distinct primary names. GDSC2 has 274 IDs with ordinary library titration wells in all lines. Restricting to identical full library-dose grids and matching fitted bounds leaves 211. Requiring an independently retrieved SMILES with matching Sanger InChIKey, and keeping the smallest eligible ID per key, leaves 154. Compounds with missing annotations are outside this conservative panel. The sources overlap between screens.

LINCS control inventory counts 19 shared 24-hour DMSO project prefixes for PC3 and VCAP in Phase I and one for PC3 and LNCAP in Phase II. Project prefixes identify comparable runs, not shared physical plates. For inference, use native Level 3 vehicle expression, the released l1000 head and mean-shift file. Match on project, weight plates equally within project, and check stability by leaving out projects. Validate numeric scale and gene mapping on known LINCS examples first. The model's training includes LINCS. Public GDSC viability is a separate endpoint. The clinical population and unobserved cancer subtypes are outside the study.

## Two exploratory checks with measured expression

The E2F analysis used the mean within-profile percentile rank of 53 Hallmark E2F targets among the 978 L1000FWD landmarks. It paired PC3 and VCAP 24-hour signatures within project and concentration using full chemical keys. Exact-dose analysis uses the highest matching concentration, median plate-normalized GDSC2 viability, and medians across replicate plates. It yields 3 correct directional predictions out of 10. A broader AUC comparison uses the highest common LINCS exposure and gives 10/26. Characteristic-direction coefficients and log fold changes are different quantities. Small subsets and selection into transcriptomic profiling limit inference.

The independent scoring method from Szalai et al. used their fixed Achilles weights (including intercept) on native LINCS Level 5 moderated z-scores from ExperimentHub EH3226. Signature metadata, full drug keys and measured GDSC concentrations were matched. The collection uses nominal 10 µM and 24 h. Nominal-dose viability gave 9/16. AUC gave 14/28. Cross-assay data may differ in media, dose and exposure conditions. Native Level 5 values are not CellGemma log fold changes. These checks are exploratory and include no model predictions.

## Primary analysis to run

We propose a supervised downstream test. Freeze CellGemma. Predict each line's expression change at each verified GDSC concentration. Apply the same plate-balanced aggregation to every drug. Save signed decoded changes for a fixed common landmark gene panel. Average the PC-3 minus VCaP expression difference over log concentration using trapezoidal integration. Train a ridge regression on other compounds' GDSC AUC differences. The primary comparison is whether adding the expression difference to molecular fingerprints improves held-out directional accuracy over chemistry alone and beats the training-only majority-line prior. Evaluate fixed chemical-scaffold folds. Keep all doses and both lines together. The target is a new drug in these cell models. This evaluates CellGemma as a feature generator for a trained predictor. It is not a zero-shot viability model.

The baseline output includes held-out predictions for all 154 drugs. VCaP wins 105/154. Chemistry alone gets 100/154. For uncertainty, resample whole scaffolds and preserve the pairing of predictions across methods. Report the absolute difference in accuracy with interval and the continuous signed AUC difference as a secondary outcome. Record all model and scoring settings before inspecting CellGemma predictions. To check whether a gain requires the model, also run the same downstream evaluator with matched mean-shift-only outputs substituted for decoded model outputs.

## Reproduce

Python 3.12, NumPy 2, pandas, SciPy, h5py, scikit-learn, RDKit and curl. These commands fetch source records as needed. Use the included CSVs to start immediately. The optional published-score reproduction downloads a roughly 2.3 GB HDF5 file.

    python audit.py cache results
    python structures.py cache cache/structures.csv
    python analysis.py cache results
    python published_score.py cache results
    python compare.py results/primary_panel.csv results/baseline_predictions.csv

To evaluate actual predictions after GPU inference:

    python compare.py primary_panel.csv model_predictions_scored.csv --expression decoded_lfc.csv

The decoded file must contain inchi_key, cell_line, dose_uM and one numerical column per prespecified gene. Cell labels must be PC-3 and VCaP. Each drug, line and dose must have exactly one plate-aggregated vector. The program rejects missing dose grids and non-finite values. No CellGemma inference was run in preparing this audit.

## Sources

- Sanger GDSC release 8.5. https://cellmodelpassports.sanger.ac.uk/downloads/gdsc
- Assay and fitting methods. https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/
- LINCS Phase I and II. https://clue.io/connectopedia/guide_to_geo_l1000_data
- L1000FWD signatures and annotations. https://maayanlab.cloud/l1000fwd/download_page
- Hallmark E2F Targets. https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_E2F_TARGETS.html
- Published viability scorer and prostate experiments. https://doi.org/10.1093/nar/gkz805
- CellGemma input and decoder. https://gemma.ai/models/cellgemma/inference/
