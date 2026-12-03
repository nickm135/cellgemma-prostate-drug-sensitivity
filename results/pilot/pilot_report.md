# Pilot report: Fludarabine at 10 uM

Numbers only. See pilot_report.json for IDs.

- Compound InChIKey: HBUBKKRHXORPQB-FJFJXFQQSA-N
- Model: google/cellgemma-e4b, listing sha 6212145e0131d3744171739ea5232afc6aaa7c76, cpu, bfloat16
- Output file: results/pilot/pilot_predictions.npz

## Checks

```
{
 "gene_order_equals_decoder_dictionary": true,
 "n_genes": 11923,
 "scale": {
  "decoder_training_control_mean": 7.7254,
  "decoder_training_control_sd": 2.742827008763039,
  "pilot_control_mean": {
   "PC3": 7.545590877532959,
   "VCAP": 7.485382556915283
  },
  "pilot_control_sd": {
   "PC3": 2.0898642539978027,
   "VCAP": 2.0905656814575195
  },
  "note": "the controls_sample.json l1000 entry was not located; batch-norm statistics used as the substitute"
 },
 "PC3_lfc_equals_expr_minus_control_max_abs_diff": 0.0,
 "PC3_all_finite": true,
 "PC3_n_genes_with_residual": 431,
 "VCAP_lfc_equals_expr_minus_control_max_abs_diff": 0.0,
 "VCAP_all_finite": true,
 "VCAP_n_genes_with_residual": 328,
 "PC3_residual_direction": {
  "n_up_tagged": 283,
  "n_down_tagged": 166,
  "mean_residual_up_tagged": 0.37226736545562744,
  "mean_residual_down_tagged": -0.5381296873092651,
  "fraction_up_tagged_positive": 0.7208480565371025,
  "fraction_down_tagged_negative": 0.9759036144578314
 },
 "VCAP_residual_direction": {
  "n_up_tagged": 274,
  "n_down_tagged": 72,
  "mean_residual_up_tagged": 0.5035234093666077,
  "mean_residual_down_tagged": -0.5762745141983032,
  "fraction_up_tagged_positive": 0.7627737226277372,
  "fraction_down_tagged_negative": 1.0
 }
}
```

## Comparison with measured LINCS response

- PC3: Pearson 0.2688; top-100 sign agreement 63/100 (predicted exactly zero for 0); reference mean-shift-only Pearson 0.3129, sign agreement 67/100
- VCAP: Pearson 0.0553; top-100 sign agreement 52/100 (predicted exactly zero for 0); reference mean-shift-only Pearson 0.0571, sign agreement 51/100
