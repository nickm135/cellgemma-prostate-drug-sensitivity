"""Pilot step 5: verification checks and the pre-fixed comparison (PROJECT.md Section 4, steps 4 and 5).

Checks: gene order against the decoder dictionary; control expression scale against the decoder's own training
control scale (batch-norm running mean of the control input, because the controls_sample.json l1000 entry could not
be located, docs/NIGHT_LOG.md entries 1 and 7); fold-change direction (LFC = predicted expression minus control);
finite outputs. Comparison (fixed before any model output existed): Pearson correlation between predicted and
measured change over the shared gene space, per line, and the fraction of the 100 genes with the largest
absolute measured change whose predicted sign agrees. The mean-shift-only vector is reported alongside as a
reference (it is the pre-specified negative control (a) applied to the pilot), not as a second metric.

Outputs: results/pilot/pilot_report.json, results/pilot/pilot_report.md
Usage (repo root, vcprostate env): python scripts/pilot_verify.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "pilot"
BN_CTRL_MEAN, BN_CTRL_VAR = 7.7254, 7.5231  # decoders/l1000 bn0.running_{mean,var}[12], read with safetensors (entry 7)


def pearson(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.corrcoef(a.astype(np.float64), b.astype(np.float64))[0, 1])


def top_sign_agreement(pred: np.ndarray, meas: np.ndarray, k: int = 100) -> dict:
    idx = np.argsort(-np.abs(meas))[:k]
    agree = np.sign(pred[idx]) == np.sign(meas[idx])
    return {"k": k, "n_agree": int(agree.sum()), "fraction": float(agree.mean()),
            "n_pred_zero": int((pred[idx] == 0).sum()), "n_measured_up": int((meas[idx] > 0).sum())}


def main() -> int:
    prep = np.load(OUT / "pilot_prepared.npz")
    pred = np.load(OUT / "pilot_predictions.npz")
    meta = json.loads((OUT / "pilot_predictions.json").read_text(encoding="utf-8"))
    dec_genes = [g.upper() for g in json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))]
    rep: dict = {"compound": meta["compound"], "inchi_key": meta["inchi_key"], "dose_uM": meta["dose_uM"],
                 "model_revision_listing_sha": meta["model_revision_listing_sha"], "device": meta["device"], "precision": meta["precision"],
                 "output_file": "results/pilot/pilot_predictions.npz", "checks": {}, "comparison": {}}
    prepared = json.loads((OUT / "pilot_prepared.json").read_text(encoding="utf-8"))
    rep["control_profile_ids"] = {l: {"instances": prepared[l]["control_instance_ids"], "plates": prepared[l]["control_plates"]} for l in ("PC3", "VCAP")}
    rep["treated_signature_ids"] = {l: prepared[l]["treated_sig_ids"] for l in ("PC3", "VCAP")}
    c = rep["checks"]
    c["gene_order_equals_decoder_dictionary"] = list(map(str, prep["genes"])) == dec_genes and list(map(str, pred["genes"])) == dec_genes
    c["n_genes"] = len(dec_genes)
    c["scale"] = {"decoder_training_control_mean": BN_CTRL_MEAN, "decoder_training_control_sd": BN_CTRL_VAR ** 0.5,
                  "pilot_control_mean": {l: float(prep[f"ctrl_{l}"].mean()) for l in ("PC3", "VCAP")},
                  "pilot_control_sd": {l: float(prep[f"ctrl_{l}"].std()) for l in ("PC3", "VCAP")},
                  "note": "the controls_sample.json l1000 entry was not located; batch-norm statistics used as the substitute"}
    for l in ("PC3", "VCAP"):
        expr, lfc, base, ctrl = pred[f"pred_expr_{l}"], pred[f"pred_lfc_{l}"], pred[f"baseline_{l}"], prep[f"ctrl_{l}"]
        c[f"{l}_lfc_equals_expr_minus_control_max_abs_diff"] = float(np.abs((expr - ctrl) - lfc).max())
        c[f"{l}_all_finite"] = bool(np.isfinite(expr).all() and np.isfinite(lfc).all())
        resid = expr - base
        up_idx = None
        c[f"{l}_n_genes_with_residual"] = int((resid != 0).sum())
    # direction of the decoder residual relative to the generated +/- tags
    gene_to_idx = {g: i for i, g in enumerate(dec_genes)}
    for l in ("PC3", "VCAP"):
        text = meta["lines"][l]["generated_text"].split()
        up = [gene_to_idx[t[1:].upper()] for t in text if t.startswith("+") and t[1:].upper() in gene_to_idx]
        down = [gene_to_idx[t[1:].upper()] for t in text if t.startswith("-") and t[1:].upper() in gene_to_idx]
        resid = pred[f"pred_expr_{l}"] - pred[f"baseline_{l}"]
        c[f"{l}_residual_direction"] = {"n_up_tagged": len(up), "n_down_tagged": len(down),
                                         "mean_residual_up_tagged": float(resid[up].mean()) if up else None,
                                         "mean_residual_down_tagged": float(resid[down].mean()) if down else None,
                                         "fraction_up_tagged_positive": float((resid[up] > 0).mean()) if up else None,
                                         "fraction_down_tagged_negative": float((resid[down] < 0).mean()) if down else None}
        rep["comparison"][l] = {
            "pearson_predicted_vs_measured": pearson(pred[f"pred_lfc_{l}"], prep[f"measured_delta_{l}"]),
            "top100_sign_agreement": top_sign_agreement(pred[f"pred_lfc_{l}"], prep[f"measured_delta_{l}"]),
            "reference_mean_shift_only": {
                "pearson": pearson(pred[f"baseline_{l}"] - prep[f"ctrl_{l}"], prep[f"measured_delta_{l}"]),
                "top100_sign_agreement": top_sign_agreement(pred[f"baseline_{l}"] - prep[f"ctrl_{l}"], prep[f"measured_delta_{l}"])},
            "measured_delta_sd": float(prep[f"measured_delta_{l}"].std()), "predicted_lfc_sd": float(pred[f"pred_lfc_{l}"].std()),
            "n_treated_instances": len(prepared[l]["treated_instance_ids"]), "n_control_instances": len(prepared[l]["control_instance_ids"]),
        }
    (OUT / "pilot_report.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    lines = [f"# Pilot report: {rep['compound']} at {rep['dose_uM']:g} uM", "", "Numbers only. See pilot_report.json for IDs.", "",
             f"- Compound InChIKey: {rep['inchi_key']}", f"- Model: google/cellgemma-e4b, listing sha {rep['model_revision_listing_sha']}, {rep['device']}, {rep['precision']}",
             f"- Output file: {rep['output_file']}", "", "## Checks", "", "```", json.dumps(rep["checks"], indent=1), "```", "", "## Comparison with measured LINCS response", ""]
    for l in ("PC3", "VCAP"):
        r = rep["comparison"][l]
        lines += [f"- {l}: Pearson {r['pearson_predicted_vs_measured']:.4f}; top-100 sign agreement {r['top100_sign_agreement']['n_agree']}/100 "
                  f"(predicted exactly zero for {r['top100_sign_agreement']['n_pred_zero']}); reference mean-shift-only Pearson {r['reference_mean_shift_only']['pearson']:.4f}, "
                  f"sign agreement {r['reference_mean_shift_only']['top100_sign_agreement']['n_agree']}/100"]
    (OUT / "pilot_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
