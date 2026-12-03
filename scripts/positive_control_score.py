"""Positive control, step 2 (PROJECT.md Section 16.1): the identical classifier with measured instead of predicted features.

Uses score.py's `evaluate` unchanged (ridge primary, logistic secondary, drug-level and scaffold-level paired bootstrap),
the stored frozen folds, and the frozen feature/normalisation code. All arms are trained and scored inside the
compounds that have a measured feature. score.py, the frozen files and results/scoring/ are not modified.

Arms: line baseline; chemistry only; chemistry + measured (the control arm); chemistry + CellGemma predicted (existing
outputs, same compounds); chemistry + measured rows permuted across drugs.
Outputs: results/positive_control/scores.json, per_drug_{ridge,logistic}.csv
Usage (repo root, vcprostate env): python scripts/positive_control_score.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import sanitize_outputs as so  # noqa: E402
import score as sco  # noqa: E402
import verify_frozen  # noqa: E402

from vcprostate import scoring as sc  # noqa: E402

OUT = ROOT / "results" / "positive_control"


def main() -> int:
    problems = verify_frozen.check()
    if problems:
        print("FROZEN INPUTS VIOLATED:", problems)
        return 1
    fz = sc.load_frozen()
    panel_full = pd.read_csv(sc.FROZEN / "primary_panel.csv")
    base_full = pd.read_csv(sc.FROZEN / "baseline_predictions.csv")
    assert (panel_full.inchi_key.values == base_full.inchi_key.values).all()
    cuts = np.quantile(np.abs(base_full.auc_difference.values), [1 / 3, 2 / 3])
    z = np.load(OUT / "measured_features.npz")
    mk = [str(k) for k in z["inchi_keys"]]
    meas = dict(zip(mk, z["feature"].astype(float)))
    keep = [i for i, k in enumerate(panel_full.inchi_key) if k in meas]
    panel = panel_full.iloc[keep].reset_index(drop=True)
    chem_all, groups_all = fz.fold_features(panel_full)
    chem, groups = chem_all[keep], groups_all[keep]
    y = (panel["auc_PC-3"] - panel["auc_VCaP"]).to_numpy()
    folds = base_full.fold.values[keep].astype(int)
    measured = np.stack([meas[k] for k in panel.inchi_key])
    cg_all = fz.read_features(str(ROOT / "results" / "panel" / "decoded_lfc.csv"), panel_full)
    predicted = cg_all[keep]
    rng = np.random.default_rng(sc.SEED)
    permuted = measured[rng.permutation(len(y))]
    result = {"n_subset": len(keep), "n_panel": len(panel_full), "folds_sizes": {int(f): int((folds == f).sum()) for f in np.unique(folds)},
              "n_pc3_more_sensitive_in_subset": int((y < 0).sum()), "n_vcap_more_sensitive_in_subset": int((y > 0).sum()),
              "compounds": [{"inchi_key": k, "drug_name": n} for k, n in zip(panel.inchi_key, panel.drug_name)]}
    extra = {"chemistry_plus_cellgemma_predicted": predicted, "chemistry_plus_measured_permuted": permuted}
    for model in ("ridge", "logistic"):
        res, credits = sco.evaluate(panel, base_full, measured, chem, groups, folds, y, cuts, model, extra)
        # the generic evaluate names the main feature arm "chemistry_plus_cellgemma"; here it is the measured one
        txt = json.dumps(res).replace("chemistry_plus_cellgemma minus", "chemistry_plus_measured minus").replace('"chemistry_plus_cellgemma"', '"chemistry_plus_measured"').replace("cellgemma_minus", "measured_minus")
        res = json.loads(txt)
        credits = {("chemistry_plus_measured" if k == "chemistry_plus_cellgemma" else k): v for k, v in credits.items()}
        extra_pairs = {}
        for a, b in (("chemistry_plus_cellgemma_predicted", "chemistry"), ("chemistry_plus_cellgemma_predicted", "line_baseline"),
                     ("chemistry_plus_measured", "chemistry_plus_cellgemma_predicted"), ("chemistry_plus_measured_permuted", "chemistry")):
            diff = credits[a] - credits[b]
            m, lo, hi = sc.paired_bootstrap(diff)
            ms, los, his = sc.paired_bootstrap(diff, groups=groups)
            extra_pairs[f"{a} minus {b}"] = {"mean_diff": m, "drug_resampled_95": [lo, hi], "scaffold_resampled_95": [los, his],
                                              "disagreement_fraction": float((credits[a] != credits[b]).mean())}
        res["extra_paired_differences"] = extra_pairs
        result[model] = res
        pd.DataFrame({"inchi_key": panel.inchi_key, "drug_name": panel.drug_name, "fold": folds, "auc_difference": y,
                      **{f"{k}_credit": v for k, v in credits.items()}}).to_csv(OUT / f"per_drug_{model}.csv", index=False)
    # reference: the full-panel arms already reported (not recomputed here)
    ref = json.loads((ROOT / "results" / "scoring" / "scores.json").read_text(encoding="utf-8"))
    result["reference_full_panel_ridge"] = {k: v["correct"] for k, v in ref["ridge"]["arms"].items()}
    (OUT / "scores.json").write_text(so.strip_json(json.dumps(result)), encoding="utf-8", newline="")  # GDSC-derived cut points are not written
    for model in ("ridge", "logistic"):
        print("==", model)
        for k, v in result[model]["arms"].items():
            print(f"  {k:40s} {v['correct']:.0f}/{v['n']}  {v['accuracy']:.3f}  spearman {v.get('spearman_pred_vs_observed', float('nan')):.3f}")
        for k, v in {**result[model]["paired_differences"], **result[model]["extra_paired_differences"]}.items():
            print(f"  {k:78s} {v['mean_diff'] * len(y):+.0f} drugs  drug95 [{v['drug_resampled_95'][0] * 100:+.1f},{v['drug_resampled_95'][1] * 100:+.1f}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
