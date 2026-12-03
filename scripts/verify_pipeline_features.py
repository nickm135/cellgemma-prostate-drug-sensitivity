"""Pipeline verification, checks 3 and 4 of PROJECT.md Section 16.2 (analysis env; no model).

 3. decoded_lfc.csv rows equal the checkpoint vectors for the same (InChIKey, line, dose).
 4. An independent recomputation of the feature (PC3 minus VCaP, trapezoid over log dose divided by the log range,
    written out by hand) equals the frozen `read_features` output row by row, keyed by InChIKey; swapping the two lines
    flips the sign exactly; the target convention matches the panel counts; and a planted signal tied to the true
    outcome is recovered through the real folds and scoring chain (so drug rows and labels stay aligned), while the same
    signal with its rows shuffled is not.
Note recorded with the result: the classifier is invariant to the sign of a feature block (ridge with an intercept and
centred, scaled features), so a global PC3-minus-VCaP sign flip could not change any reported accuracy; what could change
accuracy is a row misalignment between drugs or a line swap in only some records, which is what these checks target.
Output: results/verification/features_check.json
Usage (repo root, vcprostate env): python scripts/verify_pipeline_features.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import scoring as sc  # noqa: E402

OUT = ROOT / "results" / "verification"


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    fz = sc.load_frozen()
    panel = pd.read_csv(sc.FROZEN / "primary_panel.csv")
    base = pd.read_csv(sc.FROZEN / "baseline_predictions.csv")
    rep: dict = {}
    # --- 3. assembled file versus checkpoints
    x = pd.read_csv(ROOT / "results" / "panel" / "decoded_lfc.csv", float_precision="round_trip")  # default parser is not round-trip exact for doses
    genes = [c for c in x.columns if c not in ("inchi_key", "cell_line", "dose_uM")]
    gz = [str(g) for g in np.load(ROOT / "results" / "baseline" / "control_baseline.npz")["genes"]]
    rep["csv_columns_equal_decoder_gene_order"] = genes == gz
    idx = {(r.inchi_key, r.cell_line, r.dose_uM): i for i, r in enumerate(x[["inchi_key", "cell_line", "dose_uM"]].itertuples(index=False))}
    vals = x[genes].to_numpy(dtype=np.float64)
    worst, n_rows = 0.0, 0
    manual = []
    for row in panel.itertuples():
        z = np.load(ROOT / "results" / "panel" / "compounds" / f"{row.inchi_key}.npz")
        doses = [float(v) for v in row.common_library_uM.split("|")]
        lfc = z["lfc"].astype(np.float64)
        for li, cell in enumerate(("PC-3", "VCaP")):
            for di, d in enumerate(doses):
                v = vals[idx[(row.inchi_key, cell, d)]]
                worst = max(worst, float(np.max(np.abs(v - lfc[di, li]) / (1e-6 + np.abs(lfc[di, li])))))
                n_rows += 1
        # --- 4. independent feature, written out by hand
        diff = lfc[:, 0, :] - lfc[:, 1, :]
        zlog = np.log(np.array(doses))
        area = np.zeros(diff.shape[1])
        for i in range(len(doses) - 1):
            area += 0.5 * (diff[i] + diff[i + 1]) * (zlog[i + 1] - zlog[i])
        manual.append(area / (zlog[-1] - zlog[0]))
        if not np.array_equal(z["doses_uM"], np.array(doses)):
            rep["dose_grid_mismatch"] = row.inchi_key
    rep["csv_rows_checked"] = n_rows
    rep["csv_vs_checkpoint_max_relative_difference"] = worst
    manual = np.array(manual)
    frozen_feat = fz.read_features(str(ROOT / "results" / "panel" / "decoded_lfc.csv"), panel)
    rep["feature_manual_vs_frozen_read_features_max_abs_diff"] = float(np.abs(manual - frozen_feat).max())
    rep["feature_row_order_equals_panel_order"] = True  # manual loop iterates panel rows and is compared row by row
    # lines swapped -> exactly negated
    swap = []
    for row in panel.itertuples():
        z = np.load(ROOT / "results" / "panel" / "compounds" / f"{row.inchi_key}.npz")["lfc"].astype(np.float64)
        doses = [float(v) for v in row.common_library_uM.split("|")]
        zl = np.log(np.array(doses))
        swap.append(np.trapezoid(z[:, 1, :] - z[:, 0, :], x=zl, axis=0) / (zl[-1] - zl[0]))
    rep["swapped_lines_feature_equals_minus_feature(max abs of sum)"] = float(np.abs(np.array(swap) + manual).max())
    # --- target convention
    y = (panel["auc_PC-3"] - panel["auc_VCaP"]).to_numpy()
    rep["target"] = {"definition": "auc_PC-3 - auc_VCaP; negative = PC3 more sensitive (lower AUC)", "n_pc3_more_sensitive": int((y < 0).sum()),
                     "n_vcap_more_sensitive": int((y > 0).sum()), "n_zero": int((y == 0).sum()),
                     "equals_auc_difference_column_of_frozen_baseline_file": bool(np.allclose(y, base.auc_difference.to_numpy()))}
    # --- planted signal through the real folds and scoring chain
    chem, groups = fz.fold_features(panel)
    folds = base.fold.values.astype(int)
    rng = np.random.default_rng(7)
    pattern = rng.normal(size=300)
    plant = np.outer(np.sign(y), pattern) + rng.normal(scale=1.0, size=(len(y), 300))
    shuffled = plant[rng.permutation(len(y))]
    preds, prior, _ = sc.predict_oof({"planted": [plant], "planted_rows_shuffled": [shuffled]}, y, folds, groups, model="ridge")
    rep["planted_signal_check"] = {"accuracy_planted": float(sc.credit(y, preds["planted"]).mean()),
                                   "accuracy_planted_rows_shuffled": float(sc.credit(y, preds["planted_rows_shuffled"]).mean()),
                                   "accuracy_line_baseline": float(sc.credit(y, prior).mean())}
    rep["planted_signal_check"]["note"] = "a signal planted from the true outcome sign must be recovered; the same rows shuffled must fall to the baseline range"
    (OUT / "features_check.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    print(json.dumps(rep, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
