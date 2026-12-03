"""Stage 3: score the three arms (PROJECT.md Sections 2.3 to 2.7 and 3).

Order of operations: verify the frozen inputs; read decoded_lfc.csv through the frozen `read_features`; keep the
compounds that have a complete CellGemma feature (no imputation; the rest are listed); run the primary ridge
predictor on the frozen folds for the line baseline, chemistry only and chemistry plus CellGemma; paired
differences with drug-level (primary) and scaffold-level intervals; the secondary logistic predictor; Spearman,
thirds, the two negative controls and the detectable-effect bound.

Usage (repo root, vcprostate env): python scripts/score.py [--features results/panel/decoded_lfc.csv] [--out results/scoring_check]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

from vcprostate import scoring as sc  # noqa: E402


def arm_summary(credits: dict[str, np.ndarray], preds: dict[str, np.ndarray], y: np.ndarray, thirds: np.ndarray) -> dict:
    out = {}
    for k, c in credits.items():
        d = {"correct": float(c.sum()), "n": int(len(c)), "accuracy": float(c.mean())}
        if k in preds:
            d["spearman_pred_vs_observed"] = float(spearmanr(preds[k], y).statistic)
        d["accuracy_by_third_of_abs_auc_difference"] = [float(c[thirds == t].mean()) if (thirds == t).any() else None for t in (0, 1, 2)]
        out[k] = d
    return out


def evaluate(panel, base, features, chem, groups, folds, y, cuts, model, extra_arms=None):
    arms = {"chemistry": [chem], "chemistry_plus_cellgemma": [chem, features]}
    for name, feat in (extra_arms or {}).items():
        arms[name] = [chem, feat]
    preds, prior, chosen = sc.predict_oof(arms, y, folds, groups, model=model)
    credits = {"line_baseline": sc.credit(y, prior)}
    credits.update({k: sc.credit(y, v) for k, v in preds.items()})
    thirds = np.digitize(np.abs(y), cuts)
    res = {"arms": arm_summary(credits, preds, y, thirds)}
    pairs = {}
    for a, b in (("chemistry_plus_cellgemma", "chemistry"), ("chemistry_plus_cellgemma", "line_baseline"), ("chemistry", "line_baseline")):
        diff = credits[a] - credits[b]
        m, lo, hi = sc.paired_bootstrap(diff)
        ms, los, his = sc.paired_bootstrap(diff, groups=groups)
        dis = float((credits[a] != credits[b]).mean())
        wd, ws = hi - lo, his - los
        ratio = ws / wd if wd > 0 else float("nan")
        pairs[f"{a} minus {b}"] = {"mean_diff": m, "drug_resampled_95": [lo, hi], "scaffold_resampled_95": [los, his],
                                   "disagreement_fraction": dis, "interval_width_ratio_scaffold_to_drug": ratio,
                                   "detectable_diff_80pct_power": float(2.8 * np.sqrt(dis / len(y)) * ratio) if dis > 0 else None}
    res["paired_differences"] = pairs
    if model == "logistic":
        res["chosen_C_by_fold"] = chosen
    return res, credits


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", default=str(ROOT / "results" / "panel" / "decoded_lfc.csv"))
    ap.add_argument("--out", default=str(ROOT / "results" / "scoring_check"))  # the released results/scoring/ is not overwritten
    args = ap.parse_args()
    problems = verify_frozen.check()
    if problems:
        print("FROZEN INPUTS VIOLATED:", problems)
        return 1
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    fz = sc.load_frozen()
    panel_full = pd.read_csv(sc.FROZEN / "primary_panel.csv")
    base_full = pd.read_csv(sc.FROZEN / "baseline_predictions.csv")
    assert (panel_full.inchi_key.values == base_full.inchi_key.values).all()
    cuts = np.quantile(np.abs(base_full.auc_difference.values), [1 / 3, 2 / 3])  # fixed once from the frozen 154

    x = pd.read_csv(args.features)
    have = set(x.inchi_key)
    complete, excluded = [], []
    for i, row in enumerate(panel_full.itertuples()):
        (complete if row.inchi_key in have else excluded).append(i)
    panel = panel_full.iloc[complete].reset_index(drop=True)
    feats = fz.read_features(args.features, panel)  # frozen reader; raises on any incomplete grid or non-finite value
    chem_all, groups_all = fz.fold_features(panel_full)
    chem, groups = chem_all[complete], groups_all[complete]
    y = (panel["auc_PC-3"] - panel["auc_VCaP"]).to_numpy()
    folds = base_full.fold.values[complete].astype(int)

    result = {"n_panel": len(panel_full), "n_complete": len(complete),
              "excluded_inchi_keys": [panel_full.inchi_key[i] for i in excluded], "abs_auc_difference_third_cuts": cuts.tolist()}
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    mean_deltas = json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))
    genes = [str(g) for g in base["genes"]]
    from vcprostate import cellgemma_io as cio

    shift = {l: cio.make_baseline(base[f"ctrl_{l}"], mean_deltas, genes) - base[f"ctrl_{l}"] for l in ("PC3", "VCAP")}
    gene_cols = [c for c in x.columns if c not in ("inchi_key", "cell_line", "dose_uM")]
    const = pd.Series((shift["PC3"] - shift["VCAP"]).astype(float), index=genes)[gene_cols].to_numpy()  # same genes and order as the feature file
    neg_a = np.tile(const, (len(y), 1))  # mean-shift-only feature, identical for every drug
    rng = np.random.default_rng(sc.SEED)
    neg_b = feats[rng.permutation(len(y))]  # CellGemma rows permuted across drugs
    extra = {"negative_control_a_mean_shift_only": neg_a, "negative_control_b_permuted_rows": neg_b}
    # secondary diagnostic (user request, PROJECT.md Section 2.6): CellGemma feature vs mean-shift-only feature, per compound
    diff_cor = sc.row_correlations(feats, const)
    lines_feat = sc.per_line_features(x, gene_cols, list(panel.inchi_key))
    mean_shift_correlation = {"definition": "per compound, correlation across the 11,923 genes with the mean-shift-only vector; summarised across compounds",
                              "pc3_minus_vcap_feature": {k: sc.summarise_correlations(v) for k, v in diff_cor.items()}}
    for li, (label, key) in enumerate((("PC-3", "PC3"), ("VCaP", "VCAP"))):
        c = sc.row_correlations(lines_feat[:, li, :], shift[key][[genes.index(g) for g in gene_cols]])
        mean_shift_correlation[f"{label}_integrated_lfc"] = {k: sc.summarise_correlations(v) for k, v in c.items()}
    result["mean_shift_correlation"] = mean_shift_correlation
    pd.DataFrame({"inchi_key": panel.inchi_key, "drug_name": panel.drug_name, "pearson_vs_mean_shift": diff_cor["pearson"],
                  "spearman_vs_mean_shift": diff_cor["spearman"]}).to_csv(out / "mean_shift_correlation_per_compound.csv", index=False)
    for model in ("ridge", "logistic"):
        res, credits = evaluate(panel, base_full, feats, chem, groups, folds, y, cuts, model, extra)
        result[model] = res
        pd.DataFrame({"inchi_key": panel.inchi_key, "drug_name": panel.drug_name, "fold": folds, "auc_difference": y,
                      **{f"{k}_credit": v for k, v in credits.items()}}).to_csv(out / f"per_drug_{model}.csv", index=False)
    # sanity: on all 154 complete compounds the frozen arms must reproduce the frozen baseline file
    if len(complete) == len(panel_full):
        result["reproduces_frozen_baseline"] = {"line_baseline_correct": float(result["ridge"]["arms"]["line_baseline"]["correct"]),
                                                 "chemistry_correct": float(result["ridge"]["arms"]["chemistry"]["correct"]),
                                                 "expected": [105, 100]}
    (out / "scores.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({"n_complete": result["n_complete"], "ridge_arms": {k: v["accuracy"] for k, v in result["ridge"]["arms"].items()},
                      "ridge_primary": result["ridge"]["paired_differences"]["chemistry_plus_cellgemma minus chemistry"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
