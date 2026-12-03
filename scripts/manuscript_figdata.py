"""Data for manuscript Figures 2, 3, S1 and S2, computed from existing outputs only (no model, no new data).

Fig 2: per-arm accuracy with a percentile bootstrap interval over drugs (10,000 resamples, seed 20261202, the frozen bootstrap
settings), from results/scoring_check/per_drug_ridge.csv, plus the planted-signal pipeline control of scripts/verify_pipeline_features.py
(seed 7, recomputed here to get per-drug credits).
Fig 3: per compound, Pearson and Spearman across the 11,923 genes between each line's integrated predicted LFC and that line's
mean-shift-only vector, and between the PC-3 minus VCaP feature and the mean-shift difference (same definitions as score.py).
S1: per-drug credits across arms (copied from the per-drug file; nothing recomputed).
S2: for the 39 compounds with measured LINCS data (results/positive_control), the correlation across genes between the predicted
and the measured PC-3 minus VCaP feature, against the same measure for the mean-shift-only vector; and, where the measured LINCS
dose is exactly on the compound's frozen grid, the per-line predicted LFC at that dose against the measured change.
Outputs in results/manuscript/. Usage (repo root, vcprostate env): python scripts/manuscript_figdata.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import cellgemma_io as cio  # noqa: E402
from vcprostate import scoring as sc  # noqa: E402

OUT = ROOT / "results" / "manuscript"


def boot_ci(credit: np.ndarray, n: int = 10_000, seed: int = sc.SEED) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(credit), size=(n, len(credit)))
    m = credit[idx].mean(axis=1)
    return float(credit.mean()), float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    fz = sc.load_frozen()
    panel = pd.read_csv(sc.FROZEN / "primary_panel.csv")
    base = pd.read_csv(sc.FROZEN / "baseline_predictions.csv")
    per = pd.read_csv(ROOT / "results" / "scoring_check" / "per_drug_ridge.csv")
    y = (panel["auc_PC-3"] - panel["auc_VCaP"]).to_numpy()
    folds = base.fold.values.astype(int)
    chem, groups = fz.fold_features(panel)
    # ---- Fig 2: planted-signal pipeline control (same construction as verify_pipeline_features.py)
    rng = np.random.default_rng(7)
    pattern = rng.normal(size=300)
    plant = np.outer(np.sign(y), pattern) + rng.normal(scale=1.0, size=(len(y), 300))
    preds, prior, _ = sc.predict_oof({"planted": [plant]}, y, folds, groups, model="ridge")
    credits = {c.replace("_credit", ""): per[c].to_numpy(float) for c in per.columns if c.endswith("_credit")}
    credits["planted_signal"] = sc.credit(y, preds["planted"]).astype(float)
    assert np.allclose(credits["line_baseline"], sc.credit(y, prior))
    rows = []
    for k, v in credits.items():
        m, lo, hi = boot_ci(v)
        rows.append({"arm": k, "n": len(v), "correct": float(v.sum()), "accuracy": m, "ci_lo": lo, "ci_hi": hi})
    pd.DataFrame(rows).to_csv(OUT / "fig2_accuracy.csv", index=False)
    pd.DataFrame({"inchi_key": per.inchi_key, "drug_name": per.drug_name, "auc_difference": y,
                  **{f"{k}": v for k, v in credits.items()}}).to_csv(OUT / "s1_per_drug_credits.csv", index=False)
    # ---- Fig 3: per-line and difference correlations with the mean-shift vectors
    base_npz = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    md = json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))
    genes = [str(g) for g in base_npz["genes"]]
    shift = {k: (cio.make_baseline(base_npz[f"ctrl_{k}"], md, genes) - base_npz[f"ctrl_{k}"]).astype(np.float64) for k in ("PC3", "VCAP")}
    M = shift["PC3"] - shift["VCAP"]
    x = pd.read_csv(ROOT / "results" / "panel" / "decoded_lfc.csv", float_precision="round_trip")
    gene_cols = [c for c in x.columns if c not in ("inchi_key", "cell_line", "dose_uM")]
    assert gene_cols == genes
    feats = fz.read_features(str(ROOT / "results" / "panel" / "decoded_lfc.csv"), panel)
    lines = sc.per_line_features(x, gene_cols, list(panel.inchi_key))  # (154, 2, G)
    cd = sc.row_correlations(feats, M)
    c3 = sc.row_correlations(lines[:, 0, :], shift["PC3"])
    cv = sc.row_correlations(lines[:, 1, :], shift["VCAP"])
    # extra: how alike the two lines' integrated vectors are
    from scipy.stats import rankdata
    def rowcorr(a, b):
        a = a - a.mean(1, keepdims=True); b = b - b.mean(1, keepdims=True)
        return (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))
    between = rowcorr(lines[:, 0, :], lines[:, 1, :])
    pd.DataFrame({"inchi_key": panel.inchi_key, "drug_name": panel.drug_name, "pearson_PC3_vs_shift": c3["pearson"], "pearson_VCaP_vs_shift": cv["pearson"],
                  "pearson_diff_vs_Mshift": cd["pearson"], "spearman_PC3_vs_shift": c3["spearman"], "spearman_VCaP_vs_shift": cv["spearman"],
                  "spearman_diff_vs_Mshift": cd["spearman"], "pearson_PC3_vs_VCaP_vector": between}).to_csv(OUT / "fig3_correlations.csv", index=False)
    # ---- S2: predicted versus measured (39 compounds)
    z = np.load(ROOT / "results" / "positive_control" / "measured_features.npz")
    mk = [str(k) for k in z["inchi_keys"]]
    meas = dict(zip(mk, z["feature"].astype(np.float64)))
    pos = {k: i for i, k in enumerate(panel.inchi_key)}
    def pc(a, b):
        a = a - a.mean(); b = b - b.mean()
        return float((a @ b) / np.sqrt((a @ a) * (b @ b)))
    def sp(a, b):
        return pc(rankdata(a), rankdata(b))
    rows = []
    for ik in mk:
        i = pos[ik]
        r = {"inchi_key": ik, "drug_name": panel.drug_name[i], "pearson_cellgemma_diff_vs_measured": pc(feats[i], meas[ik]),
             "spearman_cellgemma_diff_vs_measured": sp(feats[i], meas[ik]), "pearson_Mshift_vs_measured": pc(M, meas[ik]),
             "spearman_Mshift_vs_measured": sp(M, meas[ik])}
        d = np.load(ROOT / "results" / "positive_control" / "blocks" / f"delta_{ik}.npz")
        ck = np.load(ROOT / "results" / "panel" / "compounds" / f"{ik}.npz")
        grid = ck["doses_uM"]
        lfc = ck["lfc"].astype(np.float64)
        for li, (lab, key) in enumerate((("PC3", "pc3"), ("VCaP", "vcap"))):
            vals = []
            for dd, meas_line in zip(d["doses"], d[key]):
                j = np.where(np.abs(grid - dd) < 1e-6 * max(1.0, dd))[0]
                if len(j):
                    vals.append((pc(lfc[j[0], li], meas_line.astype(np.float64)), pc(shift["PC3" if li == 0 else "VCAP"], meas_line.astype(np.float64))))
            r[f"matched_dose_pearson_cellgemma_{lab}"] = vals[0][0] if vals else np.nan
            r[f"matched_dose_pearson_mean_shift_{lab}"] = vals[0][1] if vals else np.nan
        rows.append(r)
    sdf = pd.DataFrame(rows)
    sdf.to_csv(OUT / "s2_predicted_vs_measured.csv", index=False)
    summary = {"fig2": rows and pd.read_csv(OUT / "fig2_accuracy.csv").to_dict("records"),
               "fig3_medians": {c: float(np.nanmedian(pd.read_csv(OUT / "fig3_correlations.csv")[c])) for c in ("pearson_PC3_vs_shift", "pearson_VCaP_vs_shift", "pearson_diff_vs_Mshift", "spearman_PC3_vs_shift", "spearman_VCaP_vs_shift", "spearman_diff_vs_Mshift", "pearson_PC3_vs_VCaP_vector")},
               "s2_n_compounds": len(sdf), "s2_n_matched_dose_PC3": int(sdf.matched_dose_pearson_cellgemma_PC3.notna().sum()),
               "s2_medians": {c: float(np.nanmedian(sdf[c])) for c in sdf.columns if c.startswith(("pearson", "spearman", "matched"))}}
    (OUT / "figdata_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "fig2"}, indent=1))
    print(pd.read_csv(OUT / "fig2_accuracy.csv").round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
