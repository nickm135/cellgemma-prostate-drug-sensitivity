"""Amendment 2026-12-17 (PROJECT.md section 18.5), Stage 3: accuracy by GDSC2 pathway group. EXPLORATORY.

Uses the existing per-drug out-of-fold credits (results/scoring/per_drug_ridge.csv, ridge, frozen folds); nothing is refitted.
Groups: GDSC2 PATHWAY_NAME; pathways with fewer than 5 compounds are pooled. For every group: n, correct calls of the line baseline,
chemistry only, chemistry plus CellGemma and the permuted-feature control (negative control b), exact Clopper-Pearson 95% intervals,
and chemistry+CellGemma minus chemistry (drugs). No per-group test, no multiplicity correction. The AR / hormone subgroup is reported
separately. Output: results/amendment_2026-12-17/stage3_by_pathway.json (group-level numbers; the single-compound hormone line is
a per-drug outcome-derived value and is not written to the released output when n < 5).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

OUT = ROOT / "results" / "amendment_2026-12-17"
ARMS = {"line_baseline": "line_baseline_credit", "chemistry": "chemistry_credit", "chemistry_plus_cellgemma": "chemistry_plus_cellgemma_credit",
        "permuted_feature_control": "negative_control_b_permuted_rows_credit"}
POOL = "Pooled (pathways with fewer than 5 compounds)"


def cp(k: float, n: int) -> list[float]:
    k = int(round(k))
    lo = 0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(0.975, k + 1, n - k)
    return [round(float(lo), 3), round(float(hi), 3)]


def summarise(df: pd.DataFrame) -> dict:
    n = len(df)
    r = {"n": n}
    for a, c in ARMS.items():
        k = float(df[c].sum())
        r[a] = {"correct": k, "accuracy": round(k / n, 3), "cp95": cp(k, n)}
    r["chem_plus_cellgemma_minus_chemistry_drugs"] = float(df[ARMS["chemistry_plus_cellgemma"]].sum() - df[ARMS["chemistry"]].sum())
    r["permuted_control_minus_chemistry_drugs"] = float(df[ARMS["permuted_feature_control"]].sum() - df[ARMS["chemistry"]].sum())
    r["chem_plus_cellgemma_minus_line_baseline_drugs"] = float(df[ARMS["chemistry_plus_cellgemma"]].sum() - df[ARMS["line_baseline"]].sum())
    return r


def main() -> int:
    verify_frozen.check()
    sc = next(p for p in (ROOT / "results" / "scoring_check", ROOT / "results" / "scoring") if (p / "per_drug_ridge.csv").exists())  # written by scripts/score.py after restore_gdsc.py
    cred = pd.read_csv(sc / "per_drug_ridge.csv")
    ann = pd.read_csv(OUT / "local_only" / "stage1c_annotations.csv")
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv", usecols=["inchi_key", "drug_id"])
    d = cred.merge(panel, on="inchi_key").merge(ann[["drug_id", "pathway_used", "hormone_subgroup"]], on="drug_id")
    assert len(d) == 154
    out = {"status": "EXPLORATORY; no per-group tests; group sizes shown with every number", "overall_check": summarise(d)}
    chk = {a: out["overall_check"][a]["correct"] for a in ARMS}
    assert chk == {"line_baseline": 105.0, "chemistry": 100.0, "chemistry_plus_cellgemma": 97.0, "permuted_feature_control": 97.0}, chk
    counts = d["pathway_used"].value_counts()
    d["group"] = d["pathway_used"].where(d["pathway_used"].map(counts) >= 5, POOL)
    groups = {}
    for g, sub in d.groupby("group"):
        groups[g] = summarise(sub)
    out["groups"] = dict(sorted(groups.items(), key=lambda kv: -kv[1]["n"]))
    out["pooled_group_members"] = {p: int(c) for p, c in counts.items() if c < 5}
    sub = d[d["hormone_subgroup"]]
    out["ar_or_hormone_subgroup"] = {"n": len(sub), "evaluable_at_n_ge_8": len(sub) >= 8,
                                     "summary": summarise(sub) if len(sub) >= 5 else "not reported: under 5 compounds (a per-drug outcome-derived value would be exposed)"}
    cand = []
    for g, r in groups.items():
        if r["n"] >= 10:
            cand.append({"group": g, "n": r["n"], "cg_minus_chem": r["chem_plus_cellgemma_minus_chemistry_drugs"], "perm_minus_chem": r["permuted_control_minus_chemistry_drugs"],
                         "meets_positive_rule": bool(r["chem_plus_cellgemma_minus_chemistry_drugs"] >= 3 and r["permuted_control_minus_chemistry_drugs"] <= 1)})
    out["positive_rule_groups_n_ge_10"] = cand
    out["any_group_meets_positive_rule"] = any(c["meets_positive_rule"] for c in cand) and True
    out["ar_subgroup_meets_positive_rule"] = False if len(sub) < 8 else None
    (OUT / "stage3_by_pathway.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"{'group':48s} {'n':>3s} {'base':>5s} {'chem':>5s} {'chem+CG':>8s} {'perm':>5s} {'CG-chem':>8s} {'perm-chem':>9s}")
    for g, r in out["groups"].items():
        print(f"{g[:48]:48s} {r['n']:3d} {r['line_baseline']['correct']:5.0f} {r['chemistry']['correct']:5.0f} {r['chemistry_plus_cellgemma']['correct']:8.0f} "
              f"{r['permuted_feature_control']['correct']:5.0f} {r['chem_plus_cellgemma_minus_chemistry_drugs']:+8.0f} {r['permuted_control_minus_chemistry_drugs']:+9.0f}")
    print(json.dumps({k: out[k] for k in ("positive_rule_groups_n_ge_10", "any_group_meets_positive_rule", "ar_or_hormone_subgroup", "pooled_group_members")}, indent=1))
    for g, r in out["groups"].items():
        print(g[:40], "CP95 chem", r["chemistry"]["cp95"], "chem+CG", r["chemistry_plus_cellgemma"]["cp95"], "base", r["line_baseline"]["cp95"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
