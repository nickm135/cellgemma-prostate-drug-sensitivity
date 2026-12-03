"""Sampling-variance check, step 0 (PROJECT.md Section 17.1): choose the 10 compounds from data availability only.

Rule, fixed before any output of the check exists: panel compounds whose frozen common library grid contains 10 uM
(|dose - 10| < 1e-6) and that have measured LINCS Phase I 24 h instances in both PC3 and VCAP at 10 uM (from
results/positive_control/measured_features.json). Rank by the number of matched measured instances (PC3 + VCAP) at 10 uM,
descending; ties by lowest InChIKey; take 10. The panel's AUC columns are never read here.
Output: results/variance_check/selection.json. Usage (repo root, vcprostate env).
"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "variance_check"
DOSE = 10.0


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv", usecols=["drug_id", "drug_name", "inchi_key", "common_library_uM"])
    meas = json.loads((ROOT / "results" / "positive_control" / "measured_features.json").read_text(encoding="utf-8"))
    cand = []
    for c in meas["compounds"]:
        if "doses_uM" not in c:
            continue
        row = panel[panel.inchi_key == c["inchi_key"]].iloc[0]
        grid = [float(x) for x in row.common_library_uM.split("|")]
        on_grid = [g for g in grid if abs(g - DOSE) < 1e-6]
        inst = c["instances"].get(str(DOSE))
        if on_grid and inst:
            cand.append({"inchi_key": c["inchi_key"], "drug_name": row.drug_name, "drug_id": int(row.drug_id), "dose_uM": on_grid[0],
                         "n_grid_doses": len(grid), "lincs_instances_PC3": inst["PC3"], "lincs_instances_VCAP": inst["VCAP"],
                         "n_matched": inst["PC3"] + inst["VCAP"]})
    cand.sort(key=lambda r: (-r["n_matched"], r["inchi_key"]))
    chosen = cand[:10]
    rep = {"rule": __doc__.split("Rule, fixed before any output of the check exists:")[1].split("Output:")[0].strip(), "dose_uM": DOSE,
           "n_candidates": len(cand), "chosen": chosen, "not_chosen": cand[10:]}
    (OUT / "selection.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    for r in cand:
        print("CHOSEN " if r in chosen else "       ", r["drug_name"], r["inchi_key"], r["n_matched"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
