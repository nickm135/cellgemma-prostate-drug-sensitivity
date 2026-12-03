"""Gate 0f step 1 details: prostate-relevant drugs in GDSC, dose ranges, AUC spread, and a baseline diagnostic.

Reads results/gate0f/gdsc{1,2}_prostate_rows.csv written by gate0f_gdsc_coverage.py. No CellGemma
or expression data is involved. The baseline diagnostic is a feasibility check on GDSC alone:
for each drug measured in all lines of a set, does the line that is "generally most sensitive to
OTHER drugs" (lowest mean AUC over all other drugs) turn out to be the most sensitive line for this drug?
Chance is 1 / number of lines. Lower AUC = more sensitive.

Outputs: results/gate0f/gdsc_details.json, gdsc_named_drugs.csv
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "gate0f"
NAMED = ["enzalutamide", "abiraterone", "bicalutamide", "flutamide", "apalutamide", "darolutamide", "docetaxel",
         "cabazitaxel", "olaparib", "rucaparib", "veliparib", "talazoparib", "cisplatin", "paclitaxel"]
SETS = {"core3": ["LNCaP", "VCaP", "PC3"], "core3+DU145+22Rv1": ["LNCaP", "VCaP", "PC3", "DU145", "22Rv1"]}


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def main() -> int:
    res, named_rows = {}, []
    for ds in ("GDSC1", "GDSC2"):
        d = pd.read_csv(OUT / f"{ds.lower()}_prostate_rows.csv", keep_default_na=False, low_memory=False)
        for c in ("AUC", "LN_IC50", "RMSE", "MIN_CONC", "MAX_CONC", "Z_SCORE"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
        d = d[d["usable"].astype(str) == "True"]
        r = {}
        for n in NAMED:
            hit = d[d["dname"].str.contains(norm(n))]
            if len(hit):
                for (dn, line), g in hit.groupby(["DRUG_NAME", "line"]):
                    named_rows.append({"dataset": ds, "drug": dn, "line": line, "AUC": round(float(g["AUC"].iloc[0]), 3),
                                       "LN_IC50": round(float(g["LN_IC50"].iloc[0]), 2), "MAX_CONC_uM": float(g["MAX_CONC"].iloc[0])})
        r["named_drugs_present"] = sorted({row["drug"] for row in named_rows if row["dataset"] == ds})
        for sname, lines in SETS.items():
            sub = d[d["line"].isin(lines)]
            piv = sub.pivot_table(index="dname", columns="line", values="AUC", aggfunc="first")
            piv = piv.dropna(subset=lines)
            r[sname] = {"drugs": int(len(piv))}
            mc = sub[sub["dname"].isin(piv.index)].groupby("dname")["MAX_CONC"].first()
            r[sname]["max_conc_uM_quantiles"] = {str(q): float(mc.quantile(q)) for q in (0, 0.25, 0.5, 0.75, 1)}
            spread = (piv.max(axis=1) - piv.min(axis=1))
            r[sname]["auc_spread_across_lines_quantiles"] = {str(q): round(float(spread.quantile(q)), 3) for q in (0.1, 0.25, 0.5, 0.75, 0.9)}
            r[sname]["auc_overall_quantiles"] = {str(q): round(float(piv.stack().quantile(q)), 3) for q in (0.1, 0.5, 0.9)}
            # baseline: most sensitive line on average over all OTHER drugs
            tot = piv.sum(axis=0)
            hits = 0
            for drug in piv.index:
                other = (tot - piv.loc[drug]) / (len(piv) - 1)
                pick = other.idxmin()
                hits += int(piv.loc[drug].idxmin() == pick)
            r[sname]["baseline_picks_true_most_sensitive_line"] = {"hits": hits, "of": int(len(piv)), "fraction": round(hits / len(piv), 3),
                                                                    "chance": round(1 / len(lines), 3), "baseline_line": str((tot / len(piv)).idxmin())}
            # same, drugs with a real spread only (top half by spread), to see if it is just noise
            big = spread[spread >= spread.median()].index
            hb = sum(int(piv.loc[x].idxmin() == ((tot - piv.loc[x]) / (len(piv) - 1)).idxmin()) for x in big)
            r[sname]["baseline_hits_in_top_half_by_spread"] = {"hits": int(hb), "of": int(len(big)), "fraction": round(hb / len(big), 3)}
        res[ds] = r
    pd.DataFrame(named_rows).to_csv(OUT / "gdsc_named_drugs.csv", index=False)
    (OUT / "gdsc_details.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))
    nd = pd.DataFrame(named_rows)
    if len(nd):
        print(nd.pivot_table(index=["dataset", "drug"], columns="line", values="AUC").round(2).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
