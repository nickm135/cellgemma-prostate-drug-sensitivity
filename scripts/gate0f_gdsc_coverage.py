"""Gate 0f step 1: GDSC fitted dose-response coverage for prostate lines (the feasibility gate).

Lines are selected by COSMIC ID. The 27Oct23 fitted tables carry SANGER_MODEL_ID and a cell-line
name but no COSMIC_ID column, so the model list (Cell Model Passports, same source) is used to map
SANGER_MODEL_ID -> COSMIC_ID. Candidate lines are located in the model list by name or synonym
ONCE, the resulting COSMIC IDs are printed for review, and every later step uses the IDs.

"Usable" (primary) = AUC and LN_IC50 are both non-missing. Sensitivity = also RMSE <= 0.3.
(0.3 is a common GDSC curve-quality convention; it is a sensitivity filter here, not a pre-registered rule.)
GDSC1 and GDSC2 are never pooled for a single line-by-drug comparison, because their protocols and
concentration ranges differ; the "combined" counts are over distinct drug names.

Outputs: results/gate0f/gdsc_prostate_models.csv, gdsc_coverage_per_line.csv,
gdsc_coverage_summary.json, gdsc_triple_drugs.csv
Usage (repo root, vcprostate env): python scripts/gate0f_gdsc_coverage.py
"""
from __future__ import annotations

import json
import re
import sys
from itertools import combinations
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate.xlsx_min import read_xlsx  # noqa: E402

EXT = ROOT / "data" / "external" / "gdsc"
OUT = ROOT / "results" / "gate0f"

# name patterns are used only to FIND candidate models in the model list; selection afterwards is by COSMIC ID
PATTERNS = {
    "LNCaP": r"^lncap",
    "VCaP": r"^vcap$|^vcap ",
    "PC3": r"^pc-?3$",
    "DU145": r"^du-?145$",
    "22Rv1": r"^22rv-?1$|^cwr-?22rv-?1$",
    "NCI-H660": r"h-?660|^nci-h660",
}
CORE = ["LNCaP", "VCaP", "PC3"]


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def find_models(m: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for line, pat in PATTERNS.items():
        for r in m.itertuples():
            names = [str(r.model_name)] + [x for x in str(r.synonyms).split(";") if x.strip()]
            if any(re.search(pat, x.strip().lower()) for x in names):
                rows.append({"line": line, "model_id": r.model_id, "model_name": r.model_name, "synonyms": r.synonyms,
                             "COSMIC_ID": r.COSMIC_ID, "BROAD_ID": r.BROAD_ID, "tissue": r.tissue, "cancer_type": r.cancer_type})
    return pd.DataFrame(rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    m = pd.read_csv(EXT / "model_list_20261013.csv", keep_default_na=False, low_memory=False)
    cand = find_models(m)
    cand.to_csv(OUT / "gdsc_prostate_models.csv", index=False)
    print("candidate models in the model list:\n", cand.drop(columns=["synonyms"]).to_string(index=False))
    def ids(v) -> list[int]:
        # a model can carry several COSMIC IDs separated by ';'
        return [int(float(x)) for x in str(v).split(";") if x.strip()]

    cand_ok = cand[cand["COSMIC_ID"].astype(str).str.strip() != ""].copy()
    line_of = {i: r.line for r in cand_ok.itertuples() for i in ids(r.COSMIC_ID)}
    sid_to_cosmic = {}
    for r in m.itertuples():
        hit = [i for i in ids(r.COSMIC_ID) if i in line_of]
        sid_to_cosmic[r.model_id] = hit[0] if hit else None

    per_line_rows, summary, triple = [], {"models": cand_ok[["line", "model_id", "model_name", "COSMIC_ID"]].to_dict("records")}, {}
    drugsets: dict[str, dict[str, set]] = {}
    for ds, fn in [("GDSC1", "GDSC1_fitted_dose_response_27Oct23.xlsx"), ("GDSC2", "GDSC2_fitted_dose_response_27Oct23.xlsx")]:
        g = read_xlsx(EXT / fn)
        g["COSMIC_ID"] = g["SANGER_MODEL_ID"].map(sid_to_cosmic)
        summary[f"{ds}_rows"] = int(len(g))
        summary[f"{ds}_lines_total"] = int(g["SANGER_MODEL_ID"].nunique())
        summary[f"{ds}_drugs_total_ids"] = int(g["DRUG_ID"].nunique())
        summary[f"{ds}_rows_not_in_prostate_set"] = int(g["COSMIC_ID"].isna().sum())  # expected: only the six prostate lines are mapped
        sel = g[g["COSMIC_ID"].isin(line_of)].copy()
        sel["line"] = sel["COSMIC_ID"].map(line_of)
        sel["usable"] = sel["AUC"].notna() & sel["LN_IC50"].notna()
        sel["usable_q"] = sel["usable"] & (sel["RMSE"].astype(float) <= 0.3)
        sel["dname"] = sel["DRUG_NAME"].map(norm)
        sel.to_csv(OUT / f"{ds.lower()}_prostate_rows.csv", index=False)
        drugsets[ds] = {}
        for line in PATTERNS:
            s = sel[(sel["line"] == line) & sel["usable"]]
            sq = sel[(sel["line"] == line) & sel["usable_q"]]
            drugsets[ds][line] = set(s["dname"])
            drugsets[ds][line + "|q"] = set(sq["dname"])
            dup = int(s.duplicated(["DRUG_ID"]).sum())
            per_line_rows.append({"dataset": ds, "line": line, "models_found": int((cand_ok["line"] == line).sum()),
                                  "rows": int((sel["line"] == line).sum()), "drugs_usable": len(set(s["dname"])),
                                  "drugs_usable_rmse_le_0.3": len(set(sq["dname"])), "duplicate_drug_id_rows": dup})
    pl = pd.DataFrame(per_line_rows)
    pl.to_csv(OUT / "gdsc_coverage_per_line.csv", index=False)
    print("\nper line:\n", pl.to_string(index=False))

    def inter(ds: str, lines: list[str], q: bool = False) -> set:
        sets = [drugsets[ds][l + ("|q" if q else "")] for l in lines]
        return set.intersection(*sets) if sets else set()

    res = {}
    for lines in [CORE, CORE + ["DU145"], CORE + ["DU145", "22Rv1"], CORE + ["DU145", "22Rv1", "NCI-H660"]]:
        key = "+".join(lines)
        res[key] = {}
        for ds in ("GDSC1", "GDSC2"):
            res[key][ds] = len(inter(ds, lines))
            res[key][ds + "_rmse_le_0.3"] = len(inter(ds, lines, q=True))
        res[key]["union_names_either_dataset"] = len(inter("GDSC1", lines) | inter("GDSC2", lines))
        res[key]["names_complete_in_both_datasets"] = len(inter("GDSC1", lines) & inter("GDSC2", lines))
    summary["triple_and_extended_coverage"] = res
    pairs = {}
    for a, b in combinations(PATTERNS, 2):
        pairs[f"{a}+{b}"] = {ds: len(drugsets[ds][a] & drugsets[ds][b]) for ds in ("GDSC1", "GDSC2")}
    summary["pairwise_coverage"] = pairs
    print("\ncoverage:\n", json.dumps(res, indent=2))
    print("\npairs:\n", json.dumps(pairs, indent=2))

    rows = []
    for ds in ("GDSC1", "GDSC2"):
        for d in sorted(inter(ds, CORE)):
            rows.append({"dataset": ds, "drug_norm": d})
    pd.DataFrame(rows).to_csv(OUT / "gdsc_triple_drugs.csv", index=False)
    (OUT / "gdsc_coverage_summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    print("\nrows/lines/drugs:", {k: v for k, v in summary.items() if k.startswith("GDSC")})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
