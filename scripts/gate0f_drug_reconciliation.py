"""Gate 0f step 3: can GDSC drugs be reconciled with GSE306429 and LINCS compounds?

Only names are available: the GDSC fitted tables carry DRUG_NAME and DRUG_ID but no PubChem CID,
InChIKey or synonyms; GSE306429 gives compound names only; LINCS gives pert_iname and BRD ID.
So reconciliation is by name, in two tiers:
  clean    : identical after lower-casing and removing non-alphanumerics
  probable : identical only after also removing salt / formulation words (hydrochloride, malate, ...)
Neither tier resolves true synonyms (rapamycin vs sirolimus), so both are lower bounds, and
'probable' should be checked against an identifier source before use.

GDSC universe = drugs with usable AUC in LNCaP, VCaP and PC3 (per dataset), from gate0f_gdsc_coverage.py output.
Outputs: results/gate0f/drug_reconciliation.csv, drug_reconciliation_summary.json
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "gate0f"
SALTS = r"\b(dihydrochloride|trihydrochloride|hydrochloride|hcl|mesylate|methanesulfonate|malate|ditosylate|tosylate|maleate|citrate|phosphate|sulfate|sulphate|sodium|besylate|fumarate|tartrate|succinate|acetate|bromide|hydrobromide|monohydrate|hydrate|free base|salt)\b"


def clean_key(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def probable_key(s: str) -> str:
    x = re.sub(r"\([^)]*\)", " ", str(s).lower())
    x = re.sub(SALTS, " ", x)
    return re.sub(r"[^a-z0-9]", "", x)


def tier(name: str, ref_clean: set[str], ref_prob: set[str]) -> str:
    if clean_key(name) in ref_clean:
        return "clean"
    if probable_key(name) in ref_prob:
        return "probable"
    return "none"


def main() -> int:
    core = ["LNCaP", "VCaP", "PC3"]
    gd = {}
    for ds in ("GDSC1", "GDSC2"):
        d = pd.read_csv(OUT / f"{ds.lower()}_prostate_rows.csv", keep_default_na=False, low_memory=False)
        d = d[d["usable"].astype(str) == "True"]
        sets = [set(d.loc[d["line"] == l, "DRUG_NAME"]) for l in core]
        gd[ds] = set.intersection(*sets)
    # names that appear under several DRUG_IDs within a dataset
    all_names = sorted(gd["GDSC1"] | gd["GDSC2"])

    g306 = pd.read_csv(ROOT / "results" / "gate0e" / "gse306429_pc3.csv", keep_default_na=False)
    g306 = sorted({c for c in g306["compound_name"].astype(str) if "dmso" not in c.lower()})
    lincs = pd.read_csv(ROOT / "results" / "gate0b" / "prostate_compounds_union.csv", keep_default_na=False)
    for c in ("phase1_PC3", "phase2_PC3", "phase1_VCAP", "phase2_LNCAP"):
        lincs[c] = pd.to_numeric(lincs[c], errors="coerce").fillna(0)
    l_pc3 = sorted(set(lincs.loc[(lincs.phase1_PC3 > 0) | (lincs.phase2_PC3 > 0), "pert_iname"]))
    l_any = sorted(set(lincs["pert_iname"]))

    refs = {}
    for label, names in [("GSE306429_PC3", g306), ("LINCS_PC3", l_pc3), ("LINCS_any_prostate_line", l_any)]:
        refs[label] = ({clean_key(n) for n in names}, {probable_key(n) for n in names})

    rows = []
    for n in all_names:
        r = {"gdsc_drug": n, "in_GDSC1_triple": n in gd["GDSC1"], "in_GDSC2_triple": n in gd["GDSC2"]}
        for label, (rc, rp) in refs.items():
            r[label] = tier(n, rc, rp)
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "drug_reconciliation.csv", index=False)

    def counts(mask, col):
        s = df.loc[mask, col].value_counts().to_dict()
        return {"clean": int(s.get("clean", 0)), "probable": int(s.get("probable", 0)), "none": int(s.get("none", 0)), "n": int(mask.sum())}

    summ = {"gdsc_triple_names": {"GDSC1": len(gd["GDSC1"]), "GDSC2": len(gd["GDSC2"]), "union": len(all_names)},
            "n_GSE306429_PC3_compounds": len(g306), "n_LINCS_PC3_compounds": len(l_pc3), "n_LINCS_prostate_union_compounds": len(l_any),
            "id_fields_available": {"GDSC fitted": ["DRUG_ID", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME"], "GSE306429": ["compound_name"], "LINCS": ["pert_id (BRD)", "pert_iname"]}}
    for label in refs:
        summ[label] = {"GDSC1": counts(df["in_GDSC1_triple"], label), "GDSC2": counts(df["in_GDSC2_triple"], label), "union": counts(df["gdsc_drug"].notna(), label)}
    both = (df["GSE306429_PC3"] != "none") & (df["LINCS_PC3"] != "none")
    summ["in_GDSC_triple_and_GSE306429_and_LINCS_PC3"] = int(both.sum())
    summ["GSE306429_matches"] = df.loc[df["GSE306429_PC3"] != "none", ["gdsc_drug", "GSE306429_PC3", "LINCS_PC3", "in_GDSC1_triple", "in_GDSC2_triple"]].to_dict("records")
    (OUT / "drug_reconciliation_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summ.items() if k != "GSE306429_matches"}, indent=2))
    print("\nGSE306429 matches:\n", pd.DataFrame(summ["GSE306429_matches"]).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
