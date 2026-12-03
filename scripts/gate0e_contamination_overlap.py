"""Gate 0e: compound-level overlap between GSE306429 PC3 and CellGemma fine-tuning corpora we can check offline.

Checks only what is archived locally:
  - LINCS L1000 (GSE92742 + GSE70138) PC3 signatures, from results/gate0b/prostate_compounds_union.csv
  - EmeraldBay drug list, from data/provenance/emeraldbay/drug_metadata.parquet (27 drugs; no prostate line)
Names are matched after lower-casing and stripping non-alphanumerics, so salts and synonyms are
NOT resolved: the overlap is a lower bound, and the unmatched names are written out for review.

Outputs: results/gate0e/gse306429_pc3_lincs_overlap.csv, gse306429_contamination_overlap.json
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "gate0e"


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def main() -> int:
    pc3 = pd.read_csv(OUT / "gse306429_pc3.csv", keep_default_na=False)
    comps = sorted({c for c in pc3["compound_name"].astype(str) if "dmso" not in c.lower()})
    lincs = pd.read_csv(ROOT / "results" / "gate0b" / "prostate_compounds_union.csv", keep_default_na=False)
    lincs["key"] = lincs["pert_iname"].map(norm)
    l_pc3 = lincs[(pd.to_numeric(lincs["phase1_PC3"], errors="coerce").fillna(0) > 0) | (pd.to_numeric(lincs["phase2_PC3"], errors="coerce").fillna(0) > 0)]
    l_key = dict(zip(l_pc3["key"], l_pc3["pert_iname"]))
    l_all = dict(zip(lincs["key"], lincs["pert_iname"]))
    eb = pd.read_parquet(ROOT / "data" / "provenance" / "emeraldbay" / "drug_metadata.parquet")
    eb_key = {norm(d): d for d in eb["drug"]}
    rows = []
    for c in comps:
        k = norm(c)
        rows.append({"compound": c, "in_lincs_pc3": k in l_key, "in_lincs_any_prostate_line": k in l_all, "in_emeraldbay": k in eb_key})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "gse306429_pc3_lincs_overlap.csv", index=False)
    summ = {
        "gse306429_pc3_compounds_non_dmso": len(comps),
        "lincs_pc3_compounds_in_union_table": int(len(l_pc3)),
        "overlap_lincs_pc3": int(df["in_lincs_pc3"].sum()),
        "overlap_lincs_any_of_vcap_pc3_lncap": int(df["in_lincs_any_prostate_line"].sum()),
        "overlap_emeraldbay": int(df["in_emeraldbay"].sum()),
        "emeraldbay_overlap_names": df.loc[df["in_emeraldbay"], "compound"].tolist(),
        "not_in_lincs_pc3": df.loc[~df["in_lincs_pc3"], "compound"].tolist(),
        "match_rule": "lower-case alphanumerics only; salts and synonyms not resolved, so overlap is a lower bound",
    }
    (OUT / "gse306429_contamination_overlap.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    print(json.dumps(summ, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
