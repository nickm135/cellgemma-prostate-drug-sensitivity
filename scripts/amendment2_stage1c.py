"""Amendment 2026-12-17 (PROJECT.md section 18), Stage 1c: GDSC2 target and pathway annotations of the 154 panel compounds.

Descriptive only; nothing is fitted or tested. Reads the pinned GDSC2 workbook (SHA-256 checked against
data/provenance/gdsc_cmp/MANIFEST.json) and the frozen panel, joins on drug_id, and reports label coverage, the distinct
pathways with counts, the number of distinct target strings, and the AR-pathway / hormone-signalling subgroup defined in
section 18.2, plus gate G1c. Output: results/amendment_2026-12-17/stage1c_annotations.json (aggregates) and local_only/stage1c_annotations.csv (per drug, not released).
Requires the GDSC2 workbook from scripts/fetch_gdsc.py and the restored study/frozen/primary_panel.csv (scripts/restore_gdsc.py).
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

from vcprostate.xlsx_min import read_xlsx  # noqa: E402

OUT = ROOT / "results" / "amendment_2026-12-17"
LOCAL = OUT / "local_only"  # per-drug annotation table: GDSC-derived, git-ignored, regenerated locally
WORKBOOK = ROOT / "data" / "external" / "gdsc" / "GDSC2_fitted_dose_response_27Oct23.xlsx"
EXPECTED_SHA = "0e99120a14a003dcbd3c27c020f1cfd35e38ee091067a2406f66c0d4dbc1c899"
HORMONE_PATHWAY = "Hormone-related"
HORMONE_TOKENS = {"AR", "ESR1", "ESR2", "PGR", "NR3C1", "CYP17A1", "CYP19A1", "SRD5A1", "SRD5A2"}
TOKEN = re.compile(r"[A-Za-z0-9\-]+")


def main() -> int:
    verify_frozen.check()
    OUT.mkdir(parents=True, exist_ok=True)
    LOCAL.mkdir(parents=True, exist_ok=True)
    sha = hashlib.sha256(WORKBOOK.read_bytes()).hexdigest()
    assert sha == EXPECTED_SHA, sha
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv")
    g = read_xlsx(WORKBOOK)
    cols = ["DRUG_ID", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME"]
    ann = g[cols].drop_duplicates()
    # one annotation row per drug id expected
    dup = ann.groupby("DRUG_ID").size()
    ann = ann.assign(DRUG_ID=ann["DRUG_ID"].astype(int))
    m = panel[["drug_id", "drug_name", "pathway"]].merge(ann, left_on="drug_id", right_on="DRUG_ID", how="left")
    n = len(panel)
    out = {"workbook_sha256": sha, "n_panel": n, "rows_after_join": len(m),
           "drug_ids_with_more_than_one_annotation_row_in_workbook": int((dup > 1).sum())}
    # consistency of the frozen panel pathway with the workbook pathway
    both = m.dropna(subset=["pathway", "PATHWAY_NAME"])
    out["frozen_panel_pathway_equals_workbook_pathway"] = int((both["pathway"] == both["PATHWAY_NAME"]).sum())
    out["frozen_panel_pathway_non_missing"] = int(panel["pathway"].notna().sum())
    m = m.drop_duplicates("drug_id")
    assert len(m) == n
    path = m["PATHWAY_NAME"].where(m["PATHWAY_NAME"].notna(), m["pathway"])
    tgt = m["PUTATIVE_TARGET"]
    out["with_pathway_label"] = int(path.notna().sum())
    out["with_putative_target"] = int(tgt.notna().sum())
    vc = path.fillna("(missing)").value_counts()
    out["distinct_pathways"] = int((vc.index != "(missing)").sum())
    out["pathway_counts"] = {k: int(v) for k, v in vc.items()}
    out["pathways_with_10_or_more"] = int(((vc >= 10) & (vc.index != "(missing)")).sum())
    out["pathways_with_fewer_than_5"] = int(((vc < 5) & (vc.index != "(missing)")).sum())
    out["distinct_target_strings"] = int(tgt.dropna().nunique())
    toks = tgt.fillna("").map(lambda s: set(TOKEN.findall(s)))
    hormone = (path == HORMONE_PATHWAY) | toks.map(lambda t: bool(t & HORMONE_TOKENS))
    out["ar_or_hormone_compounds"] = int(hormone.sum())
    out["ar_or_hormone_pathway_labels"] = sorted(set(path[hormone.values].dropna()))  # drug names and target strings stay local
    out["gate_G1c"] = {"labelled_at_least_123": out["with_pathway_label"] >= 123, "pathways_with_10_or_more_at_least_3": out["pathways_with_10_or_more"] >= 3}
    out["gate_G1c"]["passes"] = all(out["gate_G1c"].values())
    (OUT / "stage1c_annotations.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    m.assign(pathway_used=path, hormone_subgroup=hormone.values)[["drug_id", "drug_name", "pathway_used", "PUTATIVE_TARGET", "hormone_subgroup"]].to_csv(
        LOCAL / "stage1c_annotations.csv", index=False, lineterminator="\n")
    print(json.dumps({k: v for k, v in out.items() if k != "ar_or_hormone_list"}, indent=2, ensure_ascii=False))
    print("AR/hormone pathway labels:", out["ar_or_hormone_pathway_labels"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
