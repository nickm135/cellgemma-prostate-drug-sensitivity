"""Pilot step 1: choose the pilot compound and concentration on data availability only.

Rule (PROJECT.md Section 4): among panel compounds with LINCS Phase I 24 h compound signatures in
BOTH PC3 and VCAP at the same LINCS concentration, in a project that also holds 24 h DMSO controls
for both lines (the 19 shared projects in study/frozen/lincs_controls.csv), take the one with the
most matched treated profiles (distil IDs); ties go to the lowest InChIKey.

Deliberately reads ONLY the structure columns of the panel. The AUC columns are never loaded, so the
choice cannot depend on the GDSC outcome.

Outputs: results/pilot/pilot_candidates.csv, results/pilot/pilot_selection.json
Usage (repo root, vcprostate env): python scripts/pilot_select.py
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "study" / "frozen"
LINCS = ROOT / "data" / "provenance" / "lincs" / "phase1_GSE92742"
OUT = ROOT / "results" / "pilot"
PANEL_COLS = ["drug_id", "drug_name", "inchi_key", "common_library_uM"]  # no AUC columns


def key(s: str) -> str:
    return str(s).replace("InChIKey=", "").strip()


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(FROZEN / "primary_panel.csv", usecols=PANEL_COLS)
    ctl = pd.read_csv(FROZEN / "lincs_controls.csv")
    shared = sorted(set(ctl[(ctl.phase == 1) & (ctl.cell_id == "PC3")].project) & set(ctl[(ctl.phase == 1) & (ctl.cell_id == "VCAP")].project))
    pert = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_pert_info.txt.gz", sep="\t", low_memory=False)
    pert["inchi_key"] = pert["inchi_key"].map(key)
    pm = panel.merge(pert[["pert_id", "pert_iname", "inchi_key"]], on="inchi_key", how="left")
    mapped = pm.dropna(subset=["pert_id"])
    sig = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_sig_info.txt.gz", sep="\t", low_memory=False)
    sig = sig[(sig.pert_type == "trt_cp") & sig.cell_id.isin(["PC3", "VCAP"]) & (sig.pert_itime == "24 h")].copy()
    sig["project"] = sig.sig_id.str.split("_").str[0]
    sig = sig[sig.project.isin(shared)]
    sig["n_profiles"] = sig.distil_id.astype(str).str.count(r"\|") + 1
    j = sig.merge(mapped[["pert_id", "inchi_key", "drug_name"]], on="pert_id")
    g = j.pivot_table(index=["inchi_key", "drug_name", "project", "pert_idose"], columns="cell_id", values="n_profiles", aggfunc="sum").dropna()
    g["matched_profiles"] = g["PC3"] + g["VCAP"]
    g = g.reset_index().sort_values(["matched_profiles", "inchi_key"], ascending=[False, True])
    g.to_csv(OUT / "pilot_candidates.csv", index=False)
    top = g.iloc[0]
    sel = {
        "rule": "most matched treated profiles in PC3 and VCAP at one LINCS concentration, 24 h, shared Phase I project; ties lowest InChIKey",
        "panel_compounds": int(len(panel)),
        "panel_compounds_with_lincs_pert_id": int(mapped.inchi_key.nunique()),
        "compounds_with_matched_pc3_vcap_24h_in_shared_project": int(g.inchi_key.nunique()),
        "shared_phase1_projects": shared,
        "selected": {k: (v if isinstance(v, str) else float(v)) for k, v in top.to_dict().items()},
        "auc_columns_loaded": False,
    }
    (OUT / "pilot_selection.json").write_text(json.dumps(sel, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in sel.items() if k != "shared_phase1_projects"}, indent=2))
    print(g.head(12).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
