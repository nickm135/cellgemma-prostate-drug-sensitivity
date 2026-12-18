"""Amendment 2026-12-17 (PROJECT.md section 18.6), Stage 4: SCOPE ONLY for LNCaP, 22Rv1, DU145. Nothing is generated, no baseline is built.

(i) Phase I vehicle-control (ctl_vehicle, 24 h) signatures and instances per line, in the 19 shared Phase I projects of
study/frozen/lincs_controls.csv, from the archived Phase I sig_info (the same file build_baseline.py reads). This is a metadata inventory;
the presence of those instances in the LINCS 2020 beta Level 3 control matrix was not re-checked here (that needs a range read).
Inputs not stored in the repository: the archived Phase I and Phase II sig_info tables (GEO GSE92742 and GSE70138; URLs and SHA-256 in data/provenance/lincs/*/MANIFEST.json).
(ii) Compounds of the 154 with a GDSC2 fitted AUC in the line (same join as restore_gdsc.py). Usable: controls in >= 5 of 19 projects
and AUC for >= 100 of 154. Runtime estimate for the best-covered usable line from the recorded panel throughput.
Output: results/amendment_2026-12-17/stage4_scope.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

from vcprostate.xlsx_min import read_xlsx  # noqa: E402

OUT = ROOT / "results" / "amendment_2026-12-17"
LINES = {"LNCaP": {"lincs": "LNCAP", "gdsc": "LNCaP-Clone-FGC"}, "22Rv1": {"lincs": "22RV1", "gdsc": "22RV1"}, "DU145": {"lincs": "DU145", "gdsc": "DU-145"}}
PANEL_GENERATIONS, PANEL_SECONDS = 2360, 49424


def main() -> int:
    verify_frozen.check()
    proj = sorted(set(pd.read_csv(ROOT / "study" / "frozen" / "lincs_controls.csv").query("phase == 1").groupby("project").cell_id.nunique().pipe(lambda s: s[s == 2]).index))
    assert len(proj) == 19, proj
    sig = pd.read_csv(ROOT / "data" / "provenance" / "lincs" / "phase1_GSE92742" / "GSE92742_Broad_LINCS_sig_info.txt.gz", sep="\t", low_memory=False)
    sig = sig[(sig.pert_type == "ctl_vehicle") & (sig.pert_itime == "24 h")].assign(project=lambda d: d.sig_id.str.split("_").str[0])
    allcells = sorted(sig.cell_id.unique())
    g = read_xlsx(ROOT / "data" / "external" / "gdsc" / "GDSC2_fitted_dose_response_27Oct23.xlsx")
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv", usecols=["drug_id", "common_library_uM"])
    names = sorted(n for n in g.CELL_LINE_NAME.unique() if any(k in n.upper().replace("-", "") for k in ("LNCAP", "22RV1", "DU145", "PC3", "VCAP")))
    out = {"phase1_ctl_vehicle_cell_ids_matching": [c for c in allcells if any(k in c for k in ("LNCAP", "22RV", "DU145", "PC3", "VCAP"))],
           "gdsc2_cell_line_names_matching": names, "lines": {}}
    for line, m in LINES.items():
        s = sig[sig.cell_id == m["lincs"]]
        inproj = s[s.project.isin(proj)]
        n_inst = int(sum(len(str(x).split("|")) for x in inproj.distil_id))
        a = g[g.CELL_LINE_NAME == m["gdsc"]].drop_duplicates("DRUG_ID")
        have = panel[panel.drug_id.isin(a.DRUG_ID.astype(int))]
        gens = int(sum(len(str(v).split("|")) for v in have.common_library_uM))
        out["lines"][line] = {"lincs_cell_id": m["lincs"], "ctl_signatures_all_phase1_24h": int(len(s)), "projects_of_19_with_controls": int(inproj.project.nunique()),
                              "ctl_signatures_in_19_projects": int(len(inproj)), "ctl_instances_in_19_projects": n_inst,
                              "gdsc_cell_line_name": m["gdsc"], "compounds_of_154_with_auc": int(len(have)),
                              "line_generations_for_usable_compounds": gens}
        o = out["lines"][line]
        o["usable"] = bool(o["projects_of_19_with_controls"] >= 5 and o["compounds_of_154_with_auc"] >= 100)
    use = [(k, v) for k, v in out["lines"].items() if v["usable"]]
    if use:
        best = max(use, key=lambda kv: (kv[1]["compounds_of_154_with_auc"], kv[1]["projects_of_19_with_controls"]))
        gens = best[1]["line_generations_for_usable_compounds"]
        s_each = PANEL_SECONDS / PANEL_GENERATIONS
        out["best_covered_usable_line"] = {"line": best[0], "generations": gens, "seconds_per_generation_panel": round(s_each, 2),
                                           "estimated_hours": round(gens * s_each / 3600, 2), "note": "one RTX 4090, batch 28, same pipeline; excludes setup, baseline build and scoring; no model was run"}
    else:
        out["best_covered_usable_line"] = None
    ctl = pd.read_csv(ROOT / "study" / "frozen" / "lincs_controls.csv")
    out["frozen_inventory_other_phases"] = ctl[(ctl.cell_id == "LNCAP")].to_dict("records")
    out["note"] = "22Rv1 GDSC name was first mistyped (22Rv1 vs 22RV1), giving 0 AUC; corrected before reporting."
    p2 = pd.read_csv(ROOT / "data" / "provenance" / "lincs" / "phase2_GSE70138" / "GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz", sep="\t", low_memory=False)
    c2, t2 = p2[p2.pert_type.astype(str).str.startswith("ctl_vehicle")], p2[p2.pert_type == "trt_cp"]
    out["phase2_check_added_after_the_fact"] = {"note": "Read-only metadata check beyond the wording of 18.6, so that no line is reported as having no controls when Phase II has some.",
        "ctl_vehicle_signatures": {l: int((c2.cell_id == l).sum()) for l in ("LNCAP", "22RV1", "DU145")},
        "ctl_vehicle_projects_LNCAP": sorted(set(c2[c2.cell_id == "LNCAP"].sig_id.str.split("_").str[0])),
        "trt_cp_signatures": {l: int((t2.cell_id == l).sum()) for l in ("LNCAP", "22RV1", "DU145")}}
    out["hypothetical_not_meeting_the_usable_rule"] = {"line": "LNCaP", "generations": out["lines"]["LNCaP"]["line_generations_for_usable_compounds"],
        "hours_at_panel_rate": round(out["lines"]["LNCaP"]["line_generations_for_usable_compounds"] * PANEL_SECONDS / PANEL_GENERATIONS / 3600, 1),
        "caveat": "single Phase II project, so the equal-weight 19-project baseline recipe cannot be applied; not usable under 18.6"}
    (OUT / "stage4_scope.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
