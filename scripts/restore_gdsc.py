"""Rebuild the GDSC-derived frozen inputs locally from a downloaded GDSC2 file and the released skeletons.

Why: the GDSC data are published by the Wellcome Sanger Institute under CC BY-NC-ND 4.0 (attribute Genome Research
Limited), so this repository does not redistribute fitted values, outcome signs, or any table from which they can be read.
Released (study/released/): the 154-compound panel without its fitted-AUC columns, and the fold assignments.

This script (1) takes the three fitted AUC columns from the GDSC2 file you downloaded (scripts/fetch_gdsc.py), writing
study/frozen/primary_panel.csv, which must match its frozen SHA-256; (2) recomputes the outcome-derived columns of
study/frozen/baseline_predictions.csv (signed AUC difference, line prior, chemistry-only prediction and credits) with the
frozen folds and scoring code. Both files stay on your machine and are git-ignored.

Usage (repo root): python scripts/restore_gdsc.py [--gdsc <xlsx>] [--out study/frozen]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from vcprostate import scoring as sc  # noqa: E402
from vcprostate.xlsx_min import read_xlsx  # noqa: E402

REL = ROOT / "study" / "released"
LINES = {"auc_PC-3": "PC-3", "auc_VCaP": "VCaP", "auc_LNCaP-Clone-FGC": "LNCaP-Clone-FGC"}  # column -> GDSC CELL_LINE_NAME


def read_rows(path: Path) -> tuple[list[str], list[list[str]]]:
    with open(path, newline="", encoding="utf-8") as f:
        r = list(csv.reader(f))
    return r[0], r[1:]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frozen_sums() -> dict[str, str]:
    out = {}
    for line in (ROOT / "study" / "frozen" / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if line.strip():
            d, n = line.split(None, 1)
            out[n.strip()] = d
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gdsc", default=str(ROOT / "data" / "external" / "gdsc" / "GDSC2_fitted_dose_response_27Oct23.xlsx"))
    ap.add_argument("--out", default=str(ROOT / "study" / "frozen"))
    a = ap.parse_args()
    out = Path(a.out)
    sums = frozen_sums()

    g = read_xlsx(a.gdsc)
    auc: dict[str, dict[int, float]] = {}
    for col, line in LINES.items():
        s = g[g["CELL_LINE_NAME"] == line]
        assert not s.duplicated("DRUG_ID").any(), f"duplicate drug rows for {line}"
        auc[col] = {int(d): float(v) for d, v in zip(s["DRUG_ID"], s["AUC"])}

    h, rows = read_rows(REL / "primary_panel.skeleton.csv")
    i_drug, i_at = h.index("drug_id"), h.index("common_library_uM") + 1
    cols = list(LINES)
    body = []
    for r in rows:
        d = int(r[i_drug])
        body.append(r[:i_at] + [repr(auc[c][d]) for c in cols] + r[i_at:])  # KeyError = wrong GDSC release
    with open(out / "primary_panel.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(h[:i_at] + cols + h[i_at:])
        w.writerows(body)
    if sha(out / "primary_panel.csv") != sums["primary_panel.csv"]:
        print("restored primary_panel.csv does not match its frozen SHA-256: the downloaded file is not the study's release", file=sys.stderr)
        return 1

    # outcome-derived columns of the frozen baseline file, recomputed with the frozen folds and scoring code
    panel = pd.read_csv(out / "primary_panel.csv")
    bh, brows = read_rows(REL / "baseline_predictions.skeleton.csv")
    base = pd.DataFrame(brows, columns=bh)
    assert list(base["inchi_key"]) == list(panel["inchi_key"]), "skeleton and panel order differ"
    base["fold"] = base["fold"].astype(float)
    y = (panel["auc_PC-3"] - panel["auc_VCaP"]).to_numpy()
    fz = sc.load_frozen()
    chem, groups = fz.fold_features(panel)
    preds, prior, _ = sc.predict_oof({"chemistry": [chem]}, y, base["fold"].to_numpy().astype(int), groups)
    res = pd.DataFrame({
        "inchi_key": base["inchi_key"], "drug_name": base["drug_name"], "scaffold": base["scaffold"],
        "auc_difference": y, "fold": base["fold"], "line_prior": prior, "chemistry": preds["chemistry"],
        "chemistry_credit": sc.credit(y, preds["chemistry"]), "line_prior_credit": sc.credit(y, prior),
    })
    res.to_csv(out / "baseline_predictions.csv", index=False, lineterminator="\n")
    n_pc3, n_vcap, n_tie = int((y < 0).sum()), int((y > 0).sum()), int((y == 0).sum())
    print(f"restored {len(res)} compounds: PC-3 more sensitive {n_pc3}, VCaP {n_vcap}, ties {n_tie}; "
          f"line prior {int(res.line_prior_credit.sum())}, chemistry {int(res.chemistry_credit.sum())} correct")
    same = sha(out / "baseline_predictions.csv") == sums["baseline_predictions.csv"]
    print("baseline_predictions.csv:", "byte-identical to the frozen file" if same else "recomputed; bytes differ from the frozen file (see numeric check below)")
    return 0 if (n_pc3, n_vcap, n_tie) == (49, 105, 0) and int(res.line_prior_credit.sum()) == 105 and int(res.chemistry_credit.sum()) == 100 else 1


if __name__ == "__main__":
    sys.exit(main())
