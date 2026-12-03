"""Assemble per-compound checkpoints (results/panel/compounds/*.npz) into decoded_lfc.csv, the file format the
frozen `read_features` expects: inchi_key, cell_line (PC-3, VCaP), dose_uM and one column per gene; one row
per compound, line and concentration. Only compounds with a finished checkpoint are written; the missing ones
are listed in results/panel/assembly_report.json (never filled in).

Usage (repo root, vcprostate env): python scripts/assemble_decoded_lfc.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PANEL_DIR = ROOT / "results" / "panel"


def main() -> int:
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv", usecols=["inchi_key", "drug_name", "common_library_uM"])
    genes = [str(g) for g in np.load(ROOT / "results" / "baseline" / "control_baseline.npz")["genes"]]
    out = PANEL_DIR / "decoded_lfc.csv"
    done, missing = [], []
    first = True
    for row in panel.itertuples():
        f = PANEL_DIR / "compounds" / f"{row.inchi_key}.npz"
        if not f.exists():
            missing.append(row.inchi_key)
            continue
        z = np.load(f)
        doses = np.array([float(v) for v in row.common_library_uM.split("|")])
        if not np.array_equal(z["doses_uM"], doses):
            raise SystemExit(f"dose grid in checkpoint differs from the frozen panel for {row.inchi_key}")
        lfc = z["lfc"]
        if not np.isfinite(lfc).all():
            raise SystemExit(f"non-finite values in {f.name}")
        recs = []
        for li, label in enumerate(("PC-3", "VCaP")):
            for di, d in enumerate(doses):
                recs.append([row.inchi_key, label, repr(float(d))] + list(lfc[di, li].astype(np.float64)))
        df = pd.DataFrame(recs, columns=["inchi_key", "cell_line", "dose_uM"] + genes)
        # dose_uM stays the full-precision repr string: the frozen grid has doses that differ only at the 15th digit
        # (0.316311078697272 and 0.316311078697273), which a float_format would merge into duplicates
        df.to_csv(out, mode="w" if first else "a", header=first, index=False, float_format="%.9g")
        first = False
        done.append(row.inchi_key)
    rep = {"n_panel": len(panel), "n_complete": len(done), "missing_inchi_keys": missing, "output": str(out.relative_to(ROOT)) if done else None}
    (PANEL_DIR / "assembly_report.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    print({k: v for k, v in rep.items() if k != "missing_inchi_keys"})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
