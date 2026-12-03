"""Gate 0e: which compounds, at what dose, and what control structure, does GSE306429 hold for PC3?

Reads ONLY the `obs` (sample metadata) table of the series' pseudobulk .h5ad
(GSE306429_combined_pseudobulk.h5ad, 120 MB) with HTTP range requests, capped at
40 MB transferred, so neither the file nor the expression matrix is downloaded.
Optionally (--cells) reads only three columns of the 25.6 GB per-cell file's obs
to count cells per PC3 condition, with the same cap.

The compound table is saved to results/gate0e/ with the exact bytes fetched.

Outputs:
  data/provenance/validation_metadata/GSE306429_pseudobulk_obs.csv
  results/gate0e/gse306429_compounds.csv     all compounds x lines present
  results/gate0e/gse306429_pc3.csv           PC3 rows only
  results/gate0e/gse306429_summary.json

Usage (repo root, vcprostate env):
  python scripts/gate0e_gse306429_compounds.py
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import h5py
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate.remote_h5 import RangeFile  # noqa: E402

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE306nnn/GSE306429/suppl/"
PSEUDO = BASE + "GSE306429_combined_pseudobulk.h5ad"
PROV = ROOT / "data" / "provenance" / "validation_metadata"
OUT = ROOT / "results" / "gate0e"
CAP = 40 * 1024 * 1024


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def read_obs(url: str, cap: int = CAP) -> tuple[pd.DataFrame, dict]:
    rf = RangeFile(url, cap_bytes=cap)
    with h5py.File(rf, "r") as f:
        obs = ad.io.read_elem(f["obs"])
    stats = {"url": url, "file_bytes": rf.size, "bytes_fetched": rf.bytes_fetched, "requests": rf.n_requests, "cap_bytes": cap}
    return obs, stats


CELLS = BASE + "GSE306429_combined_demuxed.h5ad"
CELL_COLS = ["cell_id", "compound_name", "replicate", "plate", "dose_uM", "timepoint_hr"]


def count_cells(url: str = CELLS, cap: int = CAP) -> None:
    """Read six obs columns of the 25.6 GB per-cell file (never X) and count cells per condition."""
    rf = RangeFile(url, cap_bytes=cap)
    with h5py.File(rf, "r") as f:
        cols = {c: ad.io.read_elem(f["obs"][c]) for c in CELL_COLS}
    df = pd.DataFrame({c: pd.Series(v).astype(str) if c not in ("dose_uM", "timepoint_hr") else pd.Series(v) for c, v in cols.items()})
    stats = {"url": url, "file_bytes": rf.size, "bytes_fetched": rf.bytes_fetched, "requests": rf.n_requests, "cap_bytes": cap, "n_cells_all_lines": len(df)}
    print("cell-file fetch:", stats)
    per_line = df.groupby("cell_id").size().rename("n_cells").reset_index()
    per_line.to_csv(OUT / "gse306429_cells_per_line.csv", index=False)
    pc3 = df[df["cell_id"].str.upper().str.contains("PC3")]
    cond = (pc3.groupby(["compound_name", "dose_uM", "timepoint_hr", "replicate"]).size().rename("n_cells").reset_index())
    cond.to_csv(OUT / "gse306429_pc3_cells_per_condition.csv", index=False)
    dm = cond[cond["compound_name"].str.upper().str.contains("DMSO")]
    tr = cond[~cond["compound_name"].str.upper().str.contains("DMSO")]
    out = {
        "fetch": stats,
        "pc3_cells_total": int(len(pc3)),
        "pc3_dmso_cells": int(dm["n_cells"].sum()),
        "pc3_dmso_cells_by_replicate": {k: int(v) for k, v in dm.groupby("replicate")["n_cells"].sum().items()},
        "pc3_treated_cells": int(tr["n_cells"].sum()),
        "pc3_treated_conditions": int(len(tr)),
        "pc3_treated_cells_per_condition_quantiles": {str(q): float(tr["n_cells"].quantile(q)) for q in (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)},
        "pc3_treated_conditions_lt_50_cells": int((tr["n_cells"] < 50).sum()),
        "pc3_timepoints_hr": sorted(map(float, pc3["timepoint_hr"].unique())),
        "cells_per_line": {r.cell_id: int(r.n_cells) for r in per_line.itertuples()},
    }
    (OUT / "gse306429_cells_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "fetch"}, indent=2))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    if "--cells" in sys.argv:
        count_cells()
        return 0
    obs, stats = read_obs(PSEUDO)
    obs = obs.copy()
    obs.index.name = "obs_id"
    obs.to_csv(PROV / "GSE306429_pseudobulk_obs.csv")
    print("fetch:", stats)
    print("columns:", list(obs.columns), "rows:", len(obs))
    for c in obs.columns:
        if obs[c].nunique() <= 40:
            print(f"  {c}: {dict(obs[c].astype(str).value_counts())}")
        else:
            print(f"  {c}: {obs[c].nunique()} distinct, e.g. {list(obs[c].astype(str).unique()[:6])}")
    line_col = "cell_id"
    comp = obs.groupby([line_col, "compound_name"], observed=True).size().rename("n_rows").reset_index()
    comp.to_csv(OUT / "gse306429_compounds.csv", index=False)
    pc3 = obs[obs[line_col].astype(str).str.upper().str.contains("PC3")]
    pc3.to_csv(OUT / "gse306429_pc3.csv")
    summary = {
        "generated_utc": now(),
        "fetch": stats,
        "obs_rows": len(obs),
        "obs_columns": list(obs.columns),
        "cell_lines": sorted(obs[line_col].astype(str).unique()),
        "n_distinct_compounds_all_lines": int(obs["compound_name"].nunique()),
        "pc3_rows": len(pc3),
        "pc3_distinct_compounds": int(pc3["compound_name"].nunique()),
        "pc3_replicate_values": sorted(pc3["replicate"].astype(str).unique()),
        "pc3_timepoints_hr": sorted(pc3["timepoint_hr"].astype(str).unique()),
        "pc3_doses_uM": sorted(pc3["dose_uM"].astype(str).unique()),
        "pc3_plates": sorted(pc3["plate"].astype(str).unique()),
    }
    (OUT / "gse306429_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "fetch"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
