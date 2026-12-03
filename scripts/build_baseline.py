"""Build the one-baseline-per-line control vectors of PROJECT.md Section 2.4.

For each line (PC3, VCAP): average the DMSO (ctl_vehicle) profiles within each plate, average plates with equal
weight within each project, then average the 19 shared Phase I projects with equal weight. Instance IDs come
from the archived Phase I sig_info (`ctl_vehicle`, 24 h); profiles are range-read from the LINCS 2020 beta Level 3
control file, per project, resumable. Gene alignment and order are those of scripts/pilot_prepare.py (decoder
dictionary order, MIA2 resolved by the Phase I table).

Outputs: results/baseline/control_baseline.npz (ctrl_PC3, ctrl_VCAP, per-project means for the
leave-one-project-out stability check, genes), results/baseline/control_baseline.json (instance counts,
plates, bytes fetched). Per-project caches in results/baseline/projects/.
Usage (repo root, vcprostate env): python scripts/build_baseline.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from pilot_inputs import CTL_URL, block_for_prefix, dec  # noqa: E402
from pilot_prepare import aligned_index, row_symbols  # noqa: E402

from vcprostate.remote_h5 import RangeFile  # noqa: E402

PROV = ROOT / "data" / "provenance"
FROZEN = ROOT / "study" / "frozen"
OUT = ROOT / "results" / "baseline"
CAP = 40 * 1024 * 1024


def shared_projects() -> list[str]:
    ctl = pd.read_csv(FROZEN / "lincs_controls.csv")
    a = set(ctl[(ctl.phase == 1) & (ctl.cell_id == "PC3")].project)
    b = set(ctl[(ctl.phase == 1) & (ctl.cell_id == "VCAP")].project)
    return sorted(a & b)


def main() -> int:
    (OUT / "projects").mkdir(parents=True, exist_ok=True)
    projects = shared_projects()
    mean_deltas = json.loads((PROV / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))
    genes = [g.upper() for g in mean_deltas]
    row_ids, syms = row_symbols()
    sel_idx, resolved = aligned_index(row_ids, syms, genes)
    sig = pd.read_csv(PROV / "lincs" / "phase1_GSE92742" / "GSE92742_Broad_LINCS_sig_info.txt.gz", sep="\t", low_memory=False)
    sig = sig[(sig.pert_type == "ctl_vehicle") & sig.cell_id.isin(["PC3", "VCAP"]) & (sig.pert_itime == "24 h")]
    sig = sig.assign(project=sig.sig_id.str.split("_").str[0])
    report = {"projects": projects, "duplicate_symbol_resolution": resolved, "per_project": {}}
    proj_means: dict[str, dict[str, np.ndarray]] = {"PC3": {}, "VCAP": {}}
    for proj in projects:
        for line in ("PC3", "VCAP"):
            cache = OUT / "projects" / f"{proj}_{line}.npz"
            s = sig[(sig.project == proj) & (sig.cell_id == line)]
            wanted = {i for d in s.distil_id for i in str(d).split("|")}
            if cache.exists():
                z = np.load(cache, allow_pickle=True)
                proj_means[line][proj] = z["mean"]
                report["per_project"][f"{proj}|{line}"] = json.loads(str(z["info"]))
                continue
            rf = RangeFile(CTL_URL, cap_bytes=CAP, block=64 * 1024)  # one reader per project and line: cap applies to each
            f = h5py.File(rf, "r")
            ids = f["0/META/COL/id"]
            mat = f["0/DATA/0/matrix"]
            before = rf.bytes_fetched
            a, b = block_for_prefix(ids, f"{proj}_{line}_24H_")
            block_ids = [dec(x) for x in ids[a:b]]
            hit = [(k, i) for k, i in enumerate(block_ids) if i in wanted]
            plates: dict[str, list[np.ndarray]] = {}
            for k, iid in hit:
                plates.setdefault(iid.split(":")[0], []).append(np.asarray(mat[a + k, :], dtype=np.float64)[sel_idx])
            if not plates:
                raise SystemExit(f"no control instances found for {proj} {line}")
            pm = np.stack([np.mean(v, axis=0) for v in plates.values()])
            mean = pm.mean(axis=0).astype(np.float32)
            info = {"n_wanted": len(wanted), "n_found": len(hit), "plates": {p: len(v) for p, v in plates.items()},
                    "bytes": int(rf.bytes_fetched - before)}
            np.savez_compressed(cache, mean=mean, info=json.dumps(info))
            proj_means[line][proj] = mean
            report["per_project"][f"{proj}|{line}"] = info
            print(proj, line, info["n_found"], "of", info["n_wanted"], "plates", len(plates), "bytes", info["bytes"], flush=True)
    out = {"genes": np.array(genes)}
    for line in ("PC3", "VCAP"):
        m = np.stack([proj_means[line][p] for p in projects])
        out[f"ctrl_{line}"] = m.mean(axis=0).astype(np.float32)
        out[f"project_means_{line}"] = m
    out["projects"] = np.array(projects)
    np.savez_compressed(OUT / "control_baseline.npz", **out)
    report["finite"] = bool(all(np.isfinite(out[k]).all() for k in out if k.startswith(("ctrl_", "project_means_"))))
    report["mean_PC3"] = float(out["ctrl_PC3"].mean())
    report["mean_VCAP"] = float(out["ctrl_VCAP"].mean())
    (OUT / "control_baseline.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("finite", report["finite"], "means", report["mean_PC3"], report["mean_VCAP"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
