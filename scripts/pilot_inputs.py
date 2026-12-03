"""Pilot step 2: pull the native LINCS vehicle controls and treated profiles for the pilot compound.

Reads, by HTTP range requests with a byte cap, from the public LINCS 2020 beta Level 3 files:
  level3_beta_ctl_n188708x12328.gctx        (all vehicle/untreated controls)
  level3_beta_trt_cp_n1805898x12328.gctx    (all compound-treated profiles)
Both have sorted instance IDs, so one project/cell-line/time block is found by binary search and only
that block plus the matched rows are fetched. Instance IDs to use come from the archived Phase I
sig_info (GSE92742): the pilot compound's `distil_id`s and the same project's `ctl_vehicle` `distil_id`s
for the same cell line at 24 h.

Outputs (results/pilot/): pilot_inputs.npz (rows x 12,328), pilot_inputs_index.csv (instance ids and
roles), pilot_inputs_report.json (counts, bytes fetched, checks).
Usage (repo root, vcprostate env): python scripts/pilot_inputs.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import h5py  # noqa: E402

from vcprostate.remote_h5 import RangeFile  # noqa: E402

LINCS = ROOT / "data" / "provenance" / "lincs" / "phase1_GSE92742"
OUT = ROOT / "results" / "pilot"
BASE = "https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level3/"
CTL_URL = BASE + "level3_beta_ctl_n188708x12328.gctx"
TRT_URL = BASE + "level3_beta_trt_cp_n1805898x12328.gctx"
CAP = 40 * 1024 * 1024


def dec(x) -> str:
    return x.decode() if isinstance(x, bytes) else str(x)


def lower_bound(ids, target: str, lo: int, hi: int) -> int:
    """First index whose id >= target in a sorted dataset (bytewise compare, as stored)."""
    t = target
    while lo < hi:
        mid = (lo + hi) // 2
        if dec(ids[mid]) < t:
            lo = mid + 1
        else:
            hi = mid
    return lo


def block_for_prefix(ids, prefix: str) -> tuple[int, int]:
    n = ids.shape[0]
    a = lower_bound(ids, prefix, 0, n)
    b = lower_bound(ids, prefix + "\U0010ffff", a, n)
    return a, b


def fetch(url: str, prefixes: list[str], wanted: set[str]) -> tuple[dict[str, np.ndarray], dict]:
    rf = RangeFile(url, cap_bytes=CAP, block=64 * 1024)
    f = h5py.File(rf, "r")
    ids = f["0/META/COL/id"]
    mat = f["0/DATA/0/matrix"]
    info = {"url": url, "matrix_shape": list(mat.shape), "matrix_dtype": str(mat.dtype), "blocks": {}}
    rows: dict[str, np.ndarray] = {}
    present = 0
    for p in prefixes:
        a, b = block_for_prefix(ids, p)
        block_ids = [dec(x) for x in ids[a:b]]
        info["blocks"][p] = {"start": int(a), "stop": int(b), "n_ids": int(b - a)}
        hit = [(i, a + k) for k, i in enumerate(block_ids) if i in wanted]
        present += len(hit)
        for iid, r in hit:
            rows[iid] = np.asarray(mat[r, :], dtype=np.float64)
    info["wanted"] = len(wanted)
    info["found"] = present
    info["bytes_fetched"] = rf.bytes_fetched
    info["requests"] = rf.n_requests
    return rows, info


def main() -> int:
    sel = json.loads((OUT / "pilot_selection.json").read_text(encoding="utf-8"))["selected"]
    project, dose, ik = sel["project"], sel["pert_idose"], sel["inchi_key"]
    sig = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_sig_info.txt.gz", sep="\t", low_memory=False)
    sig = sig[sig.cell_id.isin(["PC3", "VCAP"]) & (sig.pert_itime == "24 h") & sig.sig_id.str.startswith(project + "_")]
    pert = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_pert_info.txt.gz", sep="\t", low_memory=False)
    pert["inchi_key"] = pert["inchi_key"].astype(str).str.replace("InChIKey=", "", regex=False)
    pids = set(pert.loc[pert.inchi_key == ik, "pert_id"])
    ctl = sig[sig.pert_type == "ctl_vehicle"]
    trt = sig[(sig.pert_type == "trt_cp") & sig.pert_id.isin(pids) & (sig.pert_idose == dose)]
    roles = []
    for role, df in (("control", ctl), ("treated", trt)):
        for _, r in df.iterrows():
            for iid in str(r.distil_id).split("|"):
                roles.append({"role": role, "cell_id": r.cell_id, "sig_id": r.sig_id, "pert_id": r.pert_id, "instance_id": iid})
    idx = pd.DataFrame(roles)
    print(idx.groupby(["role", "cell_id"]).instance_id.nunique())
    prefixes = [f"{project}_PC3_24H_", f"{project}_VCAP_24H_"]
    out_rows: dict[str, np.ndarray] = {}
    report = {"project": project, "dose": dose, "inchi_key": ik, "pert_ids": sorted(pids)}
    for role, url in (("control", CTL_URL), ("treated", TRT_URL)):
        wanted = set(idx.loc[idx.role == role, "instance_id"])
        rows, info = fetch(url, prefixes, wanted)
        report[role] = info
        print(role, {k: v for k, v in info.items() if k != "blocks"}, info["blocks"])
        for k, v in rows.items():
            out_rows[f"{role}|{k}"] = v
    idx["in_beta_file"] = [f"{r}|{i}" in out_rows for r, i in zip(idx.role, idx.instance_id)]
    idx.to_csv(OUT / "pilot_inputs_index.csv", index=False)
    keys = sorted(out_rows)
    np.savez_compressed(OUT / "pilot_inputs.npz", keys=np.array(keys), values=np.stack([out_rows[k] for k in keys]))
    (OUT / "pilot_inputs_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(idx.groupby(["role", "cell_id", "in_beta_file"]).instance_id.nunique())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
