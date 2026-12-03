"""Positive control, step 1 (PROJECT.md Section 16.1): measured PC3 minus VCaP expression change for panel compounds.

Selection uses availability only (the panel's AUC columns are never loaded): panel compounds whose InChIKey matches a
Phase I pert_info entry, with 24 h trt_cp Level 3 instances in PC3 and VCAP in the 19 shared Phase I projects, at a
dose present in both lines. Measured change per compound, line and dose = mean of the treated Level 3 instances minus
the SAME control baseline that was the model input (results/baseline/control_baseline.npz), in the decoder gene order.
Feature = frozen rule over the common doses (trapezoid over log dose / log range; one common dose = the difference).

Treated rows come from the LINCS 2020 beta Level 3 file by HTTP range reads (one 40 MB-capped reader per project and
line, as in build_baseline.py). Resumable: per-block caches in results/positive_control/blocks/.
Outputs: results/positive_control/measured_features.npz and measured_features.json.
Usage (repo root, vcprostate env): python scripts/positive_control_fetch.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import pilot_inputs as pin  # noqa: E402
import pilot_prepare as pp  # noqa: E402

FROZEN = ROOT / "study" / "frozen"
LINCS = ROOT / "data" / "provenance" / "lincs" / "phase1_GSE92742"
OUT = ROOT / "results" / "positive_control"


def to_uM(unit: str) -> float:
    """pert_dose_unit is mojibake for the micro sign in the archived table; nM and mM are exact."""
    if unit == "nM":
        return 1e-3
    if unit == "mM":
        return 1e3
    if unit.endswith("M") and len(unit) == 2:  # micromolar (any encoding of the mu)
        return 1.0
    raise SystemExit(f"unknown dose unit {unit!r}")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "blocks").mkdir(exist_ok=True)
    panel = pd.read_csv(FROZEN / "primary_panel.csv", usecols=["drug_id", "drug_name", "inchi_key"])  # no AUC columns
    ctl = pd.read_csv(FROZEN / "lincs_controls.csv")
    shared = sorted(set(ctl[(ctl.phase == 1) & (ctl.cell_id == "PC3")].project) & set(ctl[(ctl.phase == 1) & (ctl.cell_id == "VCAP")].project))
    pert = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_pert_info.txt.gz", sep="\t", low_memory=False)
    pert["inchi_key"] = pert.inchi_key.astype(str).str.replace("InChIKey=", "", regex=False).str.strip()
    pm = panel.merge(pert[["pert_id", "inchi_key"]].drop_duplicates(), on="inchi_key", how="inner")
    sig = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_sig_info.txt.gz", sep="\t", low_memory=False)
    sig = sig[(sig.pert_type == "trt_cp") & sig.cell_id.isin(["PC3", "VCAP"]) & (sig.pert_itime == "24 h")].copy()
    sig["project"] = sig.sig_id.str.split("_").str[0]
    sig = sig[sig.project.isin(shared)]
    sig["dose_uM"] = [float(d) * to_uM(u) for d, u in zip(sig.pert_dose, sig.pert_dose_unit)]
    sig = sig.merge(pm[["pert_id", "inchi_key", "drug_name"]], on="pert_id")
    both = sig.groupby(["inchi_key", "dose_uM"]).cell_id.nunique()
    both = both[both == 2].reset_index()[["inchi_key", "dose_uM"]]
    sig = sig.merge(both, on=["inchi_key", "dose_uM"])
    # wanted instance ids per (project, cell)
    wanted: dict[tuple[str, str], set[str]] = {}
    inst_of: dict[tuple[str, str, float], list[str]] = {}
    for r in sig.itertuples():
        ids = str(r.distil_id).split("|")
        wanted.setdefault((r.project, r.cell_id), set()).update(ids)
        inst_of.setdefault((r.inchi_key, r.cell_id, round(r.dose_uM, 9)), []).extend(ids)
    print("compounds", sig.inchi_key.nunique(), "blocks", len(wanted), "instances", sum(len(v) for v in wanted.values()), flush=True)
    rows: dict[str, np.ndarray] = {}
    total_bytes = 0
    report = {"blocks": {}}
    for (project, cell), ids in sorted(wanted.items()):
        cache = OUT / "blocks" / f"{project}_{cell}.npz"
        if cache.exists():
            z = np.load(cache)
            got = dict(zip(z["keys"], z["values"]))
            info = json.loads(str(z["info"]))
        else:
            got, info = pin.fetch(pin.TRT_URL, [f"{project}_{cell}_24H_"], ids)
            keys = sorted(got)
            np.savez_compressed(cache, keys=np.array(keys), values=np.stack([got[k] for k in keys]) if keys else np.zeros((0, 12328)),
                                info=json.dumps({k: v for k, v in info.items() if k != "blocks"}))
        total_bytes += info["bytes_fetched"]
        report["blocks"][f"{project}_{cell}"] = {"wanted": len(ids), "found": len(got), "bytes_fetched": info["bytes_fetched"]}
        rows.update(got)
        print(project, cell, "wanted", len(ids), "found", len(got), "bytes", info["bytes_fetched"], flush=True)
    report["total_bytes_fetched"] = total_bytes
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    genes = [str(g) for g in base["genes"]]
    row_ids, syms = pp.row_symbols()
    sel, resolved = pp.aligned_index(row_ids, syms, genes)
    ctrl = {"PC3": base["ctrl_PC3"].astype(np.float64), "VCAP": base["ctrl_VCAP"].astype(np.float64)}
    feats, keys_out, meta = [], [], []
    for ik, g in sig.groupby("inchi_key"):
        per_dose = {}
        for d in sorted(g.dose_uM.round(9).unique()):
            deltas = {}
            counts = {}
            for cell in ("PC3", "VCAP"):
                ids = [i for i in inst_of[(ik, cell, d)] if i in rows]
                counts[cell] = len(ids)
                if ids:
                    deltas[cell] = np.mean([rows[i] for i in ids], axis=0)[sel] - ctrl[cell]
            if len(deltas) == 2:
                per_dose[d] = (deltas["PC3"], deltas["VCAP"], counts)
        if not per_dose:
            meta.append({"inchi_key": ik, "dropped": "no instance present in the beta file for both lines at any common dose"})
            continue
        ds = sorted(per_dose)
        diff = np.stack([per_dose[d][0] - per_dose[d][1] for d in ds])
        if len(ds) == 1:
            f = diff[0]
        else:
            z = np.log(np.array(ds))
            f = np.trapezoid(diff, x=z, axis=0) / (z[-1] - z[0])
        feats.append(f.astype(np.float32))
        keys_out.append(ik)
        meta.append({"inchi_key": ik, "drug_name": g.drug_name.iloc[0], "doses_uM": ds, "instances": {str(d): per_dose[d][2] for d in ds},
                     "finite": bool(np.isfinite(f).all())})
        np.savez_compressed(OUT / "blocks" / f"delta_{ik}.npz", doses=np.array(ds), pc3=np.stack([per_dose[d][0] for d in ds]).astype(np.float32),
                            vcap=np.stack([per_dose[d][1] for d in ds]).astype(np.float32))
    np.savez_compressed(OUT / "measured_features.npz", inchi_keys=np.array(keys_out), feature=np.stack(feats), genes=np.array(genes))
    report.update({"n_compounds": len(keys_out), "compounds": meta, "duplicate_symbol_resolution": resolved,
                   "definition": "mean treated Level 3 minus the model-input control baseline; feature = PC3 minus VCaP, frozen trapezoid over common doses"})
    (OUT / "measured_features.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("compounds with measured feature:", len(keys_out), "total bytes fetched:", total_bytes)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
