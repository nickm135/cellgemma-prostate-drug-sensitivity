"""Pilot step 3: build the model inputs from the fetched LINCS rows (no model needed).

- Control baseline per line (pilot): DMSO profiles averaged within plate, plates with equal weight, within the
  pilot project (the full 19-project baseline of PROJECT.md Section 2.4 is built for the panel run).
- Gene alignment: LINCS 2020 beta row IDs (Entrez) -> symbols with data/provenance/lincs/lincs2020_beta/geneinfo_beta.txt,
  then ordered by the decoder dictionary (mean_delta_global.json key order, upper-cased). A decoder gene
  with no LINCS row, or a symbol that maps to more than one row, stops the script (nothing is imputed).
- Measured response: mean of the treated instances minus the SAME control baseline that is the model input.
  (Fixed here before any model output exists; PROJECT.md Section 4 step 5.)

Outputs: results/pilot/pilot_prepared.npz, results/pilot/pilot_prepared.json
Usage (repo root, vcprostate env): python scripts/pilot_prepare.py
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
from vcprostate.remote_h5 import RangeFile  # noqa: E402

OUT = ROOT / "results" / "pilot"
PROV = ROOT / "data" / "provenance"
CTL_URL = "https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level3/level3_beta_ctl_n188708x12328.gctx"


def row_symbols() -> tuple[list[str], list[str]]:
    rf = RangeFile(CTL_URL, cap_bytes=20 * 1024 * 1024, block=64 * 1024)
    f = h5py.File(rf, "r")
    ids = [x.decode().strip() for x in f["0/META/ROW/id"][:]]
    gi = pd.read_csv(PROV / "lincs" / "lincs2020_beta" / "geneinfo_beta.txt", sep="\t", dtype=str).set_index("gene_id")
    return ids, [str(gi.loc[i, "gene_symbol"]).upper() for i in ids]


def aligned_index(row_ids: list[str], symbols: list[str], decoder_genes: list[str]) -> tuple[np.ndarray, dict]:
    """Row index per decoder gene. A symbol carried by two LINCS 2020 rows is resolved, not guessed: keep the
    row whose Entrez ID carries that same symbol in the Phase I gene_info (an independent table); if that does
    not single out one row, stop. Resolutions are returned so they are logged."""
    p1 = pd.read_csv(PROV / "lincs" / "phase1_GSE92742" / "GSE92742_Broad_LINCS_gene_info.txt.gz", sep="	", dtype=str)
    p1sym = dict(zip(p1.pr_gene_id, p1.pr_gene_symbol.str.upper()))
    pos: dict[str, list[int]] = {}
    for i, s in enumerate(symbols):
        pos.setdefault(s, []).append(i)
    missing = [g for g in decoder_genes if g not in pos]
    if missing:
        raise SystemExit(f"gene alignment problem: missing={missing[:10]}")
    resolved = {}
    out = []
    for g in decoder_genes:
        rows = pos[g]
        if len(rows) > 1:
            keep = [r for r in rows if p1sym.get(row_ids[r]) == g]
            if len(keep) != 1:
                raise SystemExit(f"unresolvable duplicate symbol {g}: rows {[row_ids[r] for r in rows]}")
            resolved[g] = {"candidates": [row_ids[r] for r in rows], "kept_entrez": row_ids[keep[0]]}
            rows = keep
        out.append(rows[0])
    return np.array(out), resolved


def main() -> int:
    sel = json.loads((OUT / "pilot_selection.json").read_text(encoding="utf-8"))["selected"]
    idx = pd.read_csv(OUT / "pilot_inputs_index.csv")
    z = np.load(OUT / "pilot_inputs.npz")
    vals = {k: v for k, v in zip(z["keys"], z["values"])}
    mean_deltas = json.loads((PROV / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))
    genes = [g.upper() for g in mean_deltas]
    row_ids, syms = row_symbols()
    sel_idx, resolved = aligned_index(row_ids, syms, genes)

    out: dict[str, np.ndarray] = {"genes": np.array(genes)}
    meta = {"selected": sel, "duplicate_symbol_resolution": resolved, "gene_order": "decoder dictionary order (mean_delta_global.json keys, upper-cased)", "n_genes": len(genes)}
    for line in ("PC3", "VCAP"):
        c = idx[(idx.role == "control") & (idx.cell_id == line)]
        plates = {}
        for iid in c.instance_id:
            plates.setdefault(iid.split(":")[0], []).append(vals[f"control|{iid}"])
        plate_means = np.stack([np.mean(v, axis=0) for v in plates.values()])
        ctrl = plate_means.mean(axis=0)
        t = idx[(idx.role == "treated") & (idx.cell_id == line)]
        treated = np.mean([vals[f"treated|{i}"] for i in t.instance_id], axis=0)
        out[f"ctrl_{line}"] = ctrl[sel_idx].astype(np.float32)
        out[f"treated_{line}"] = treated[sel_idx].astype(np.float32)
        out[f"measured_delta_{line}"] = (treated - ctrl)[sel_idx].astype(np.float32)
        meta[line] = {
            "control_instance_ids": sorted(c.instance_id),
            "control_plates": {p: len(v) for p, v in plates.items()},
            "treated_instance_ids": sorted(t.instance_id),
            "treated_sig_ids": sorted(set(t.sig_id)),
            "ctrl_mean": float(ctrl[sel_idx].mean()),
            "ctrl_sd": float(ctrl[sel_idx].std()),
            "finite": bool(np.isfinite(ctrl[sel_idx]).all() and np.isfinite(treated[sel_idx]).all()),
        }
    np.savez_compressed(OUT / "pilot_prepared.npz", **out)
    (OUT / "pilot_prepared.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(json.dumps({k: (v if k not in ("PC3", "VCAP") else {a: b for a, b in v.items() if "ids" not in a}) for k, v in meta.items() if k != "selected"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
