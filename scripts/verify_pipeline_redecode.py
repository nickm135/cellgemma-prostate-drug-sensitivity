"""Pipeline verification, checks 1, 2 and 5 of PROJECT.md Section 16.2. No model is run; only the l1000 decoder (CPU).

Runs in the inference venv (torch, numpy). For every one of the 2,360 stored records:
 1. identity: checkpoint file name = InChIKey in its json and in the frozen panel row; stored doses = frozen grid;
    each (dose, line) appears once; the stored seed equals seed_for(inchi_key, line, dose);
 2. re-decode: the stored generated text is parsed and decoded again with that record's OWN line baseline, and must
    equal the stored vector lfc[dose index, line index] (index 0 = PC-3, 1 = VCaP); decoded with the OTHER line's
    baseline it must not;
 5. line attribution from the output alone: the generated gene list should overlap more with the top-1000 expressed
    genes (the prompt's Source list) of the line it was prompted for than with the other line's.
Output: results/verification/redecode.json and redecode_records.csv.
Usage: <local path> scripts/verify_pipeline_redecode.py
"""
from __future__ import annotations

import os
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import cellgemma_io as cio  # noqa: E402
from vcprostate import cellgemma_run as crun  # noqa: E402

MODEL_DIR = Path(os.environ.get("CELLGEMMA_MODEL_DIR", "cellgemma-e4b"))
OUT = ROOT / "results" / "verification"
LINES = (("PC3", "PC-3"), ("VCAP", "VCaP"))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    with open(ROOT / "study" / "frozen" / "primary_panel.csv", newline="", encoding="utf-8") as f:
        panel = [{c: r[c] for c in ("drug_name", "inchi_key", "common_library_uM")} for r in csv.DictReader(f)]  # no AUC columns
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    genes = [str(g) for g in base["genes"]]
    g2i = {g: i for i, g in enumerate(genes)}
    ctrl = {k: base[f"ctrl_{k}"].astype(np.float32) for k, _ in LINES}
    decoder, md = crun.load_decoder(MODEL_DIR, "l1000")
    baseline = {k: cio.make_baseline(ctrl[k], md, genes) for k in ctrl}
    top = {k: set(cio.top_genes(ctrl[k], genes).split()) for k in ctrl}
    problems, rows = [], []
    max_own, min_other_gap, n = 0.0, [], 0
    for c in panel:
        ik = c["inchi_key"]
        z = np.load(ROOT / "results" / "panel" / "compounds" / f"{ik}.npz")
        m = json.loads((ROOT / "results" / "panel" / "compounds" / f"{ik}.json").read_text(encoding="utf-8"))
        grid = [float(x) for x in c["common_library_uM"].split("|")]
        if m["inchi_key"] != ik or not np.array_equal(z["doses_uM"], np.array(grid)) or m["doses_uM"] != grid:
            problems.append(f"identity/grid mismatch {ik}")
        seen = set()
        for r in m["records"]:
            key = (r["dose_uM"], r["cell_line"])
            if key in seen:
                problems.append(f"duplicate record {ik} {key}")
            seen.add(key)
            li = {"PC-3": 0, "VCaP": 1}[r["cell_line"]]
            ck = LINES[li][0]
            ok = LINES[1 - li][0]
            if r["seed"] != cio.seed_for(ik, r["cell_line"], r["dose_uM"]):
                problems.append(f"seed mismatch {ik} {key}")
            di = grid.index(r["dose_uM"])
            up, down = cio.parse_genes(r["text"], g2i)
            res = {}
            for tag, bk in (("own", ck), ("other", ok)):
                feats, cvals, idxs = cio.decoder_inputs(up, down, g2i, baseline[bk])
                deltas = crun.decode(decoder, feats, cvals)
                _, l = cio.assemble(baseline[bk], ctrl[bk], idxs, deltas)
                res[tag] = float(np.abs(np.asarray(l, dtype=np.float32) - z["lfc"][di, li]).max())
            max_own = max(max_own, res["own"])
            min_other_gap.append(res["other"])
            gset = set(up) | set(down)
            ov_own = len(gset & top[ck]) / max(len(gset), 1)
            ov_oth = len(gset & top[ok]) / max(len(gset), 1)
            rows.append({"inchi_key": ik, "dose_uM": r["dose_uM"], "cell_line": r["cell_line"], "n_genes": len(gset),
                         "maxabs_diff_own_baseline": res["own"], "maxabs_diff_other_baseline": res["other"],
                         "overlap_own_line_top1000": ov_own, "overlap_other_line_top1000": ov_oth})
            n += 1
        if len(seen) != 2 * len(grid):
            problems.append(f"records do not cover the grid for {ik}")
    import csv as _csv
    with open(OUT / "redecode_records.csv", "w", newline="", encoding="utf-8") as f:
        w = _csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    own = np.array([r["overlap_own_line_top1000"] for r in rows])
    oth = np.array([r["overlap_other_line_top1000"] for r in rows])
    ng = np.array([r["n_genes"] for r in rows])
    ok = ng > 0
    pc3 = np.array([r["cell_line"] == "PC-3" for r in rows])
    rep = {"n_records": n, "problems": problems, "max_abs_diff_own_baseline_over_all_records": max_own,
           "min_abs_diff_other_baseline": float(min(min_other_gap)), "median_abs_diff_other_baseline": float(np.median(min_other_gap)),
           "n_records_other_baseline_also_reproduces_stored_vector(diff<1e-6)": int(sum(d < 1e-6 for d in min_other_gap)),
           "line_attribution": {"mean_overlap_own_line_top1000": float(own[ok].mean()), "mean_overlap_other_line_top1000": float(oth[ok].mean()),
                                "records_own_greater": int((own[ok] > oth[ok]).sum()), "records_own_less": int((own[ok] < oth[ok]).sum()),
                                "records_equal": int((own[ok] == oth[ok]).sum()), "n_records_with_genes": int(ok.sum()),
                                "by_line": {"PC-3": {"own": float(own[ok & pc3].mean()), "other": float(oth[ok & pc3].mean())},
                                            "VCaP": {"own": float(own[ok & ~pc3].mean()), "other": float(oth[ok & ~pc3].mean())}}}}
    (OUT / "redecode.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    print(json.dumps(rep, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
