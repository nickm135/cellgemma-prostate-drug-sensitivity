"""Amendment 2026-12-17 (PROJECT.md sections 18.4 and 18.8), Stage 2, gene-level fallback (descriptive; no p-values, no null sets).

b_g: measured baseline difference, control baseline of PC3 minus VCaP (results/baseline/control_baseline.npz), reported for the
landmark Hallmark AR genes (measured). d_g: median over the 154 compounds of the frozen dose-integrated predicted PC3 minus VCaP
log-fold change (model output). The six named canonical AR genes are listed separately, with b_g labelled inferred.
Output: results/amendment_2026-12-17/stage2_gene_level.{csv,json}.
Requires results/panel/decoded_lfc.csv (scripts/assemble_decoded_lfc.py), the restored panel, geneinfo_beta.txt and stage1b_coverage.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

from vcprostate import scoring as sc  # noqa: E402

OUT = ROOT / "results" / "amendment_2026-12-17"
NAMED = ["AR", "KLK3", "KLK2", "TMPRSS2", "NKX3-1", "FKBP5"]


def main() -> int:
    verify_frozen.check()
    fz = sc.load_frozen()
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv")
    feats = fz.read_features(str(ROOT / "results" / "panel" / "decoded_lfc.csv"), panel)  # (154, 11923), frozen reader
    header = pd.read_csv(ROOT / "results" / "panel" / "decoded_lfc.csv", nrows=0).columns
    genes = [c for c in header if c not in ("inchi_key", "cell_line", "dose_uM")]
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz", allow_pickle=True)
    bgenes = [str(g) for g in base["genes"]]
    assert genes == bgenes, "gene order of decoded table and control baseline differ"
    assert feats.shape == (154, len(genes))
    b = base["ctrl_PC3"].astype(float) - base["ctrl_VCAP"].astype(float)
    d = np.median(feats, axis=0)
    gi = pd.read_csv(ROOT / "data" / "provenance" / "lincs" / "lincs2020_beta" / "geneinfo_beta.txt", sep="\t", dtype=str)
    gi["sym"] = gi["gene_symbol"].str.upper()
    fs = gi.groupby("sym")["feature_space"].first()
    st1b = json.loads((OUT / "stage1b_coverage.json").read_text(encoding="utf-8"))
    lm_ar = st1b["hallmark_androgen_response"]["landmark"]["genes"]
    pos = {g.upper(): i for i, g in enumerate(genes)}
    rows = []
    for group, lst in (("landmark Hallmark AR gene (measured baseline)", lm_ar), ("named canonical AR gene (baseline INFERRED)", NAMED)):
        for g in lst:
            i = pos[g.upper()]
            rows.append({"group": group, "gene": g, "feature_space": fs.get(g.upper(), "absent"), "b_PC3_minus_VCaP_baseline": b[i],
                         "d_median_predicted_PC3_minus_VCaP_LFC": d[i], "sign_b": int(np.sign(b[i])), "sign_d": int(np.sign(d[i])),
                         "signs_agree": bool(np.sign(b[i]) == np.sign(d[i]))})
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "stage2_gene_level.csv", index=False, lineterminator="\n")
    out = {"n_compounds": int(feats.shape[0]), "n_genes_in_space": len(genes)}
    for group, sub in t.groupby("group", sort=False):
        rho = spearmanr(sub["b_PC3_minus_VCaP_baseline"], sub["d_median_predicted_PC3_minus_VCaP_LFC"])[0] if len(sub) > 2 else float("nan")
        out[group] = {"n_genes": len(sub), "b_below_0_higher_in_VCaP": int((sub.sign_b < 0).sum()), "d_below_0": int((sub.sign_d < 0).sum()),
                      "signs_agree": int(sub.signs_agree.sum()), "spearman_b_vs_d_number_only_no_p": float(rho)}
    # context scales (descriptive): magnitude of b and d over all landmark genes in decoder space
    lm = [pos[g] for g in gi.loc[gi.feature_space == "landmark", "sym"] if g in pos]
    out["context"] = {"n_landmark_in_space": len(lm), "median_abs_b_all_landmark": float(np.median(np.abs(b[lm]))),
                      "median_abs_d_all_landmark": float(np.median(np.abs(d[lm]))), "median_abs_b_landmark_AR": float(np.median(np.abs(t.loc[t.group.str.startswith("landmark"), "b_PC3_minus_VCaP_baseline"]))),
                      "median_abs_d_landmark_AR": float(np.median(np.abs(t.loc[t.group.str.startswith("landmark"), "d_median_predicted_PC3_minus_VCaP_LFC"])))}
    (OUT / "stage2_gene_level.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    pd.set_option("display.width", 200)
    print(t.round(4).to_string(index=False))
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
