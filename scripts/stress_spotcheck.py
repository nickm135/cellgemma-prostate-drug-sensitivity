"""Stress-response spot check (PROJECT.md Section 16.3). Gene sets and compounds were fixed in the specification before any
gene-level output was examined. Statistic per record: mean log-fold change over a gene set, as a z-score against 2,000
random gene sets of the same size drawn from the same vector; per compound, averaged over concentrations and both lines.
The same statistic is computed on the measured LINCS change for compounds that have it (positive-control data).
Output: results/verification/stress_spotcheck.csv and stress_spotcheck.json. Usage (repo root, vcprostate env).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import scoring as sc  # noqa: E402

OUT = ROOT / "results" / "verification"
SETS = {
    "dna_damage_p53": "CDKN1A GADD45A MDM2 BAX BBC3 DDB2 XPC FAS TNFRSF10B SESN1 PPM1D",
    "heat_shock_proteotoxic": "HSPA1A HSPA1B HSPA6 HSPB1 DNAJB1 HSP90AA1 HMOX1 BAG3",
    "upr_integrated_stress": "DDIT3 ATF3 ATF4 HSPA5 HERPUD1 TRIB3 XBP1",
    "immediate_early": "FOS JUN EGR1",
}
EXPECTED = {
    "dna_damage_p53": ["SN-38", "Topotecan", "Teniposide", "Mitoxantrone", "Dactinomycin", "Bleomycin (50 uM)", "Gemcitabine", "Cytarabine",
                       "Oxaliplatin", "Temozolomide", "Nutlin-3a (-)"],
    "heat_shock_proteotoxic": ["Tanespimycin", "Bortezomib"],
    "upr_integrated_stress": ["Bortezomib"],
}
REFERENCE = ["Erlotinib", "Vismodegib", "Zoledronate", "alpha-lipoic acid", "N-acetyl cysteine", "glutathione", "Lenalidomide"]


def zscore(v: np.ndarray, idx: np.ndarray, rng: np.random.Generator, n_null: int = 2000) -> float:
    obs = v[idx].mean()
    nulls = np.array([v[rng.choice(len(v), size=len(idx), replace=False)].mean() for _ in range(n_null)])
    return float((obs - nulls.mean()) / nulls.std())


def main() -> int:
    panel = pd.read_csv(sc.FROZEN / "primary_panel.csv", usecols=["drug_name", "inchi_key"])
    genes = [str(g) for g in np.load(ROOT / "results" / "baseline" / "control_baseline.npz")["genes"]]
    g2i = {g: i for i, g in enumerate(genes)}
    sets = {k: [g for g in v.split() if g in g2i] for k, v in SETS.items()}
    absent = {k: [g for g in v.split() if g not in g2i] for k, v in SETS.items()}
    sidx = {k: np.array([g2i[g] for g in v]) for k, v in sets.items()}
    names = sorted({n for v in EXPECTED.values() for n in v} | set(REFERENCE))
    missing = [n for n in names if n not in set(panel.drug_name)]
    if missing:
        raise SystemExit(f"compounds not in panel: {missing}")
    meas_keys = {str(k) for k in np.load(ROOT / "results" / "positive_control" / "measured_features.npz")["inchi_keys"]}
    rng = np.random.default_rng(sc.SEED)
    rows = []
    for n in names:
        ik = panel.loc[panel.drug_name == n, "inchi_key"].iloc[0]
        lfc = np.load(ROOT / "results" / "panel" / "compounds" / f"{ik}.npz")["lfc"].astype(np.float64)  # (dose, line, gene)
        mz = None
        if ik in meas_keys:
            d = np.load(ROOT / "results" / "positive_control" / "blocks" / f"delta_{ik}.npz")
            mz = np.concatenate([d["pc3"], d["vcap"]]).astype(np.float64)  # (dose*line, gene)
        for s, idx in sidx.items():
            zp = [zscore(lfc[di, li], idx, rng) for di in range(lfc.shape[0]) for li in range(2)]
            zpl = {"PC-3": float(np.mean([zscore(lfc[di, 0], idx, rng) for di in range(lfc.shape[0])])),
                   "VCaP": float(np.mean([zscore(lfc[di, 1], idx, rng) for di in range(lfc.shape[0])]))}
            row = {"drug_name": n, "inchi_key": ik, "gene_set": s, "group": ("expected" if n in EXPECTED.get(s, []) else "reference" if n in REFERENCE else "other"),
                   "predicted_z": float(np.mean(zp)), "predicted_z_PC3": zpl["PC-3"], "predicted_z_VCaP": zpl["VCaP"],
                   "predicted_records_positive": int(sum(z > 0 for z in zp)), "predicted_records": len(zp)}
            if mz is not None:
                row["measured_z"] = float(np.mean([zscore(v, idx, rng) for v in mz]))
                row["has_measured"] = True
            else:
                row["measured_z"] = np.nan
                row["has_measured"] = False
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stress_spotcheck.csv", index=False)
    summ = {"gene_sets_used": sets, "gene_sets_absent_from_decoder": absent, "n_null": 2000}
    for s, exp in EXPECTED.items():
        a = df[(df.gene_set == s) & df.drug_name.isin(exp)]
        b = df[(df.gene_set == s) & df.drug_name.isin(REFERENCE)]
        u = mannwhitneyu(a.predicted_z, b.predicted_z, alternative="greater")
        summ[s] = {"expected_compounds": exp, "expected_median_z": float(a.predicted_z.median()), "reference_median_z": float(b.predicted_z.median()),
                   "expected_n_positive_z": int((a.predicted_z > 0).sum()), "expected_n": len(a), "mannwhitney_greater_p": float(u.pvalue),
                   "expected_with_measured_median_z": float(a[a.has_measured].measured_z.median()) if a.has_measured.any() else None,
                   "n_expected_with_measured": int(a.has_measured.sum())}
    (OUT / "stress_spotcheck.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    pd.set_option("display.width", 200)
    for s in SETS:
        sub = df[(df.gene_set == s) & df.group.isin(["expected", "reference"])].sort_values(["group", "predicted_z"], ascending=[True, False])
        print("\n==", s, sets[s])
        print(sub[["drug_name", "group", "predicted_z", "predicted_z_PC3", "predicted_z_VCaP", "measured_z"]].round(2).to_string(index=False))
    print(json.dumps({k: v for k, v in summ.items() if k in EXPECTED}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
