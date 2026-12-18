"""Amendment 2026-12-17 (second; PROJECT.md section 19): measured line-specificity from stored LINCS Level 3 instances.

Implements E1 to E4 exactly as specified in 19.1 and 19.2. Landmark genes only. No download at run time: instance rows are read from
results/positive_control/blocks/ (not stored in the repository; rebuild with scripts/positive_control_fetch.py, which range-reads the LINCS 2020 beta file, after placing the
Phase I sig_info and pert_info tables from GEO GSE92742 under data/provenance/lincs/phase1_GSE92742/ and geneinfo_beta.txt under data/provenance/lincs/lincs2020_beta/). The gene-row alignment (12,328 file rows -> 11,923 decoder genes) is recovered offline by exact
matching against the stored per-compound means (delta_*.npz) and checked to be one-to-one.
Output: results/amendment_2026-12-17/measured_line_specificity.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

PC = ROOT / "results" / "positive_control"
OUT = ROOT / "results" / "amendment_2026-12-17"
LINCS = ROOT / "data" / "provenance" / "lincs" / "phase1_GSE92742"
SEED = 20261217
R_E12, R_E34, NPERM, NBOOT = 200, 50, 10000, 10000


def to_uM(unit: str) -> float:
    if unit == "nM":
        return 1e-3
    if unit == "mM":
        return 1e3
    return 1.0


def corr_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a - a.mean(1, keepdims=True)
    b = b - b.mean(1, keepdims=True)
    a /= np.linalg.norm(a, axis=1, keepdims=True)
    b /= np.linalg.norm(b, axis=1, keepdims=True)
    return a @ b.T


def main() -> int:
    verify_frozen.check()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    meas = json.loads((PC / "measured_features.json").read_text(encoding="utf-8"))
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz", allow_pickle=True)
    genes = [str(g).upper() for g in base["genes"]]
    ctrl = {"PC3": base["ctrl_PC3"].astype(np.float64), "VCAP": base["ctrl_VCAP"].astype(np.float64)}
    # instances per compound and line, selected as in positive_control_fetch.py
    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv", usecols=["drug_id", "drug_name", "inchi_key", "auc_PC-3", "auc_VCaP"])
    ctl = pd.read_csv(ROOT / "study" / "frozen" / "lincs_controls.csv")
    shared = sorted(set(ctl[(ctl.phase == 1) & (ctl.cell_id == "PC3")].project) & set(ctl[(ctl.phase == 1) & (ctl.cell_id == "VCAP")].project))
    pert = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_pert_info.txt.gz", sep="\t", low_memory=False)
    pert["inchi_key"] = pert.inchi_key.astype(str).str.replace("InChIKey=", "", regex=False).str.strip()
    pm = panel[["inchi_key", "drug_name"]].merge(pert[["pert_id", "inchi_key"]].drop_duplicates(), on="inchi_key")
    sig = pd.read_csv(LINCS / "GSE92742_Broad_LINCS_sig_info.txt.gz", sep="\t", low_memory=False)
    sig = sig[(sig.pert_type == "trt_cp") & sig.cell_id.isin(["PC3", "VCAP"]) & (sig.pert_itime == "24 h")].copy()
    sig["project"] = sig.sig_id.str.split("_").str[0]
    sig = sig[sig.project.isin(shared)]
    sig["dose_uM"] = [float(d) * to_uM(u) for d, u in zip(sig.pert_dose, sig.pert_dose_unit)]
    sig = sig.merge(pm[["pert_id", "inchi_key"]], on="pert_id")
    both = sig.groupby(["inchi_key", "dose_uM"]).cell_id.nunique()
    sig = sig.merge(both[both == 2].reset_index()[["inchi_key", "dose_uM"]], on=["inchi_key", "dose_uM"])
    rows: dict[str, np.ndarray] = {}
    for f in sorted((PC / "blocks").glob("CPC*_*.npz")):
        z = np.load(f, allow_pickle=True)
        rows.update(dict(zip(z["keys"], z["values"])))
    keys = [str(k) for k in np.load(PC / "measured_features.npz", allow_pickle=True)["inchi_keys"]]
    inst: dict[tuple[str, str], list[str]] = {}
    for ik in keys:
        g = sig[sig.inchi_key == ik]
        doses = sorted(g.dose_uM.round(9).unique())
        assert len(doses) == 1, (ik, doses)  # 16.1: one common dose per compound
        for cell in ("PC3", "VCAP"):
            ids = []
            for r in g[(g.cell_id == cell)].itertuples():
                ids += [i for i in str(r.distil_id).split("|") if i in rows]
            inst[(ik, cell)] = sorted(set(ids))
    # recover the row -> decoder gene alignment offline and check it is one-to-one and exact
    mean_rows, truth = [], []
    for ik in keys:
        d = np.load(PC / "blocks" / f"delta_{ik}.npz")
        for cell, arr in (("PC3", d["pc3"][0]), ("VCAP", d["vcap"][0])):
            ids = inst[(ik, cell)]
            if len(ids):
                mean_rows.append(np.mean([rows[i] for i in ids], axis=0))
                truth.append(arr.astype(np.float64) + ctrl[cell])
    Rm, X = np.stack(mean_rows), np.stack(truth)  # (m, 12328), (m, 11923)
    sel = np.empty(X.shape[1], dtype=int)
    best = np.empty(X.shape[1])
    for a in range(0, X.shape[1], 500):
        xb = X[:, a:a + 500]  # (m, b)
        d2 = (xb ** 2).sum(0)[:, None] + (Rm ** 2).sum(0)[None, :] - 2 * xb.T @ Rm
        sel[a:a + 500] = d2.argmin(1)
        best[a:a + 500] = np.sqrt(np.maximum(d2.min(1), 0))
    align = {"max_residual_norm": float(best.max()), "n_unique_rows": int(len(set(sel.tolist()))), "n_genes": int(len(sel))}
    assert align["max_residual_norm"] < 1e-2 and align["n_unique_rows"] == len(sel), align
    gi = pd.read_csv(ROOT / "data" / "provenance" / "lincs" / "lincs2020_beta" / "geneinfo_beta.txt", sep="\t", dtype=str)
    lm_syms = set(gi.loc[gi.feature_space == "landmark", "gene_symbol"].str.upper())
    lm = np.array([g in lm_syms for g in genes])
    G = int(lm.sum())
    # instance responses on landmark genes
    resp: dict[tuple[str, str], np.ndarray] = {}
    for (ik, cell), ids in inst.items():
        if len(ids) >= 2:
            resp[(ik, cell)] = np.stack([rows[i][sel][lm] - ctrl[cell][lm] for i in ids])
    elig = [ik for ik in keys if (ik, "PC3") in resp and (ik, "VCAP") in resp]
    C = len(elig)
    out = {"n_compounds_total": len(keys), "n_eligible": C, "n_landmark_genes": G, "alignment_check": align,
           "instances": {"PC3_total": int(sum(len(inst[(k, 'PC3')]) for k in elig)), "VCAP_total": int(sum(len(inst[(k, 'VCAP')]) for k in elig))},
           "ineligible": [k for k in keys if k not in elig]}

    def split(r_rng):
        """One random split; returns dict of (C, G) arrays P1,P2,V1,V2."""
        o = {n: np.empty((C, G)) for n in ("P1", "P2", "V1", "V2")}
        for c, ik in enumerate(elig):
            for cell, a, b in (("PC3", "P1", "P2"), ("VCAP", "V1", "V2")):
                x = resp[(ik, cell)]
                p = r_rng.permutation(len(x))
                h = len(x) // 2
                o[a][c] = x[p[:h]].mean(0)
                o[b][c] = x[p[h:]].mean(0)
        return o

    def stats(o, centre):
        P1, P2, V1, V2 = (o[k] - (o[k].mean(0, keepdims=True) if centre else 0) for k in ("P1", "P2", "V1", "V2"))
        D1, D2 = P1 - V1, P2 - V2
        return {"num": (D1 * D2).sum(1), "den": (P1 * P2).sum(1) + (V1 * V2).sum(1), "D1": D1, "D2": D2}

    # E1, E2 (R = 200); E3, E4 use the first R_E34 of the same splits
    acc = {c: {"num": 0, "den": 0, "rho": 0} for c in (False, True)}
    splits34 = []
    for r in range(R_E12):
        o = split(rng)
        if r < R_E34:
            splits34.append(o)
        for centre in (False, True):
            s = stats(o, centre)
            acc[centre]["num"] = acc[centre]["num"] + s["num"] / R_E12
            acc[centre]["den"] = acc[centre]["den"] + s["den"] / R_E12
            acc[centre]["rho"] = acc[centre]["rho"] + np.array([np.corrcoef(s["D1"][c], s["D2"][c])[0, 1] for c in range(C)]) / R_E12

    def boot_median(v):
        bs = np.array([np.median(rng.choice(v, len(v), replace=True)) for _ in range(NBOOT)])
        return [round(float(np.percentile(bs, 2.5)), 3), round(float(np.percentile(bs, 97.5)), 3)]

    for centre, name in ((False, "raw"), (True, "compound_centred")):
        num, den = acc[centre]["num"], acc[centre]["den"]
        ok = (num > 0) & (den > 0)
        f = num / den
        rho = acc[centre]["rho"]
        med = float(np.median(f))
        band = "mostly shared (<0.25)" if med < 0.25 else ("mixed (0.25 to 0.75)" if med <= 0.75 else "mostly line-specific (>0.75)")
        out[f"E1_{name}"] = {"median_f": round(med, 3), "drug_bootstrap_95": boot_median(f), "reading": band, "n_nonpositive_numerator": int((num <= 0).sum()),
                             "n_nonpositive_denominator": int((den <= 0).sum()), "f_quartiles": [round(float(q), 3) for q in np.percentile(f, [25, 50, 75])],
                             "f_min_max": [round(float(f.min()), 3), round(float(f.max()), 3)], "n_f_above_1": int((f > 1).sum())}
        out[f"E2_{name}"] = {"median_split_half_corr_of_D": round(float(np.median(rho)), 3), "range": [round(float(rho.min()), 3), round(float(rho.max()), 3)],
                             "n_below_0.2_not_resolved": int((rho < 0.2).sum())}
    # E3
    def t_stat(mats, perm=None):
        """mats: (R, C, C) corr(D1_c, D2_c'); perm pairs half-2 labels. Returns mean over splits of T."""
        idx = np.arange(C) if perm is None else perm
        paired = np.take_along_axis(mats, idx[None, :, None], axis=2)[:, :, 0]  # (R, C)
        between = (mats.sum(2) - paired) / (C - 1)
        return float((np.median(paired, axis=1) - np.median(between, axis=1)).mean()), float(np.median(paired, axis=1).mean()), float(np.median(between, axis=1).mean())

    for centre, name in ((False, "raw"), (True, "compound_centred")):
        mats = np.stack([corr_rows(stats(o, centre)["D1"], stats(o, centre)["D2"]) for o in splits34])
        t_obs, w, b = t_stat(mats)
        prng = np.random.default_rng(SEED + 1)
        null = np.array([t_stat(mats, prng.permutation(C))[0] for _ in range(NPERM)])
        out[f"E3_{name}"] = {"T": round(t_obs, 4), "median_within_compound_corr": round(w, 4), "median_between_compound_corr": round(b, 4),
                             "null_95th_percentile": round(float(np.percentile(null, 95)), 4), "one_sided_p": round(float((1 + (null >= t_obs).sum()) / (NPERM + 1)), 4),
                             "positive_rule_met": bool(t_obs > np.percentile(null, 95))}
    # E4
    ad = panel.set_index("inchi_key").loc[elig]
    absdiff = (ad["auc_PC-3"] - ad["auc_VCaP"]).abs().to_numpy()
    for centre, name in ((False, "raw_primary"), (True, "compound_centred_sensitivity")):
        en = np.mean([stats(o, centre)["num"] for o in splits34], axis=0)
        rho_obs = float(spearmanr(en, absdiff)[0])
        entry = {"spearman_rho": round(rho_obs, 3), "n": C}
        if centre is False:
            prng = np.random.default_rng(SEED + 2)
            ra, rb = rankdata(en), rankdata(absdiff)
            null = np.array([np.corrcoef(ra, rb[prng.permutation(C)])[0, 1] for _ in range(NPERM)])
            entry.update({"one_sided_p": round(float((1 + (null >= rho_obs).sum()) / (NPERM + 1)), 4), "positive_rule_met": bool(rho_obs > 0 and (1 + (null >= rho_obs).sum()) / (NPERM + 1) < 0.05)})
        out[f"E4_{name}"] = entry
    (OUT / "measured_line_specificity.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
