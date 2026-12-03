"""Cross-compound similarity of the line-specific component (PROJECT.md Section 17.4). Analysis env (vcprostate), no model.

Question: is the stable PC-3 minus VCaP line-specific component compound-specific, or largely one vector shared by all 10
compounds? Reads the 10 checkpoints in results/variance_check/compounds/ only. `--selftest` checks the estimators on
simulated data (no real output is read). Outputs: results/variance_check/cross_compound.json and cross_compound_matrices.csv.
Usage: python scripts/variance_check_cross_compound.py [--selftest]
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from variance_check_analyse import OUT, R, pear, shifts  # noqa: E402

NPERM = 10_000
SEED = 20261203


def compute(e: np.ndarray, noise: np.ndarray, rng: np.random.Generator) -> dict:
    """e: (K compounds, R reps, G genes) line-specific vectors; noise: (K,) sum over genes of PC-3 plus VCaP within-line variance."""
    K, _, G = e.shape
    E5 = e.mean(axis=1)
    S = (E5 ** 2).sum(axis=1) - noise / R
    rel = np.maximum(S, 0) / (np.maximum(S, 0) + noise / R)
    # 1. single-sample within against between
    w = np.array([np.mean([pear(e[i, a], e[i, b]) for a, b in itertools.combinations(range(R), 2)]) for i in range(K)])
    pairs = list(itertools.combinations(range(K), 2))
    b = np.array([np.mean([pear(e[i, r], e[j, s]) for r in range(R) for s in range(R)]) for i, j in pairs])
    # 2. five-sample means against the equal-vector noise ceiling
    c = np.array([pear(E5[i], E5[j]) for i, j in pairs])
    ceil = np.array([np.sqrt(rel[i] * rel[j]) for i, j in pairs])
    # 3. shared against compound-specific stable energy
    C = E5.mean(axis=0)
    common = float(C @ C) - float((noise / R).sum()) / K ** 2
    Sbar = float(S.mean())
    loo = np.array([pear(E5[i], np.delete(E5, i, axis=0).mean(axis=0)) for i in range(K)])
    # 4. permutation of compound labels over the K*R vectors
    flat = e.reshape(K * R, G)

    def T(arr):
        m = arr.reshape(K, R, G).mean(axis=1)
        return float(((m - m.mean(axis=0)) ** 2).sum())

    t_obs = T(flat)
    t_perm = np.array([T(flat[rng.permutation(K * R)]) for _ in range(NPERM)])
    p = float((np.sum(t_perm >= t_obs) + 1) / (NPERM + 1))
    q = lambda x: {"median": float(np.median(x)), "min": float(np.min(x)), "max": float(np.max(x))}  # noqa: E731
    return {"n_compounds": K, "n_pairs": len(pairs), "within_single_sample_w": q(w), "between_single_sample_b": q(b),
            "ratio_median_b_over_median_w": float(np.median(b) / np.median(w)),
            "five_sample_c": q(c), "noise_ceiling": q(ceil), "c_over_ceiling": q(c / ceil),
            "common_stable_energy_estimate": common, "mean_stable_energy_S": Sbar, "common_fraction_f": common / Sbar,
            "loo_corr_E5_vs_others": q(loo), "T_observed": t_obs, "T_perm_median": float(np.median(t_perm)), "perm_p": p,
            "_w": w.tolist(), "_b": b.tolist(), "_c": c.tolist(), "_ceil": ceil.tolist(), "_loo": loo.tolist(), "_S": S.tolist(), "_rel": rel.tolist(), "_pairs": pairs}


def selftest() -> int:
    rng = np.random.default_rng(5)
    G, K = 3000, 10
    out = {}
    for name, shared, specific in (("shared_offset_only", 0.12, 0.0), ("compound_specific_only", 0.0, 0.12), ("mixed", 0.08, 0.08)):
        c0 = rng.normal(scale=shared, size=G)
        sd = np.abs(rng.normal(0.25, 0.05, size=(K, 1, G)))
        mu = c0[None] + rng.normal(scale=specific, size=(K, G))
        e = mu[:, None, :] + rng.normal(size=(K, R, G)) * sd
        noise = (2 * (sd[:, 0] ** 2)).sum(axis=1)  # true noise energy of a single D sample (PC-3 plus VCaP)
        # the real noise term is estimated from the data; here the true value is used only to isolate the estimator
        r = compute(e, noise / 2, rng)  # e carries one noise draw of variance sd^2, so single-sample noise energy is sum sd^2
        out[name] = {k: r[k] for k in ("ratio_median_b_over_median_w", "common_fraction_f", "perm_p")}
        out[name]["true_common_fraction"] = float((c0 @ c0) / ((c0 @ c0) + specific ** 2 * G))
        out[name]["c_over_ceiling_median"] = r["c_over_ceiling"]["median"]
    print(json.dumps(out, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    sel = json.loads((OUT / "selection.json").read_text(encoding="utf-8"))["chosen"]
    _, shift = shifts()
    M = shift[0] - shift[1]
    es, noise, names = [], [], []
    for c in sel:
        npz = OUT / "compounds" / f"{c['inchi_key']}.npz"
        if not npz.exists():
            raise SystemExit(f"missing checkpoint for {c['drug_name']}; nothing is imputed")
        lfc = np.load(npz)["lfc"].astype(np.float64)
        es.append(lfc[:, 0] - lfc[:, 1] - M)
        noise.append(float(lfc.var(axis=0, ddof=1).sum()))
        names.append(c["drug_name"])
    res = compute(np.stack(es), np.array(noise), np.random.default_rng(SEED))
    res["compounds"] = names
    K = len(names)
    mat = np.full((K, K), np.nan)
    for (i, j), v in zip(res["_pairs"], res["_b"]):
        mat[i, j] = mat[j, i] = v
    np.fill_diagonal(mat, res["_w"])
    mat5 = np.full((K, K), np.nan)
    for (i, j), v in zip(res["_pairs"], res["_c"]):
        mat5[i, j] = mat5[j, i] = v
    pd.DataFrame(mat, index=names, columns=names).round(4).to_csv(OUT / "cross_compound_matrices.csv")
    with open(OUT / "cross_compound_matrices.csv", "a", encoding="utf-8") as fh:
        fh.write("\n# five-sample mean correlation c_ij (diagonal empty); the matrix above holds mean single-sample correlations (diagonal = within-compound w_i)\n")
        pd.DataFrame(mat5, index=names, columns=names).round(4).to_csv(fh)
    res["pairs"] = [[names[i], names[j]] for i, j in res.pop("_pairs")]
    (OUT / "cross_compound.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    show = {k: v for k, v in res.items() if not k.startswith("_") and k not in ("pairs", "compounds")}
    print(json.dumps(show, indent=1))
    print("per-compound w_i:", dict(zip(names, np.round(res["_w"], 3))))
    print("per-compound LOO corr:", dict(zip(names, np.round(res["_loo"], 3))))
    print("per-compound rel5:", dict(zip(names, np.round(res["_rel"], 3))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
