"""Sampling-variance check, step 2 (PROJECT.md Section 17.2): the pre-specified statistics. Analysis env (vcprostate), no model.

Notation per compound at 10 uM: v[r, L] = decoded LFC of sample r (1..5) in line L (0 PC-3, 1 VCaP). shift_L = decoder mean-shift
LFC of the line (baseline minus control, no gene residual); M = shift_PC3 - shift_VCAP (the mean-shift difference, identical for
every compound). u[r, L] = v[r, L] - shift_L is the part produced by the generated gene list. d_r = v[r,0] - v[r,1] (difference
vector), e_r = d_r - M = u[r,0] - u[r,1] (line-specific component). D_n / E_n = mean over a subset of n sample indices.
Statistics: see PROJECT.md Section 17.2. `--selftest` checks the estimators on simulated data (no real output is read).
Outputs: results/variance_check/analysis.json, per_compound.csv. Usage: python scripts/variance_check_analyse.py [--selftest]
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
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import scoring as sc  # noqa: E402

OUT = ROOT / "results" / "variance_check"
R = 5
SPLITS = [np.array(a) for a in itertools.combinations(range(10), 5)]  # exact: C(10,5) = 252 label assignments
W = np.zeros((len(SPLITS), 10))
for i, a in enumerate(SPLITS):
    W[i, :] = -1.0 / 5
    W[i, a] = 1.0 / 5


def pear(a: np.ndarray, b: np.ndarray) -> float:
    a = a - a.mean()
    b = b - b.mean()
    return float((a @ b) / np.sqrt((a @ a) * (b @ b)))


def analyse_compound(lfc: np.ndarray, shift: np.ndarray, M: np.ndarray) -> dict:
    lfc = lfc.astype(np.float64)
    u = lfc - shift[None]
    s2 = lfc.var(axis=0, ddof=1)  # (2, G) within-line per-gene variance over the 5 samples
    noise_sum = float(s2.sum())  # sum over genes of s2_PC3 + s2_VCaP: E||noise in D_1||^2
    d = lfc[:, 0] - lfc[:, 1]
    e = d - M
    Mc = M - M.mean()
    out = {"within_var_mean_PC3": float(s2[0].mean()), "within_var_mean_VCaP": float(s2[1].mean()),
           "within_sd_rms_PC3": float(np.sqrt(s2[0].mean())), "within_sd_rms_VCaP": float(np.sqrt(s2[1].mean())),
           "single_sample_var_across_genes_PC3": float(lfc[:, 0].var(axis=1).mean()), "single_sample_var_across_genes_VCaP": float(lfc[:, 1].var(axis=1).mean()),
           "genes_touched_mean": None}
    for n in (1, 3, 5):
        subs = [np.array(s) for s in itertools.combinations(range(R), n)]
        Dn = np.stack([d[s].mean(axis=0) for s in subs])
        En = np.stack([e[s].mean(axis=0) for s in subs])
        c = sc.row_correlations(Dn, M)
        noise_n = noise_sum / n
        out[f"n{n}_noise_energy_expected"] = noise_n
        out[f"n{n}_noise_rms_per_gene"] = float(np.sqrt(noise_n / M.size))
        out[f"n{n}_E_energy_observed_mean"] = float((En ** 2).sum(axis=1).mean())
        out[f"n{n}_D_energy_observed_mean"] = float((Dn ** 2).sum(axis=1).mean())
        out[f"n{n}_pearson_D_vs_M"] = float(np.mean(c["pearson"]))
        out[f"n{n}_spearman_D_vs_M"] = float(np.mean(c["spearman"]))
        out[f"n{n}_pearson_D_vs_M_if_E_is_pure_noise"] = float(np.sqrt((Mc @ Mc) / ((Mc @ Mc) + noise_n)))
    E5 = e.mean(axis=0)
    e5 = float(E5 @ E5)
    S = e5 - noise_sum / R  # unbiased estimate of the squared norm of the stable line-specific component
    out.update({"E5_energy": e5, "stable_energy_estimate": S, "stable_fraction_of_E5": S / e5,
                "E5_over_noise5": e5 / (noise_sum / R), "M_energy_centred": float(Mc @ Mc),
                "reliability_E_n1": float(max(S, 0) / (max(S, 0) + noise_sum)), "reliability_E_n3": float(max(S, 0) / (max(S, 0) + noise_sum / 3)),
                "reliability_E_n5": float(max(S, 0) / (max(S, 0) + noise_sum / 5))})
    # split-half correlations between disjoint sample sets
    out["split_1v1_pearson_D"] = float(np.mean([pear(d[a], d[b]) for a, b in itertools.combinations(range(R), 2)]))
    out["split_1v1_pearson_E"] = float(np.mean([pear(e[a], e[b]) for a, b in itertools.combinations(range(R), 2)]))
    sp = [(np.array(a), np.array([i for i in range(R) if i not in a])) for a in itertools.combinations(range(R), 2)]
    out["split_2v3_pearson_D"] = float(np.mean([pear(d[a].mean(0), d[b].mean(0)) for a, b in sp]))
    out["split_2v3_pearson_E"] = float(np.mean([pear(e[a].mean(0), e[b].mean(0)) for a, b in sp]))
    # exact permutation test of the line label on the 10 residual vectors (5 PC-3 rows first, then 5 VCaP rows)
    pooled = np.concatenate([u[:, 0], u[:, 1]])
    stat = (W @ pooled) ** 2
    stat = stat.sum(axis=1)
    obs = float(((pooled[:5].mean(0) - pooled[5:].mean(0)) ** 2).sum())
    out["perm_stat_observed"] = obs
    out["perm_p"] = float((stat >= obs - 1e-9 * obs).sum() / len(stat))
    return out


def gene_set_overlap(records: list[dict], g2i: dict[str, int]) -> dict:
    sets = {}
    for r in records:
        toks = r["text"].split()
        sets[(r["rep"], r["cell_line"])] = {t for t in toks if t[:1] in "+-" and t[1:].upper() in g2i}
    jac = lambda a, b: len(a & b) / max(len(a | b), 1)  # noqa: E731
    within = {l: float(np.mean([jac(sets[(a, l)], sets[(b, l)]) for a, b in itertools.combinations(range(1, R + 1), 2)])) for l in ("PC-3", "VCaP")}
    between = float(np.mean([jac(sets[(r, "PC-3")], sets[(r, "VCaP")]) for r in range(1, R + 1)]))
    between_cross = float(np.mean([jac(sets[(a, "PC-3")], sets[(b, "VCaP")]) for a in range(1, R + 1) for b in range(1, R + 1) if a != b]))
    return {"mean_pairwise_jaccard_within_PC3": within["PC-3"], "mean_pairwise_jaccard_within_VCaP": within["VCaP"],
            "mean_jaccard_PC3_vs_VCaP_same_rep": between, "mean_jaccard_PC3_vs_VCaP_different_rep": between_cross,
            "genes_named_mean": float(np.mean([len(s) for s in sets.values()]))}


def shifts():
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    md = json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))
    genes = [str(g) for g in base["genes"]]
    from vcprostate import cellgemma_io as cio
    shift = np.stack([cio.make_baseline(base[f"ctrl_{k}"], md, genes) - base[f"ctrl_{k}"] for k in ("PC3", "VCAP")]).astype(np.float64)
    return genes, shift


def selftest() -> int:
    rng = np.random.default_rng(1)
    G = 3000
    M = rng.normal(scale=0.05, size=G)
    shift = np.stack([M / 2 + rng.normal(scale=0.02, size=G), -M / 2 + rng.normal(scale=0.02, size=G)])
    shift[0] = shift[0] - shift[1] + shift[1]
    Mtrue = shift[0] - shift[1]
    res = {}
    for name, mu_scale in (("no_stable_component", 0.0), ("stable_component", 0.12)):
        mu = rng.normal(scale=mu_scale, size=G)
        sd = np.abs(rng.normal(0.25, 0.05, size=G))
        lfc = np.stack([[shift[0] + mu / 2 + rng.normal(size=G) * sd, shift[1] - mu / 2 + rng.normal(size=G) * sd] for _ in range(R)])
        a = analyse_compound(lfc, shift, Mtrue)
        res[name] = {"true_stable_energy": float((mu ** 2).sum()), "est": a["stable_energy_estimate"], "perm_p": a["perm_p"],
                     "reliability_n1_n5": [a["reliability_E_n1"], a["reliability_E_n5"]], "pearson_D_M": [a["n1_pearson_D_vs_M"], a["n5_pearson_D_vs_M"]],
                     "pure_noise_pred": [a["n1_pearson_D_vs_M_if_E_is_pure_noise"], a["n5_pearson_D_vs_M_if_E_is_pure_noise"]]}
    print(json.dumps(res, indent=1))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    sel = json.loads((OUT / "selection.json").read_text(encoding="utf-8"))["chosen"]
    genes, shift = shifts()
    g2i = {g: i for i, g in enumerate(genes)}
    M = shift[0] - shift[1]
    rows = []
    for c in sel:
        npz = OUT / "compounds" / f"{c['inchi_key']}.npz"
        if not npz.exists():
            raise SystemExit(f"missing checkpoint for {c['drug_name']}; nothing is imputed")
        z = np.load(npz)
        meta = json.loads((OUT / "compounds" / f"{c['inchi_key']}.json").read_text(encoding="utf-8"))
        a = analyse_compound(z["lfc"], shift, M)
        a.update(gene_set_overlap(meta["records"], g2i))
        a["n_hit_max_new_tokens"] = int(sum(r["hit_max_new_tokens"] for r in meta["records"]))
        a["n_unparsable"] = int(sum(r["unparsable"] for r in meta["records"]))
        a.update({"drug_name": c["drug_name"], "inchi_key": c["inchi_key"]})
        rows.append(a)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "per_compound.csv", index=False)
    from scipy.stats import chi2
    summ = {"n_compounds": len(df), "dose_uM": 10.0, "samples_per_line": R}
    for col in df.columns:
        if col in ("drug_name", "inchi_key"):
            continue
        v = df[col].to_numpy(float)
        summ[col] = {"median": float(np.median(v)), "min": float(v.min()), "max": float(v.max()), "mean": float(v.mean())}
    p = df.perm_p.to_numpy(float)
    summ["permutation_label_test"] = {"per_compound_p": dict(zip(df.drug_name, p.tolist())), "n_p_below_0.05": int((p < 0.05).sum()),
                                      "fisher_combined_p": float(chi2.sf(-2 * np.log(p).sum(), 2 * len(p))),
                                      "min_possible_p_per_compound": 1 / len(SPLITS)}
    summ["n_compounds_pearson_D_vs_M_higher_at_n5_than_n1"] = int((df.n5_pearson_D_vs_M > df.n1_pearson_D_vs_M).sum())
    (OUT / "analysis.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    pd.set_option("display.width", 250)
    print(df[["drug_name", "within_sd_rms_PC3", "within_sd_rms_VCaP", "n1_pearson_D_vs_M", "n3_pearson_D_vs_M", "n5_pearson_D_vs_M", "stable_fraction_of_E5",
              "E5_over_noise5", "split_1v1_pearson_E", "split_2v3_pearson_E", "perm_p"]].round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
