"""Amendment 2026-12-17 (PROJECT.md section 18), Stage 1b: AR biology in the L1000 landmark set.

Descriptive coverage only.
Inputs not stored in the repository (see study/amendments/2026-12-17/README.txt): data/external/msigdb/h.all.v2026.2.Hs.symbols.gmt and
data/provenance/lincs/lincs2020_beta/geneinfo_beta.txt (URLs and SHA-256 in the manifests / INPUTS.json). Landmark set = geneinfo_beta feature_space == "landmark"; decoder gene space = keys of the
decoder's mean_delta_global.json (the 11,923 genes of the model features and of the control baseline); gene set =
HALLMARK_ANDROGEN_RESPONSE from the pinned MSigDB file. Matching is by exact upper-cased HGNC symbol; unmatched symbols are
reported, not repaired. Gate G1b is evaluated as fixed in section 18.2. Output: results/amendment_2026-12-17/stage1b_coverage.json
and INPUTS.json.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import verify_frozen  # noqa: E402

OUT = ROOT / "results" / "amendment_2026-12-17"
GMT = ROOT / "data" / "external" / "msigdb" / "h.all.v2026.2.Hs.symbols.gmt"
NAMED = ["AR", "KLK3", "KLK2", "TMPRSS2", "NKX3-1", "FKBP5"]
SET = "HALLMARK_ANDROGEN_RESPONSE"


def main() -> int:
    verify_frozen.check()
    OUT.mkdir(parents=True, exist_ok=True)
    assert GMT.stat().st_size == 48694, GMT.stat().st_size
    gsha = hashlib.sha256(GMT.read_bytes()).hexdigest()
    (OUT / "INPUTS.json").write_text(json.dumps({
        "hallmark_file": GMT.name, "url": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/h.all.v2026.2.Hs.symbols.gmt",
        "bytes": GMT.stat().st_size, "sha256": gsha, "retrieved": "2026-12-17"}, indent=2), encoding="utf-8")
    sets = {}
    for line in GMT.read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        sets[f[0]] = f[2:]
    ar = [g.upper() for g in sets[SET]]
    gi = pd.read_csv(ROOT / "data" / "provenance" / "lincs" / "lincs2020_beta" / "geneinfo_beta.txt", sep="\t", dtype=str)
    gi["sym"] = gi["gene_symbol"].str.upper()
    fs = gi.groupby("sym")["feature_space"].first()
    ngi = gi["feature_space"].value_counts().to_dict()
    landmark = set(gi.loc[gi["feature_space"] == "landmark", "sym"])
    decoder = {k.upper() for k in json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))}
    base_genes = {str(g).upper() for g in np.load(ROOT / "results" / "baseline" / "control_baseline.npz", allow_pickle=True)["genes"]}
    out = {"hallmark_sha256": gsha, "geneinfo_feature_space_counts": ngi, "n_landmark_symbols": len(landmark),
           "n_decoder_space": len(decoder), "baseline_gene_space_equals_decoder_space": base_genes == decoder,
           "landmark_genes_in_decoder_space": len(landmark & decoder)}
    out["named_genes"] = {g: {"feature_space_in_geneinfo": fs.get(g, "absent from geneinfo"), "landmark": g in landmark, "in_decoder_space": g in decoder}
                          for g in NAMED}
    out["named_genes_landmark_count"] = sum(v["landmark"] for v in out["named_genes"].values())
    n_ar = len(ar)
    in_info = [g for g in ar if g in fs.index]
    lm = sorted(g for g in ar if g in landmark)
    inferred = sorted(g for g in ar if g in fs.index and g not in landmark)
    out["hallmark_androgen_response"] = {
        "size": n_ar, "matched_in_geneinfo": len(in_info), "unmatched_symbols": sorted(g for g in ar if g not in fs.index),
        "landmark": {"n": len(lm), "genes": lm}, "inferred_only": {"n": len(inferred)},
        "in_decoder_space": sum(g in decoder for g in ar), "landmark_and_decoder_space": sum(g in decoder for g in lm),
        "feature_space_of_hallmark_genes": pd.Series([fs.get(g, "absent") for g in ar]).value_counts().to_dict()}
    n_lm = len(lm)
    if n_lm >= 15 and out["named_genes_landmark_count"] >= 3:
        gate = "enrichment statistic allowed"
    elif n_lm >= 5:
        gate = "gene-level comparison only; enrichment test underpowered, not run"
    else:
        gate = "Stage 2 not run"
    out["gate_G1b"] = {"landmark_ar_genes": n_lm, "threshold_enrichment": 15, "named_genes_landmark": out["named_genes_landmark_count"],
                       "named_threshold": 3, "outcome": gate}
    (OUT / "stage1b_coverage.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
