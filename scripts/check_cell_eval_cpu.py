"""Check whether cell-eval runs end to end with no GPU.

Software check only. The data are a small deterministic SYNTHETIC fixture,
generated here purely to exercise the code path (CLAUDE.md allows small test
fixtures locally). No numbers from it are scientific results and nothing from
it is ever used downstream.

What it does:
  1. Hides every CUDA device (CUDA_VISIBLE_DEVICES=-1) before importing anything.
  2. Runs cell_eval.MetricsEvaluator on the fixture, which also runs the DE
     step (pdex, Wilcoxon).
  3. Records whether torch, cupy, jax or tensorflow ended up in sys.modules,
     the installed package versions, and the metrics that were produced.

Output: results/env_checks/cell_eval_cpu.json

Usage (from repo root, vcprostate env):
  python scripts/check_cell_eval_cpu.py
"""
from __future__ import annotations

import os

os.environ["CUDA_VISIBLE_DEVICES"] = "-1"  # must precede any import that could touch CUDA

import json
import platform
import sys
import tempfile
import time
from importlib import metadata
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "env_checks"

N_GENES, N_PERTS, N_CELLS = 300, 5, 80
CONTROL = "non-targeting"


def make_fixture(seed: int) -> tuple[ad.AnnData, ad.AnnData]:
    """Real and 'predicted' log-normalised matrices with a planted signal."""
    rng = np.random.default_rng(seed)
    base = rng.gamma(2.0, 1.0, size=N_GENES)
    perts = [CONTROL] + [f"P{i}" for i in range(N_PERTS)]
    effect = {p: (rng.normal(0, 1, N_GENES) * (rng.random(N_GENES) < 0.15)) for p in perts[1:]}
    effect[CONTROL] = np.zeros(N_GENES)

    def build(noise: float, sd: int) -> ad.AnnData:
        r = np.random.default_rng(sd)
        X, labels = [], []
        for p in perts:
            mu = np.log1p(base) + effect[p]
            X.append(r.normal(mu, noise, size=(N_CELLS, N_GENES)).clip(min=0))
            labels += [p] * N_CELLS
        a = ad.AnnData(np.vstack(X).astype(np.float32))
        a.obs["target"] = pd.Categorical(labels)
        a.obs_names = [f"c{i}" for i in range(a.n_obs)]
        a.var_names = [f"G{i}" for i in range(N_GENES)]
        return a

    return build(0.5, seed + 1), build(0.6, seed + 2)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    import cell_eval
    from cell_eval import MetricsEvaluator

    real, pred = make_fixture(0)
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        ev = MetricsEvaluator(
            adata_pred=pred,
            adata_real=real,
            control_pert=CONTROL,
            pert_col="target",
            num_threads=1,
            outdir=tmp,
            allow_discrete=False,
        )
        ev.compute(profile="full")
        files = sorted(p.name for p in Path(tmp).rglob("*") if p.is_file())
        # cell-eval writes its results to outdir; read them back before cleanup.
        per = pd.read_csv(Path(tmp) / "results.csv")
        res = pd.read_csv(Path(tmp) / "agg_results.csv")
    elapsed = time.time() - t0

    def to_records(x):
        return None if x is None else x.to_dict(orient="records")

    from cell_eval import metrics_registry

    registered = metrics_registry.list_metrics()
    registered = {str(k): str(v) for k, v in registered.items()} if isinstance(registered, dict) else [str(x) for x in registered]
    metric_names = sorted(res["metric"].unique()) if "metric" in res.columns else list(res.columns)
    gpu_libs = [m for m in ("torch", "cupy", "jax", "tensorflow") if m in sys.modules]
    out = {
        "purpose": "software check on a synthetic fixture; not data, not a result",
        "python": platform.python_version(),
        "cuda_visible_devices": os.environ["CUDA_VISIBLE_DEVICES"],
        "cell_eval_version": metadata.version("cell-eval"),
        "cell_eval_requires": metadata.requires("cell-eval"),
        "gpu_libraries_imported": gpu_libs,
        "completed": True,
        "seconds": round(elapsed, 2),
        "fixture": {"genes": N_GENES, "perturbations": N_PERTS, "cells_per_condition": N_CELLS, "control": CONTROL},
        "output_files": files,
        "registered_metrics": registered,
        "metrics_in_agg_results": metric_names,
        "per_perturbation_columns": list(per.columns),
        "n_per_perturbation_rows": len(per),
        "agg_results": to_records(res),
    }
    (OUT / "cell_eval_cpu.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    print("RESULT " + json.dumps({k: v for k, v in out.items() if k not in ("agg_results", "cell_eval_requires")}, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
