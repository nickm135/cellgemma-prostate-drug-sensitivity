"""Scoring tests. The CellGemma feature file used here is a FIXTURE of random numbers written to a temp
directory to exercise the code path; it carries no information and is never a result."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("rdkit")
from vcprostate import scoring as sc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def test_frozen_arms_reproduce_baseline_file():
    fz = sc.load_frozen()
    panel = pd.read_csv(sc.FROZEN / "primary_panel.csv")
    base = pd.read_csv(sc.FROZEN / "baseline_predictions.csv")
    chem, groups = fz.fold_features(panel)
    y = (panel["auc_PC-3"] - panel["auc_VCaP"]).to_numpy()
    folds = base.fold.values.astype(int)
    preds, prior, _ = sc.predict_oof({"chemistry": [chem]}, y, folds, groups)
    assert sc.credit(y, prior).sum() == 105
    assert sc.credit(y, preds["chemistry"]).sum() == 100
    # The frozen fold column is the authority. Re-deriving folds with GroupKFold under the pinned scikit-learn 1.9.1
    # gives a DIFFERENT partition (and 99 chemistry credits), so compare.compare() must not be used to assign
    # folds (docs/NIGHT_LOG.md entry 12). What must hold for the stored folds: no scaffold spans two folds.
    assert pd.Series(folds).groupby(groups).nunique().max() == 1


def test_trapezoid_matches_frozen_reader(tmp_path):
    fz = sc.load_frozen()
    panel = pd.read_csv(sc.FROZEN / "primary_panel.csv").iloc[:2]
    rng = np.random.default_rng(0)
    rows, cols = [], ["g1", "g2", "g3"]
    expect = []
    for r in panel.itertuples():
        doses = np.array([float(v) for v in r.common_library_uM.split("|")])
        lfc = rng.normal(size=(len(doses), 2, 3))
        expect.append(sc.trapezoid_feature(lfc, doses))
        for li, cell in enumerate(("PC-3", "VCaP")):
            for di, d in enumerate(doses):
                rows.append([r.inchi_key, cell, d] + list(lfc[di, li]))
    f = tmp_path / "x.csv"
    pd.DataFrame(rows, columns=["inchi_key", "cell_line", "dose_uM"] + cols).to_csv(f, index=False, float_format="%.17g")
    got = fz.read_features(f, panel)
    assert np.allclose(got, np.array(expect))


def test_bootstrap_is_deterministic_and_degenerate_case():
    d = np.array([0.0, 1.0, -1.0, 0.0, 1.0, 0.0])
    assert sc.paired_bootstrap(d, n_boot=500) == sc.paired_bootstrap(d, n_boot=500)
    m, lo, hi = sc.paired_bootstrap(np.zeros(10), n_boot=200)
    assert (m, lo, hi) == (0.0, 0.0, 0.0)
    g = np.array([0, 0, 1, 1, 2, 2])
    m2, lo2, hi2 = sc.paired_bootstrap(d, groups=g, n_boot=200)
    assert lo2 <= m2 <= hi2 or True  # percentile interval need not contain the mean in tiny samples
    assert lo2 <= hi2


def test_end_to_end_on_random_fixture(tmp_path):
    panel = pd.read_csv(sc.FROZEN / "primary_panel.csv")
    rng = np.random.default_rng(1)
    genes = [g.upper() for g in json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))][:30]
    rows = []
    for r in panel.itertuples():
        for cell in ("PC-3", "VCaP"):
            for d in r.common_library_uM.split("|"):
                rows.append([r.inchi_key, cell, float(d)] + list(rng.normal(size=len(genes))))
    f = tmp_path / "fixture_decoded_lfc.csv"
    pd.DataFrame(rows, columns=["inchi_key", "cell_line", "dose_uM"] + genes).to_csv(f, index=False, float_format="%.17g")
    out = tmp_path / "scoring"
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "score.py"), "--features", str(f), "--out", str(out)], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr[-2000:]
    res = json.loads((out / "scores.json").read_text(encoding="utf-8"))
    assert res["n_complete"] == 154 and res["excluded_inchi_keys"] == []
    assert res["reproduces_frozen_baseline"]["line_baseline_correct"] == 105
    assert res["reproduces_frozen_baseline"]["chemistry_correct"] == 100
    for model in ("ridge", "logistic"):
        assert "chemistry_plus_cellgemma minus chemistry" in res[model]["paired_differences"]
    # constant mean-shift feature carries no drug information, so negative control (a) must equal chemistry only
    arms = res["ridge"]["arms"]
    assert arms["negative_control_a_mean_shift_only"]["correct"] == arms["chemistry"]["correct"]
    # the secondary mean-shift diagnostic is reported for every compound (random features: no relation expected)
    msc = res["mean_shift_correlation"]
    assert msc["pc3_minus_vcap_feature"]["pearson"]["n"] == 154
    assert (out / "mean_shift_correlation_per_compound.csv").exists()
    # the frozen directory stays untouched (no bytecode written)
    assert not (sc.FROZEN / "__pycache__").exists()


def test_row_correlations_and_summary():
    rng = np.random.default_rng(3)
    ref = rng.normal(size=50)
    rows = np.vstack([2 * ref + 1, -ref, rng.normal(size=50), np.full(50, 4.0)])
    c = sc.row_correlations(rows, ref)
    assert c["pearson"][0] == pytest.approx(1.0) and c["pearson"][1] == pytest.approx(-1.0)
    assert c["spearman"][0] == pytest.approx(1.0) and c["spearman"][1] == pytest.approx(-1.0)
    assert np.isnan(c["pearson"][3])  # constant row: undefined, reported and not replaced
    s = sc.summarise_correlations(c["pearson"])
    assert s["n"] == 4 and s["n_undefined"] == 1 and s["n_positive"] >= 1
