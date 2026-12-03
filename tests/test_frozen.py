"""The frozen drug panel, folds and scoring code must never change after commit."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("verify_frozen", ROOT / "scripts" / "verify_frozen.py")
verify_frozen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify_frozen)


def test_frozen_inputs_unchanged():
    assert verify_frozen.check() == []


def test_panel_and_fold_counts():
    import pandas as pd

    panel = pd.read_csv(ROOT / "study" / "frozen" / "primary_panel.csv")
    base = pd.read_csv(ROOT / "study" / "frozen" / "baseline_predictions.csv")
    assert len(panel) == 154 and panel.inchi_key.is_unique
    assert list(panel.inchi_key) == list(base.inchi_key)
    assert base.fold.value_counts().sort_index().tolist() == [31, 31, 31, 31, 30]
    assert int(base.line_prior_credit.sum()) == 105
    assert int(base.chemistry_credit.sum()) == 100
