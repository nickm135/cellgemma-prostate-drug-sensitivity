"""The public release omits the GDSC fitted values. Tests that need the restored frozen panel are skipped, with a
reason, until `python scripts/fetch_gdsc.py` and `python scripts/restore_gdsc.py` have rebuilt study/frozen/."""
from pathlib import Path

import pytest

FROZEN = Path(__file__).resolve().parents[1] / "study" / "frozen"
NEEDS_RESTORED_PANEL = {
    "test_frozen_inputs_unchanged",
    "test_panel_and_fold_counts",
    "test_frozen_arms_reproduce_baseline_file",
    "test_trapezoid_matches_frozen_reader",
    "test_end_to_end_on_random_fixture",
}


def pytest_collection_modifyitems(config, items):
    if (FROZEN / "primary_panel.csv").exists() and (FROZEN / "baseline_predictions.csv").exists():
        return
    skip = pytest.mark.skip(reason="GDSC-derived frozen files not restored: run scripts/fetch_gdsc.py then scripts/restore_gdsc.py")
    for item in items:
        if item.name in NEEDS_RESTORED_PANEL:
            item.add_marker(skip)
