"""Verify that the frozen study inputs in study/frozen/ are byte-identical to the committed checksums.

The drug panel, fold assignments and scoring rules are frozen (CLAUDE.md hard rule 8). This script
fails (exit 1) if any listed file is missing, changed, or if an unlisted file has appeared.
Usage (repo root): python scripts/verify_frozen.py
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "study" / "frozen"
# The public release omits the GDSC fitted values (Sanger terms). Two files are rebuilt from a GDSC2 download by
# scripts/restore_gdsc.py and must then match their checksum; five audit tables are not used by any analysis and
# are not released, so they are skipped when absent and still checked when present.
RESTORABLE = {"primary_panel.csv", "baseline_predictions.csv"}
NOT_RELEASED = {"gdsc1_coverage.csv", "gdsc2_coverage.csv", "measured_e2f_auc_exploratory.csv",
                "measured_e2f_exact_dose.csv", "measured_published_score.csv"}


def check(frozen: Path | None = None) -> list[str]:
    FROZEN_DIR = Path(frozen) if frozen else FROZEN
    problems: list[str] = []
    listed: dict[str, str] = {}
    for line in (FROZEN_DIR / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if line.strip():
            digest, name = line.split(None, 1)
            listed[name.strip()] = digest
    for name, digest in listed.items():
        p = FROZEN_DIR / name
        if not p.exists() and name in NOT_RELEASED:
            continue  # GDSC-derived audit table, not redistributed; its checksum stays listed
        if not p.exists():
            problems.append(f"missing: {name}" + (" (run scripts/fetch_gdsc.py, then scripts/restore_gdsc.py)" if name in RESTORABLE else ""))
        elif hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            problems.append(f"CHANGED: {name}")
    for p in FROZEN_DIR.iterdir():
        if p.name != "SHA256SUMS.txt" and p.name not in listed:
            problems.append(f"unlisted file: {p.name}")
    return problems


def main() -> int:
    problems = check()
    if problems:
        print("FROZEN INPUTS VIOLATED:\n  " + "\n  ".join(problems))
        return 1
    print("frozen inputs verified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
