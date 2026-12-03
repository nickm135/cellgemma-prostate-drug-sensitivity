"""Remove the two GDSC-derived cut points from scores.json files, and compare a local rescoring with the release.

`scripts/score.py` writes `abs_auc_difference_third_cuts`, the two quantiles of |AUC(PC-3) - AUC(VCaP)| that define
the thirds. They are derived from GDSC values, so the released scores.json files omit them; the thirds accuracies
stay (they are aggregate counts). A local rescoring regenerates the cut points; comparing it with the release first
removes them from the local file.

  python scripts/sanitize_outputs.py strip <scores.json> <out.json>
  python scripts/sanitize_outputs.py compare <local_scoring_dir> <released_scoring_dir>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

CUT_KEY = "abs_auc_difference_third_cuts"


def strip_json(text: str) -> str:
    d = json.loads(text)
    d.pop(CUT_KEY, None)
    return json.dumps(d, indent=2, ensure_ascii=False) + "\n"


def compare(local: Path, released: Path) -> int:
    bad = 0
    a = strip_json((local / "scores.json").read_text(encoding="utf-8"))
    b = strip_json((released / "scores.json").read_text(encoding="utf-8"))
    ok = a == b
    bad += not ok
    print(f"{'identical' if ok else 'DIFFERENT'}  scores.json (cut points removed from both)")
    for name in ("mean_shift_correlation_per_compound.csv",):
        if (released / name).exists():
            ok = (local / name).read_bytes().replace(b"\r\n", b"\n") == (released / name).read_bytes().replace(b"\r\n", b"\n")
            bad += not ok
            print(f"{'identical' if ok else 'DIFFERENT'}  {name}")
    return 1 if bad else 0


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "strip":
        Path(sys.argv[3]).write_text(strip_json(Path(sys.argv[2]).read_text(encoding="utf-8")), encoding="utf-8", newline="")
    elif len(sys.argv) == 4 and sys.argv[1] == "compare":
        sys.exit(compare(Path(sys.argv[2]), Path(sys.argv[3])))
    else:
        sys.exit(__doc__)
