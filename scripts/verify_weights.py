"""Check the CellGemma weight files in a directory against data/provenance/cellgemma_weights/MANIFEST.json
(size and SHA-256). Exit code 1 on any mismatch. Usage: python scripts/verify_weights.py <model_dir>"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    model_dir = Path(sys.argv[1]).expanduser()
    man = json.loads((ROOT / "data" / "provenance" / "cellgemma_weights" / "MANIFEST.json").read_text(encoding="utf-8-sig"))
    bad = 0
    for name, meta in man["files"].items():
        f = model_dir / name
        if not f.exists():
            print("MISSING", name)
            bad += 1
            continue
        if f.stat().st_size != meta["bytes"]:
            print("SIZE MISMATCH", name, f.stat().st_size, meta["bytes"])
            bad += 1
            continue
        if "sha256" in meta:
            h = hashlib.sha256()
            with open(f, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 24), b""):
                    h.update(chunk)
            if h.hexdigest() != meta["sha256"]:
                print("SHA256 MISMATCH", name)
                bad += 1
                continue
        print("ok", name)
    print("weights verified" if not bad else f"{bad} problems")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
