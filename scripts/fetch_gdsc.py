"""Download the GDSC2 fitted dose-response table from Sanger Cell Model Passports and check it.

The GDSC-derived values of this study are not redistributed (Wellcome Sanger Institute terms allow internal
research and educational use only). Anyone reproducing the study downloads the same release file themselves.
The expected size and SHA-256 come from data/provenance/gdsc_cmp/MANIFEST.json (retrieved 2026-12-02).
The server is slow (about 30 KB/s when we used it, 22 MB, so allow 15 minutes); a partial download resumes.

Usage (repo root): python scripts/fetch_gdsc.py [--dest data/external/gdsc]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NAME = "GDSC2_fitted_dose_response_27Oct23.xlsx"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default=str(ROOT / "data" / "external" / "gdsc"))
    a = ap.parse_args()
    man = json.loads((ROOT / "data" / "provenance" / "gdsc_cmp" / "MANIFEST.json").read_text(encoding="utf-8"))["files"][NAME]
    dest = Path(a.dest)
    dest.mkdir(parents=True, exist_ok=True)
    out = dest / NAME
    want = man["bytes"]
    for attempt in range(40):
        have = out.stat().st_size if out.exists() else 0
        if have == want:
            break
        req = urllib.request.Request(man["url"], headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=60) as r, open(out, "ab" if have else "wb") as f:
                if have and r.status != 206:
                    f.seek(0)
                    f.truncate()
                while chunk := r.read(1 << 16):
                    f.write(chunk)
        except Exception as e:  # the server cuts connections; resume
            print(f"attempt {attempt + 1}: {e!r}, resuming from {out.stat().st_size if out.exists() else 0} bytes", file=sys.stderr)
            time.sleep(5)
    if out.stat().st_size != want:
        print(f"incomplete: {out.stat().st_size} of {want} bytes", file=sys.stderr)
        return 1
    digest = sha256(out)
    if digest != man["sha256"]:
        print(f"SHA-256 differs from the release used in the study:\n  got  {digest}\n  want {man['sha256']}\n"
              "Sanger may have reissued the file; the study numbers cannot be checked against it.", file=sys.stderr)
        return 1
    print(f"{out} complete, {want} bytes, SHA-256 matches the study's file")
    return 0


if __name__ == "__main__":
    sys.exit(main())
