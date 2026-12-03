"""Gate 0f: record provenance of the GDSC files taken from Sanger Cell Model Passports.

Writes data/provenance/gdsc_cmp/MANIFEST.json with file names, sizes, SHA-256, source URLs and
the dates shown on the source page. The files themselves live in data/external/gdsc/ (not committed).
Usage (repo root, vcprostate env): python scripts/gate0f_gdsc_provenance.py
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / "data" / "external" / "gdsc"
PROV = ROOT / "data" / "provenance" / "gdsc_cmp"

FILES = {
    "GDSC1_fitted_dose_response_27Oct23.xlsx": {
        "url": "https://cmp.cog.sanger.ac.uk/download/GDSC1_fitted_dose_response_27Oct23.xlsx",
        "server_content_length": 30348857,
        "page_listing": "GDSC1 IC50 Data (Legacy Dataset), 28.9 MB, 2026-02-27",
    },
    "GDSC2_fitted_dose_response_27Oct23.xlsx": {
        "url": "https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx",
        "server_content_length": 22112537,
        "page_listing": "GDSC2 IC50 Data, 21.1 MB, 2026-02-27",
    },
    "model_list_20261013.csv": {
        "url": "https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv",
        "server_content_length": 953924,
        "page_listing": "Model List, 931.6 KB, 2026-10-13",
    },
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    PROV.mkdir(parents=True, exist_ok=True)
    out = {
        "retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "Sanger Cell Model Passports, https://cellmodelpassports.sanger.ac.uk/downloads",
        "data_release": "GDSC release files dated 27Oct23 (from the file names); model list dated 2026-10-13",
        "source_change": (
            "cancerrxgene.org/downloads/bulk_download and the site root returned HTTP 410 on 2026-12-02; its "
            "page says to download GDSC1 and GDSC2 from Cell Model Passports. Snapshots of both pages are in "
            "this folder. Methods must cite Cell Model Passports, not cancerrxgene.org."
        ),
        "transfer_note": "The server throttled to about 30 KB/s and cut connections; files were completed with HTTP range resume (curl -C -), then size-checked against Content-Length.",
        "not_downloaded": [
            "GDSC1_public_raw_data_27Oct23.zip (63.3 MB)",
            "GDSC2_public_raw_data_27Oct23.zip (117.2 MB), per-concentration viability; skipped by decision, fitted AUC is primary",
        ],
        "files": {},
    }
    for name, meta in FILES.items():
        p = EXT / name
        size = p.stat().st_size
        out["files"][name] = {**meta, "bytes": size, "complete": size == meta["server_content_length"], "sha256": sha256(p)}
    (PROV / "MANIFEST.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out["files"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
