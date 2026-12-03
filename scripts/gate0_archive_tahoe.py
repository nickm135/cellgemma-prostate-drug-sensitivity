"""Gate 0: archive the Tahoe-100M cell_line_metadata evidence.

Fetches all pages of the `cell_line_metadata` config via the Hugging Face
datasets-server API, saves each raw response unmodified, records SHA-256 and
retrieval time in a manifest, and re-runs the prostate search from the saved
files (not from memory). Also archives the CellGemma model card.

Output:
  data/provenance/tahoe_cell_line_metadata/rows_offset_<N>.json
  data/provenance/tahoe_cell_line_metadata/MANIFEST.json
  data/provenance/cellgemma_model_card/model_card.html (+ MANIFEST.json)
  results/gate0/tahoe_prostate_audit.json

Usage (from repo root):
  python scripts/gate0_archive_tahoe.py
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
TAHOE_DIR = ROOT / "data" / "provenance" / "tahoe_cell_line_metadata"
CARD_DIR = ROOT / "data" / "provenance" / "cellgemma_model_card"
OUT_DIR = ROOT / "results" / "gate0"

API = "https://datasets-server.huggingface.co/rows"
DATASET = "tahoebio/Tahoe-100M"
CONFIG = "cell_line_metadata"
SPLIT = "train"
PAGE = 100
CARD_URL = "https://gemma.ai/models/cellgemma/model-card"

# Prostate cell lines named in PROJECT.md plus common aliases. Matching is on
# the normalised string (upper case, alphanumerics only) so "PC-3" == "PC3".
PROSTATE_NAMES = ["LNCAP", "PC3", "DU145", "VCAP", "22RV1", "C42", "C42B", "NCIH660", "LAPC4", "MDAPCA2B"]
ORGAN_PATTERN = re.compile(r"prostat", re.IGNORECASE)


def norm(s: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fetch(session: requests.Session, offset: int) -> tuple[bytes, str]:
    params = {"dataset": DATASET, "config": CONFIG, "split": SPLIT, "offset": offset, "length": PAGE}
    r = session.get(API, params=params, timeout=60)
    r.raise_for_status()
    return r.content, r.url


def main() -> int:
    TAHOE_DIR.mkdir(parents=True, exist_ok=True)
    CARD_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    session = requests.Session()

    manifest = {"dataset": DATASET, "config": CONFIG, "split": SPLIT, "page_size": PAGE, "files": []}
    total = None
    offset = 0
    while total is None or offset < total:
        body, url = fetch(session, offset)
        data = json.loads(body)
        total = data["num_rows_total"]
        path = TAHOE_DIR / f"rows_offset_{offset}.json"
        path.write_bytes(body)  # raw bytes, unmodified
        manifest["files"].append(
            {
                "file": path.name,
                "url": url,
                "retrieved_utc": now(),
                "sha256": sha256(body),
                "n_rows_in_page": len(data["rows"]),
            }
        )
        print(f"offset {offset:>5}: {len(data['rows'])} rows, total {total}")
        offset += PAGE
    manifest["num_rows_total_reported"] = total
    (TAHOE_DIR / "MANIFEST.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # ---- audit from the saved files ------------------------------------
    rows = []
    for f in sorted(TAHOE_DIR.glob("rows_offset_*.json"), key=lambda p: int(p.stem.split("_")[-1])):
        d = json.loads(f.read_bytes())
        rows.extend(r["row"] for r in d["rows"])
    columns = sorted({k for r in rows for k in r})
    organ_col = next((c for c in columns if c.lower() == "organ"), None)

    name_hits, organ_hits = [], []
    for r in rows:
        values = [str(v) for v in r.values() if v is not None]
        if any(norm(v) in PROSTATE_NAMES for v in values):
            name_hits.append(r)
        if organ_col and ORGAN_PATTERN.search(str(r.get(organ_col, ""))):
            organ_hits.append(r)
        elif any(ORGAN_PATTERN.search(v) for v in values):
            organ_hits.append(r)

    organs = {}
    if organ_col:
        for r in rows:
            organs[str(r.get(organ_col))] = organs.get(str(r.get(organ_col)), 0) + 1

    audit = {
        "retrieved_utc": now(),
        "rows_audited": len(rows),
        "rows_reported_by_api": total,
        "all_rows_audited": len(rows) == total,
        "columns": columns,
        "organ_column": organ_col,
        "organ_counts": dict(sorted(organs.items(), key=lambda kv: -kv[1])),
        "prostate_names_searched": PROSTATE_NAMES,
        "rows_matching_prostate_cell_line_name": name_hits,
        "rows_with_prostate_organ_or_text": organ_hits,
        "prostate_cell_lines_in_tahoe": bool(name_hits or organ_hits),
    }
    (OUT_DIR / "tahoe_prostate_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(f"rows audited: {len(rows)} / {total}")
    print(f"name matches: {len(name_hits)}; prostate organ/text matches: {len(organ_hits)}")
    print("organs:", audit["organ_counts"])

    # ---- model card -----------------------------------------------------
    r = session.get(CARD_URL, timeout=60)
    r.raise_for_status()
    (CARD_DIR / "model_card.html").write_bytes(r.content)
    (CARD_DIR / "MANIFEST.json").write_text(
        json.dumps(
            {"url": CARD_URL, "retrieved_utc": now(), "sha256": sha256(r.content), "bytes": len(r.content)},
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"model card archived: {len(r.content)} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
