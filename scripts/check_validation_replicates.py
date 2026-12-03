"""Do the planned validation series contain biological replicates?

Reads GEO SAMPLE METADATA ONLY (titles, characteristics, library type) for the
series in PROJECT.md Section 7. No expression matrices or supplementary files
are downloaded. Raw metadata is archived under data/provenance/validation_metadata/
with a retrieval date.

For each series it lists every sample and groups samples by condition, where a
condition is the sample title with replicate tokens (rep1, R2, _1, etc.) removed.
Groups with more than one sample are candidate replicates. The grouping is a
heuristic on titles: it is reported alongside the raw titles so a human can
confirm or overrule it. Whether a sample is a BIOLOGICAL replicate (independent
culture or patient) rather than a technical split of one library cannot be
decided from titles alone and is marked as such.

Output: results/validation_replicates/replicates.json and replicates.md

Usage (repo root, vcprostate env):
  python scripts/check_validation_replicates.py
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
PROV = ROOT / "data" / "provenance" / "validation_metadata"
OUT = ROOT / "results" / "validation_replicates"

SERIES = ["GSE168733", "GSE168666", "GSE168667", "GSE168668", "GSE169305", "GSE215943"]
URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

REP_TOKEN = re.compile(r"([_\-\s.]*(rep(licate)?|r|biorep|br|batch|lane|s)?[_\-\s.]*\d+)$", re.I)


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fetch(acc: str) -> bytes:
    r = requests.get(URL, params={"acc": acc, "targ": "gsm", "form": "text", "view": "brief"}, timeout=120)
    r.raise_for_status()
    return r.content


def parse_samples(text: str) -> list[dict]:
    samples, cur = [], None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip(), "characteristics": [], "title": "", "library_strategy": "", "source": "", "molecule": ""}
            samples.append(cur)
        elif cur is not None and line.startswith("!"):
            k, _, v = line[1:].partition("=")
            k, v = k.strip(), v.strip()
            if k == "Sample_title":
                cur["title"] = v
            elif k == "Sample_characteristics_ch1":
                cur["characteristics"].append(v)
            elif k == "Sample_library_strategy":
                cur["library_strategy"] = v
            elif k == "Sample_source_name_ch1":
                cur["source"] = v
            elif k == "Sample_molecule_ch1":
                cur["molecule"] = v
    return samples


BRACKET_TAG = re.compile(r"\s*\[[^\]]*\]\s*$")


def condition_key(title: str) -> str:
    """Drop a trailing assay tag such as ' [RNA-seq]', then a trailing replicate token."""
    t = BRACKET_TAG.sub("", title)
    return REP_TOKEN.sub("", t).strip(" _-.") or t


def main() -> int:
    PROV.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    manifest, result = {"files": []}, {}
    for acc in SERIES:
        body = fetch(acc)
        (PROV / f"{acc}_samples_brief.txt").write_bytes(body)
        manifest["files"].append({"file": f"{acc}_samples_brief.txt", "retrieved_utc": now(), "bytes": len(body), "sha256": hashlib.sha256(body).hexdigest(), "url": f"{URL}?acc={acc}&targ=gsm&form=text&view=brief"})
        samples = parse_samples(body.decode("utf-8", errors="replace"))
        groups = defaultdict(list)
        for s in samples:
            groups[condition_key(s["title"])].append(s["gsm"])
        multi = {k: v for k, v in groups.items() if len(v) > 1}
        result[acc] = {
            "n_samples": len(samples),
            "library_strategies": sorted({s["library_strategy"] for s in samples}),
            "n_condition_groups_by_title_heuristic": len(groups),
            "n_groups_with_more_than_one_sample": len(multi),
            "groups_with_more_than_one_sample": multi,
            "samples": [{"gsm": s["gsm"], "title": s["title"], "source": s["source"], "characteristics": s["characteristics"], "library_strategy": s["library_strategy"]} for s in samples],
        }
    (PROV / "MANIFEST.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (OUT / "replicates.json").write_text(json.dumps({"generated_utc": now(), "series": result}, indent=2), encoding="utf-8")

    md = [f"# Replicate check on validation series\n\nGenerated {now()}. Metadata only. Grouping is a title heuristic; confirm by eye.\n"]
    for acc, r in result.items():
        md.append(f"\n## {acc}: {r['n_samples']} samples; library: {r['library_strategies']}")
        md.append(f"Condition groups (title heuristic): {r['n_condition_groups_by_title_heuristic']}; groups with more than one sample: {r['n_groups_with_more_than_one_sample']}\n")
        for s in r["samples"]:
            chars = "; ".join(s["characteristics"])
            md.append(f"- {s['gsm']} | {s['title']} | {s['source']} | {chars}")
    (OUT / "replicates.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
