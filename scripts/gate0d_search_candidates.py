"""Time-boxed candidate check for F4: single-cell prostate drug-perturbation data
with AR-null or neuroendocrine lines (PC3, DU145, 22Rv1, NCI-H660, LASCPC-01).

Input: a shortlist of GEO series chosen from one GEO DataSets search plus web
searches (2026-12-02; the search results are in
data/provenance/validation_metadata/geo_search_scRNA_prostate_lines_raw.json).
For each shortlisted series this reads GEO SAMPLE METADATA only (titles and
characteristics; no expression files) and reports:
  - number of samples
  - distinct cell lines and distinct treatment strings (as written in GEO)
  - whether the series contains an untreated or vehicle control by title or
    treatment text
  - which of the project drugs appear anywhere in the sample text

It makes no judgement about quality. Output: results/gate0d/candidates.json and
candidates.md

Usage (repo root, vcprostate env):
  python scripts/gate0d_search_candidates.py
"""
from __future__ import annotations

import json
import re
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
PROV = ROOT / "data" / "provenance" / "validation_metadata"
OUT = ROOT / "results" / "gate0d"
URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

SHORTLIST = ["GSE306429", "GSE270568", "GSE140440", "GSE149681", "GSE147405", "GSE225021",
             "GSE239276", "GSE251977", "GSE264518", "GSE264573"]
DRUGS = ["abiraterone", "enzalutamide", "docetaxel", "cabazitaxel", "olaparib", "bicalutamide", "flutamide", "goserelin", "apalutamide", "darolutamide"]
LINES = ["PC3", "PC-3", "DU145", "DU-145", "22Rv1", "LNCaP", "VCaP", "NCI-H660", "H660", "LASCPC", "C4-2", "LAPC4"]
CONTROL_WORDS = re.compile(r"\b(dmso|vehicle|control|untreated|ctrl|mock|sham|0\s?h|day\s?0|d0)\b", re.I)


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fetch_samples(acc: str) -> list[dict]:
    r = requests.get(URL, params={"acc": acc, "targ": "gsm", "form": "text", "view": "brief"}, timeout=180)
    r.raise_for_status()
    (PROV / f"{acc}_samples_brief.txt").write_bytes(r.content)
    samples, cur = [], None
    for line in r.content.decode("utf-8", errors="replace").splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip(), "title": "", "chars": [], "source": "", "strategy": "", "libsource": ""}
            samples.append(cur)
        elif cur is not None and line.startswith("!"):
            k, _, v = line[1:].partition("=")
            k, v = k.strip(), v.strip()
            if k == "Sample_title":
                cur["title"] = v
            elif k == "Sample_characteristics_ch1":
                cur["chars"].append(v)
            elif k == "Sample_source_name_ch1":
                cur["source"] = v
            elif k == "Sample_library_strategy":
                cur["strategy"] = v
            elif k == "Sample_library_source":
                cur["libsource"] = v
    return samples


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    result = {}
    for acc in SHORTLIST:
        time.sleep(0.5)
        try:
            s = fetch_samples(acc)
        except Exception as e:  # report, do not hide
            result[acc] = {"error": str(e)}
            continue
        text_all = " ".join(" ".join([x["title"], x["source"], *x["chars"]]) for x in s)
        low = text_all.lower()
        lines_found = sorted({ln for ln in LINES if ln.lower() in low})
        drugs_found = sorted({d for d in DRUGS if d in low})
        ctl = [x["gsm"] for x in s if CONTROL_WORDS.search(" ".join([x["title"], x["source"], *x["chars"]]))]
        keyed = Counter()
        for x in s:
            for c in x["chars"]:
                k, _, v = c.partition(":")
                if k.strip().lower() in {"cell line", "cell_line", "cell type", "treatment", "compound", "drug", "perturbation", "agent", "genotype", "condition"}:
                    keyed[(k.strip().lower(), v.strip())] += 1
        result[acc] = {
            "n_samples": len(s),
            "library_source": sorted({x["libsource"] for x in s}),
            "library_strategy": sorted({x["strategy"] for x in s}),
            "cell_lines_mentioned": lines_found,
            "project_drugs_mentioned": drugs_found,
            "n_samples_with_control_wording": len(ctl),
            "characteristic_value_counts": {f"{k}: {v}": n for (k, v), n in sorted(keyed.items(), key=lambda kv: -kv[1])[:40]},
            "example_titles": [x["title"] for x in s[:6]],
        }
    (OUT / "candidates.json").write_text(json.dumps({"generated_utc": now(), "series": result}, indent=2), encoding="utf-8")
    md = [f"# F4 candidate check (metadata only)\n\nGenerated {now()}.\n"]
    for acc, r in result.items():
        md.append(f"\n## {acc}")
        if "error" in r:
            md.append(f"ERROR: {r['error']}")
            continue
        md.append(f"samples {r['n_samples']} | library {r['library_source']} {r['library_strategy']}")
        md.append(f"cell lines mentioned: {r['cell_lines_mentioned']}")
        md.append(f"project drugs mentioned: {r['project_drugs_mentioned']}")
        md.append(f"samples with control wording: {r['n_samples_with_control_wording']}")
        md.append(f"example titles: {r['example_titles']}")
        for k, n in list(r["characteristic_value_counts"].items())[:25]:
            md.append(f"- {k} (n={n})")
    (OUT / "candidates.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
