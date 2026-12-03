"""Gate 0c: does TISCH2 (a CellGemma fine-tuning source) contain prostate cohorts?

Parses the archived TISCH2 gallery page (data/provenance/tisch2/gallery.html,
retrieved by --fetch) into one row per dataset, and reports:

  - every dataset whose cancer type is PRAD (prostate adenocarcinoma), or whose
    row mentions prostate anywhere, with all catalogue columns
  - for those, a classification of what the cohort is, taken ONLY from
    catalogue fields (treatment, response) and, where the catalogue is silent,
    marked "catalogue silent", never guessed
  - the same table for the whole catalogue, so prostate can be seen in context

Classification (applied to catalogue text, no outside knowledge):
  perturbation-labelled  catalogue gives a treatment/therapy for the cohort
                         (e.g. immunotherapy, ADT, chemotherapy)
  observational          catalogue gives no treatment; cohort is tumour/
                         microenvironment profiling
Note that "treated cohort" is clinical therapy in patients, which is NOT the
same as a controlled in-vitro drug perturbation with matched untreated
controls. The report keeps that distinction explicit.

Outputs: results/gate0c/tisch2_all_datasets.csv, tisch2_prostate.csv,
tisch2_prostate.md, findings.json

Usage (repo root, vcprostate env):
  python scripts/gate0c_tisch2_audit.py --fetch   # archive pages, then audit
  python scripts/gate0c_tisch2_audit.py           # audit archived pages
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
PROV = ROOT / "data" / "provenance" / "tisch2"
OUT = ROOT / "results" / "gate0c"
BASE = "http://tisch.compbio.cn/"
PAGES = ["home", "gallery", "statistics", "documentation"]


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


class TableParser(HTMLParser):
    """Collect every <table> as a list of rows of cell texts, plus the
    value of a dataset checkbox when present in a row."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.tables: list[list[dict]] = []
        self._row: dict | None = None
        self._cell: list[str] | None = None
        self._depth = 0
        self._in_script = False

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag in ("script", "style"):
            self._in_script = True
        if tag == "table":
            self._depth += 1
            self.tables.append([])
        elif tag == "tr" and self.tables:
            self._row = {"cells": [], "checkbox": None, "header": False}
        elif tag in ("td", "th") and self._row is not None:
            self._cell = []
            if tag == "th":
                self._row["header"] = True
        elif tag == "input" and self._row is not None and a.get("name") == "dataset_checkbox_list":
            self._row["checkbox"] = a.get("value")

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self._in_script = False
        if tag in ("td", "th") and self._cell is not None and self._row is not None:
            self._row["cells"].append(re.sub(r"\s+", " ", "".join(self._cell)).strip())
            self._cell = None
        elif tag == "tr" and self._row is not None and self.tables:
            self.tables[-1].append(self._row)
            self._row = None
        elif tag == "table":
            self._depth -= 1

    def handle_data(self, data):
        if self._cell is not None and not self._in_script:
            self._cell.append(data)


def fetch_pages() -> None:
    PROV.mkdir(parents=True, exist_ok=True)
    manifest = {"base": BASE, "files": []}
    for p in PAGES:
        url = f"{BASE}{p}/"
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        (PROV / f"{p}.html").write_bytes(r.content)
        manifest["files"].append(
            {"file": f"{p}.html", "url": url, "retrieved_utc": now(), "bytes": len(r.content),
             "sha256": hashlib.sha256(r.content).hexdigest()}
        )
        print(f"fetched {p}: {len(r.content):,} bytes")
    (PROV / "MANIFEST.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")


def parse_catalogue(html: str) -> tuple[list[str], pd.DataFrame]:
    tp = TableParser()
    tp.feed(html)
    best = None
    for t in tp.tables:
        data_rows = [r for r in t if r["checkbox"]]
        if data_rows and (best is None or len(data_rows) > len(best[1])):
            hdr = next((r["cells"] for r in t if r["header"]), [])
            best = (hdr, data_rows)
    if best is None:
        raise SystemExit("no dataset table with checkboxes found in gallery.html")
    header, rows = best
    width = max(len(r["cells"]) for r in rows)
    # Header cells can include a blank for the checkbox column; align to the widest row.
    if len(header) != width:
        header = (header + [f"col{i}" for i in range(len(header), width)])[:width]
    df = pd.DataFrame([r["cells"] + [""] * (width - len(r["cells"])) for r in rows], columns=header)
    df.insert(0, "dataset_id", [r["checkbox"] for r in rows])
    return header, df


def classify(row: pd.Series, treat_cols: list[str]) -> str:
    texts = [str(row[c]).strip() for c in treat_cols if c in row.index]
    texts = [t for t in texts if t and t.lower() not in {"-", "na", "n/a", "none", "nan", "untreated", "naive", "treatment-naive", "naïve"}]
    if texts:
        return "perturbation-labelled (clinical therapy in catalogue): " + " | ".join(texts)
    return "observational (catalogue gives no treatment)"


def pubmed_titles(pmids: list[str]) -> dict:
    """Titles and journals for the cohorts' PMIDs, archived with a retrieval date."""
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    r = requests.get(url, params={"db": "pubmed", "id": ",".join(pmids), "retmode": "json"}, timeout=60)
    r.raise_for_status()
    (PROV / "pubmed_esummary_prostate_pmids.json").write_bytes(r.content)
    res = r.json()["result"]
    return {
        p: {"title": res[p].get("title"), "journal": res[p].get("source"), "pubdate": res[p].get("pubdate")}
        for p in pmids if p in res
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    args = ap.parse_args()
    if args.fetch:
        fetch_pages()
    OUT.mkdir(parents=True, exist_ok=True)

    html = (PROV / "gallery.html").read_text(encoding="utf-8", errors="replace")
    header, df = parse_catalogue(html)
    df.to_csv(OUT / "tisch2_all_datasets.csv", index=False)

    low = df.apply(lambda r: " ".join(map(str, r.values)).lower(), axis=1)
    is_prad_id = df["dataset_id"].str.upper().str.startswith("PRAD_")
    is_prostate_text = low.str.contains("prostat")
    pro = df[is_prad_id | is_prostate_text].copy()

    treat_cols = [c for c in df.columns if re.search(r"treat|therap|drug|response|intervention", c, re.I)]
    pro["classification"] = pro.apply(lambda r: classify(r, treat_cols), axis=1)
    titles = pubmed_titles([p for p in pro["PMID"] if str(p).strip().isdigit()])
    pro["paper_title"] = pro["PMID"].map(lambda p: titles.get(str(p), {}).get("title", ""))
    pro["paper_journal"] = pro["PMID"].map(lambda p: titles.get(str(p), {}).get("journal", ""))
    pro.to_csv(OUT / "tisch2_prostate.csv", index=False)

    # Context: how many catalogue datasets carry a treatment label at all.
    all_cls = df.apply(lambda r: classify(r, treat_cols), axis=1)
    summary = {
        "generated_utc": now(),
        "catalogue_columns": list(df.columns),
        "treatment_like_columns_used": treat_cols,
        "n_datasets_in_catalogue": len(df),
        "n_cancer_types": int(df["dataset_id"].str.split("_").str[0].nunique()),
        "n_prostate_datasets": len(pro),
        "n_datasets_prad_id": int(is_prad_id.sum()),
        "n_datasets_prostate_text_but_not_prad_id": int((is_prostate_text & ~is_prad_id).sum()),
        "prostate_dataset_ids": list(pro["dataset_id"]),
        "treatment_column_value_counts_whole_catalogue": df[treat_cols[0]].value_counts().to_dict() if treat_cols else {},
        "prostate_totals": {
            "patients": int(pd.to_numeric(pro["Patients"], errors="coerce").sum()),
            "cells": int(pd.to_numeric(pro["Cells"].str.replace(",", ""), errors="coerce").sum()),
        },
        "pubmed": titles,
        "treatment_labelled_cohorts": int((df[treat_cols[0]].str.strip().str.lower() != "none").sum()) if treat_cols else None,
        "any_prostate_cohort_treatment_labelled": bool(
            (pro[treat_cols[0]].str.strip().str.lower() != "none").any()) if treat_cols else None,
        # Overlap with the validation sets planned in PROJECT.md Section 7.
        "validation_overlap": {
            **{g: bool(g in " ".join(df["dataset_id"]).upper()) for g in
               ["GSE168733", "GSE168666", "GSE168667", "GSE168668", "GSE169305", "GSE215943"]},
            "PMID_33664492_NatMed2021": "33664492" in set(df["PMID"]),
        },
        "classification_counts_prostate": pro["classification"].str.split(":").str[0].value_counts().to_dict(),
        "classification_counts_whole_catalogue": all_cls.str.split(":").str[0].value_counts().to_dict(),
    }
    (OUT / "findings.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    lines = [f"# Gate 0c: TISCH2 prostate audit\n\nGenerated {summary['generated_utc']}. Numbers and catalogue text only.\n",
             f"Catalogue: {summary['n_datasets_in_catalogue']} datasets, {summary['n_cancer_types']} cancer-type prefixes.",
             f"Columns: {summary['catalogue_columns']}",
             f"Treatment-like columns used for classification: {treat_cols}",
             f"Prostate datasets (PRAD id): {summary['n_datasets_prad_id']}. Other rows mentioning prostate: {summary['n_datasets_prostate_text_but_not_prad_id']}.\n"]
    for _, r in pro.iterrows():
        lines.append(f"### {r['dataset_id']}")
        for c in df.columns:
            if c != "dataset_id" and str(r[c]).strip():
                lines.append(f"- {c}: {r[c]}")
        lines.append(f"- paper: {r['paper_title']} ({r['paper_journal']})")
        lines.append(f"- classification: {r['classification']}\n")
    lines.append(f"Prostate totals: {summary['prostate_totals']}")
    lines.append(f"Treatment column value counts, whole catalogue: {summary['treatment_column_value_counts_whole_catalogue']}")
    lines.append(f"Whole-catalogue classification counts: {summary['classification_counts_whole_catalogue']}")
    (OUT / "tisch2_prostate.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
