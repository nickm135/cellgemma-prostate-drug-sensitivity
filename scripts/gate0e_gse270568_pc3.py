"""Gate 0e: scoped check of GSE270568 (archived GEO sample metadata only, no data download).

Parses data/provenance/validation_metadata/GSE270568_samples_brief.txt and reports, per cell line
and treatment, how many GEO samples (single cells for Smart-seq2 plate data) there are, with the
PC3 control structure, assay chemistry and release date.

Outputs: results/gate0e/gse270568_samples.csv, gse270568_pc3_summary.json
Usage (repo root, vcprostate env): python scripts/gate0e_gse270568_pc3.py
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "provenance" / "validation_metadata" / "GSE270568_samples_brief.txt"
OUT = ROOT / "results" / "gate0e"


def parse(path: Path) -> pd.DataFrame:
    rows, cur = [], None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("^SAMPLE"):
            cur = defaultdict(list)
            rows.append(cur)
            cur["gsm"].append(line.split("=")[1].strip())
            continue
        if cur is None or not line.startswith("!Sample_"):
            continue
        key, _, val = line[1:].partition(" = ")
        if key == "Sample_characteristics_ch1":
            k, _, v = val.partition(": ")
            cur[k.strip()].append(v.strip())
        else:
            cur[key].append(val.strip())
    flat = [{k: "; ".join(v) for k, v in r.items()} for r in rows]
    return pd.DataFrame(flat).fillna("")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    df = parse(SRC)
    keep = ["gsm", "Sample_title", "cell line", "treatment", "Sample_source_name_ch1", "Sample_status",
            "Sample_extract_protocol_ch1", "Sample_library_source", "Sample_platform_id",
            "Sample_instrument_model", "Sample_treatment_protocol_ch1", "Sample_description"]
    df = df[[c for c in keep if c in df.columns]]
    df.to_csv(OUT / "gse270568_samples.csv", index=False)
    print("samples:", len(df))
    print("cell lines:", df["cell line"].value_counts().to_dict())
    print("library_source:", df["Sample_library_source"].value_counts().to_dict())
    print("extract protocol:", df["Sample_extract_protocol_ch1"].value_counts().to_dict())
    print("status:", df["Sample_status"].value_counts().to_dict())
    pc3 = df[df["cell line"].str.upper().str.replace("-", "").str.contains("PC3")]
    print("\nPC3 rows:", len(pc3))
    tab = pc3.groupby("treatment").size().rename("n_samples")
    print(tab.to_string())
    print("\nPC3 treatment protocols:", pc3["Sample_treatment_protocol_ch1"].value_counts().to_dict())
    print("PC3 title examples:", list(pc3["Sample_title"].head(8)))
    summ = {
        "n_samples_all": int(len(df)),
        "cell_lines": df["cell line"].value_counts().to_dict(),
        "pc3_samples": int(len(pc3)),
        "pc3_by_treatment": tab.to_dict(),
        "library_source": df["Sample_library_source"].value_counts().to_dict(),
        "extract_protocol": df["Sample_extract_protocol_ch1"].value_counts().to_dict(),
        "release": df["Sample_status"].value_counts().to_dict(),
        "pc3_treatment_protocols": pc3["Sample_treatment_protocol_ch1"].value_counts().to_dict(),
    }
    (OUT / "gse270568_pc3_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
