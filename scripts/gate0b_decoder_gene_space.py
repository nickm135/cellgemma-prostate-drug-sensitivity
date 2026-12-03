"""Gate 0b follow-up: what gene space is CellGemma's `l1000` ExpressionDecoder in?

Compares the gene symbols in decoders/l1000/mean_delta_global.json (archived in
data/provenance/cellgemma_l1000_decoder/) with the LINCS L1000 gene tables:

  landmark genes       pr_is_lm   = 1   (978, directly measured)
  best inferred genes  pr_is_bing = 1   (inferred; with landmarks makes the 12,328 space)

The LINCS gene_info tables are small and are downloaded here from GEO and
verified against the SHA-512 sums that gate0b_lincs_audit.py already archived.

Output: results/gate0b/decoder_gene_space.json and decoder_gene_space.md.
Numbers only; no interpretation.

Usage (repo root, vcprostate env, after gate0b_lincs_audit.py):
  python scripts/gate0b_decoder_gene_space.py
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
PROV = ROOT / "data" / "provenance"
DECODER = PROV / "cellgemma_l1000_decoder" / "mean_delta_global.json"
OUT = ROOT / "results" / "gate0b"

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
SOURCES = {
    "phase1_GSE92742": {
        "dir": PROV / "lincs" / "phase1_GSE92742",
        "base": f"{GEO}/GSE92nnn/GSE92742/suppl/",
        "sums": "GSE92742_SHA512SUMS.txt.gz",
        "files": {
            "gene_info": "GSE92742_Broad_LINCS_gene_info.txt.gz",
            "gene_info_delta_landmark": "GSE92742_Broad_LINCS_gene_info_delta_landmark.txt.gz",
        },
    },
    "phase2_GSE70138": {
        "dir": PROV / "lincs" / "phase2_GSE70138",
        "base": f"{GEO}/GSE70nnn/GSE70138/suppl/",
        "sums": "GSE70138_SHA512SUMS.txt.gz",
        "files": {"gene_info": "GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz"},
    },
}


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha512_file(p: Path) -> str:
    h = hashlib.sha512()
    h.update(p.read_bytes())
    return h.hexdigest()


def parse_sums(p: Path) -> dict[str, str]:
    out = {}
    for line in gzip.open(p, "rt", encoding="utf-8", errors="replace").read().splitlines():
        parts = line.split()
        if len(parts) >= 2:
            out[parts[-1].lstrip("*")] = parts[0].lower()
    return out


def fetch(phase: str, spec: dict) -> dict:
    sums = parse_sums(spec["dir"] / spec["sums"])
    info = {}
    for key, name in spec["files"].items():
        dest = spec["dir"] / name
        if not dest.exists():
            r = requests.get(spec["base"] + name, timeout=120)
            r.raise_for_status()
            dest.write_bytes(r.content)
            retrieved = now()
        else:
            retrieved = "pre-existing"
        got = sha512_file(dest)
        want = sums.get(name)
        status = "not listed" if want is None else ("match" if want == got else "MISMATCH")
        if status == "MISMATCH":
            raise SystemExit(f"checksum mismatch: {name}")
        info[key] = {"file": name, "bytes": dest.stat().st_size, "sha512": got, "sha512_check": status, "retrieved_utc": retrieved}
    (spec["dir"] / "MANIFEST_gene_info.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
    return info


def classify(decoder_genes: set[str], gi: pd.DataFrame) -> dict:
    gi = gi.copy()
    gi["sym"] = gi["pr_gene_symbol"].str.upper()
    lm = set(gi.loc[gi["pr_is_lm"].astype(str) == "1", "sym"])
    bing = set(gi.loc[gi["pr_is_bing"].astype(str) == "1", "sym"])
    allg = set(gi["sym"])
    in_lm = decoder_genes & lm
    in_bing = decoder_genes & bing
    other_in_table = (decoder_genes & allg) - lm - bing
    not_in_table = decoder_genes - allg
    return {
        "lincs_table_genes": len(allg),
        "lincs_landmark_genes": len(lm),
        "lincs_best_inferred_genes": len(bing),
        "decoder_genes": len(decoder_genes),
        "decoder_genes_landmark": len(in_lm),
        "decoder_genes_best_inferred": len(in_bing),
        "decoder_genes_in_table_neither_flag": len(other_in_table),
        "decoder_genes_not_in_lincs_table": len(not_in_table),
        "landmark_genes_covered_by_decoder": len(in_lm),
        "landmark_genes_missing_from_decoder": sorted(lm - decoder_genes),
        "best_inferred_genes_missing_from_decoder": len(bing - decoder_genes),
        "example_decoder_genes_not_in_lincs_table": sorted(not_in_table)[:25],
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    decoder = json.loads(DECODER.read_text(encoding="utf-8"))
    dgenes = {g.upper() for g in decoder}
    result = {
        "generated_utc": now(),
        "decoder_file": str(DECODER.relative_to(ROOT)),
        "decoder_n_entries": len(decoder),
        "decoder_n_unique_symbols_uppercased": len(dgenes),
        "phases": {},
    }
    for phase, spec in SOURCES.items():
        info = fetch(phase, spec)
        gi = pd.read_csv(spec["dir"] / spec["files"]["gene_info"], sep="\t", dtype=str, low_memory=False)
        r = classify(dgenes, gi)
        r["gene_info_columns"] = list(gi.columns)
        r["files"] = info
        result["phases"][phase] = r
    # Cross-check: Phase I delta_landmark file (the 978 landmarks as published).
    dl = pd.read_csv(
        SOURCES["phase1_GSE92742"]["dir"] / SOURCES["phase1_GSE92742"]["files"]["gene_info_delta_landmark"],
        sep="\t", dtype=str,
    )
    result["delta_landmark_file_rows"] = len(dl)
    (OUT / "decoder_gene_space.json").write_text(json.dumps(result, indent=2), encoding="utf-8")

    lines = [f"# CellGemma l1000 decoder gene space\n\nGenerated {result['generated_utc']}. Numbers only.\n",
             f"Decoder: {result['decoder_n_entries']} entries, {result['decoder_n_unique_symbols_uppercased']} unique symbols (upper-cased).\n"]
    for phase, r in result["phases"].items():
        lines.append(f"\n## vs {phase} gene_info\n")
        for k in ("lincs_table_genes", "lincs_landmark_genes", "lincs_best_inferred_genes", "decoder_genes",
                  "decoder_genes_landmark", "decoder_genes_best_inferred", "decoder_genes_in_table_neither_flag",
                  "decoder_genes_not_in_lincs_table", "best_inferred_genes_missing_from_decoder"):
            lines.append(f"- {k}: {r[k]}")
        lines.append(f"- landmark genes missing from decoder: {len(r['landmark_genes_missing_from_decoder'])} {r['landmark_genes_missing_from_decoder']}")
        lines.append(f"- example decoder genes not in LINCS table: {r['example_decoder_genes_not_in_lincs_table']}")
    lines.append(f"\ndelta_landmark file rows: {result['delta_landmark_file_rows']}")
    (OUT / "decoder_gene_space.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
