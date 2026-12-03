"""Gate 0b: which prostate cell lines and compounds does LINCS L1000 cover?

Downloads only the small metadata tables (not expression matrices) for both
GEO releases of the Broad LINCS L1000 data, verifies them against the
SHA-512 sums GEO publishes, and reports coverage.

  Phase I   GSE92742  (2017 release, ~1.3M profiles)
  Phase II  GSE70138  (2017-03-06 release, ~0.35M profiles)

Inputs are archived under data/provenance/lincs/<phase>/ with a MANIFEST.json
(retrieval date, URL, bytes, SHA-512, checksum verification status).

Outputs (results/gate0b/):
  findings.json                         all numbers below, machine-readable
  findings.md                           same numbers, plain tables
  prostate_cell_lines_<phase>.csv       cell_info rows with primary_site = prostate
  lines_of_interest_<phase>.csv         PROJECT.md lines: present or absent
  prostate_line_summary_<phase>.csv     signature / compound counts per line
  prostate_compounds_by_line_<phase>.csv  every compound x prostate line, doses, times
  drug_coverage_<phase>.csv             PROJECT.md and Tahoe prostate drugs x prostate lines

No interpretation is written. A signature is one row of sig_info (Level 5
consensus signature). Compounds are pert_type == trt_cp.

Usage (from repo root, inside the vcprostate env):
  python scripts/gate0b_lincs_audit.py            # download if missing, then audit
  python scripts/gate0b_lincs_audit.py --offline  # audit already-archived files only
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import lincs  # noqa: E402

PROV = ROOT / "data" / "provenance" / "lincs"
OUT = ROOT / "results" / "gate0b"

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
PHASES = {
    "phase1_GSE92742": {
        "base": f"{GEO}/GSE92nnn/GSE92742/suppl/",
        "cell_info": "GSE92742_Broad_LINCS_cell_info.txt.gz",
        "pert_info": "GSE92742_Broad_LINCS_pert_info.txt.gz",
        "sig_info": "GSE92742_Broad_LINCS_sig_info.txt.gz",
        "sums": "GSE92742_SHA512SUMS.txt.gz",
        "readme": "GSE92742_Broad_LINCS_README.pdf",
    },
    "phase2_GSE70138": {
        "base": f"{GEO}/GSE70nnn/GSE70138/suppl/",
        "cell_info": "GSE70138_Broad_LINCS_cell_info_2017-04-28.txt.gz",
        "pert_info": "GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz",
        "sig_info": "GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz",
        "sums": "GSE70138_SHA512SUMS.txt.gz",
        "readme": "GSE70138_Broad_LINCS_README.pdf",
    },
}

# Drugs named in PROJECT.md Section 7 (drug selection) ...
PROJECT_DRUGS = ["abiraterone", "enzalutamide", "docetaxel", "cabazitaxel", "olaparib"]
# ... and the prostate drugs named in Section 6 (Gate 0) as profiled in Tahoe.
TAHOE_PROSTATE_DRUGS = ["goserelin", "flutamide", "bicalutamide"]
ALL_DRUGS = PROJECT_DRUGS + [d for d in TAHOE_PROSTATE_DRUGS if d not in PROJECT_DRUGS]


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha512_file(path: Path) -> str:
    h = hashlib.sha512()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path) -> None:
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with dest.open("wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)


def parse_sums(path: Path) -> dict[str, str]:
    """GEO SHA512SUMS: lines of '<hash>  <filename>' (gzip-compressed)."""
    text = gzip.open(path, "rt", encoding="utf-8", errors="replace").read()
    sums = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 2:
            sums[parts[-1].lstrip("*")] = parts[0].lower()
    return sums


def fetch_phase(phase: str, spec: dict, offline: bool) -> dict:
    d = PROV / phase
    d.mkdir(parents=True, exist_ok=True)
    manifest_path = d / "MANIFEST.json"
    old = json.loads(manifest_path.read_text()) if manifest_path.exists() else {"files": {}}
    files = {}
    for key in ("cell_info", "pert_info", "sig_info", "sums", "readme"):
        name = spec[key]
        dest = d / name
        url = spec["base"] + name
        if not dest.exists():
            if offline:
                raise SystemExit(f"--offline but {dest} is missing")
            print(f"downloading {name}")
            download(url, dest)
            retrieved = now()
        else:
            retrieved = old["files"].get(key, {}).get("retrieved_utc", "unknown (file pre-existed)")
        files[key] = {
            "file": name,
            "url": url,
            "retrieved_utc": retrieved,
            "bytes": dest.stat().st_size,
            "sha512": sha512_file(dest),
        }
    # Verify against the SHA512SUMS published with the series.
    sums = parse_sums(d / spec["sums"])
    for key, info in files.items():
        if key == "sums":
            info["verified"] = "n/a (is the checksum file)"
            continue
        want = sums.get(info["file"])
        if want is None:
            info["verified"] = "not listed in SHA512SUMS"
        elif want == info["sha512"]:
            info["verified"] = "match"
        else:
            raise SystemExit(f"CHECKSUM MISMATCH for {info['file']}: published {want[:16]}..., got {info['sha512'][:16]}...")
    manifest = {"phase": phase, "files": files}
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, low_memory=False, keep_default_na=True)


def audit_phase(phase: str, spec: dict) -> dict:
    d = PROV / phase
    cell_info = read_table(d / spec["cell_info"])
    pert_info = read_table(d / spec["pert_info"])
    sig_info = read_table(d / spec["sig_info"])

    prostate = lincs.prostate_cell_lines(cell_info)
    pids = list(prostate["cell_id"])
    interest = lincs.lines_of_interest_in(cell_info)
    summary = lincs.per_line_summary(sig_info, pids)
    by_line = lincs.compounds_by_line(sig_info, pids)
    cov = lincs.drug_coverage(sig_info, pert_info, ALL_DRUGS, pids)
    detail = drug_detail(sig_info, pert_info, pids)
    detail.to_csv(OUT / f"drug_dose_time_detail_{phase}.csv", index=False)

    prostate.to_csv(OUT / f"prostate_cell_lines_{phase}.csv", index=False)
    interest.to_csv(OUT / f"lines_of_interest_{phase}.csv", index=False)
    summary.drop(columns=["n_signatures_by_pert_type"]).to_csv(OUT / f"prostate_line_summary_{phase}.csv", index=False)
    by_line.to_csv(OUT / f"prostate_compounds_by_line_{phase}.csv", index=False)
    cov.to_csv(OUT / f"drug_coverage_{phase}.csv", index=False)

    # Lines the name list finds that primary_site does not call prostate, and
    # the reverse, so a metadata gap is visible rather than silently resolved.
    named = set(interest[interest.found]["cell_id"])
    site_set = set(pids)
    # Phase-wide totals for context.
    cp = lincs.compound_signatures(sig_info)

    return {
        "phase": phase,
        "tables": {
            "cell_info_rows": len(cell_info),
            "pert_info_rows": len(pert_info),
            "sig_info_rows": len(sig_info),
            "cell_info_columns": list(cell_info.columns),
            "sig_info_columns": list(sig_info.columns),
            "pert_info_columns": list(pert_info.columns),
        },
        "totals": {
            "n_cell_lines": int(cell_info["cell_id"].nunique()),
            "n_compound_signatures_all_lines": int(len(cp)),
            "n_unique_compounds_all_lines_by_pert_id": int(cp["pert_id"].nunique()),
            "sig_info_pert_type_counts": {k: int(v) for k, v in sig_info["pert_type"].value_counts().items()},
            "primary_site_counts": {k: int(v) for k, v in cell_info["primary_site"].fillna("<missing>").value_counts().items()},
        },
        "prostate_by_primary_site": {
            "n": len(pids),
            "cell_ids": pids,
            "rows": prostate.fillna("").to_dict(orient="records"),
        },
        "lines_of_interest": interest.fillna("").to_dict(orient="records"),
        "name_match_not_prostate_site": sorted(named - site_set),
        "prostate_site_not_in_name_list": sorted(site_set - named),
        "per_line_summary": [
            {**r, "n_signatures_by_pert_type": {k: int(v) for k, v in r["n_signatures_by_pert_type"].items()}}
            for r in summary.to_dict(orient="records")
        ],
        "n_compound_signatures_in_prostate_lines": int(by_line["n_signatures"].sum()),
        "n_unique_compounds_any_prostate_line_by_pert_id": int(by_line["pert_id"].nunique()),
        "drug_coverage": cov.to_dict(orient="records"),
        "_frames": {"summary": summary, "interest": interest, "cov": cov, "by_line": by_line, "detail": detail},
    }


def md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        # Source tables contain literal '|' in some values (e.g. 'carcinoma| prostate').
        lines.append("| " + " | ".join(str(r[c]).replace("|", "/") for c in cols) + " |")
    return "\n".join(lines)


def drug_detail(sig_info: pd.DataFrame, pert_info: pd.DataFrame, cell_ids: list[str]) -> pd.DataFrame:
    """Dose and time of every signature for the searched drugs in prostate lines."""
    by_line = lincs.compounds_by_line(sig_info, cell_ids)
    rows = []
    for drug in ALL_DRUGS:
        ids = set(lincs.find_drug_pert_ids(pert_info, drug)["pert_id"])
        hit = by_line[by_line["pert_id"].isin(ids)].copy()
        hit.insert(0, "drug", drug)
        rows.append(hit)
    return pd.concat(rows, ignore_index=True)


def write_compound_union(frames: dict[str, dict]) -> int:
    """One row per compound present in any prostate line, with signature counts
    per (phase, line). This is the exhaustive 'which compounds' answer."""
    parts = []
    for phase, fr in frames.items():
        b = fr["by_line"][["pert_id", "pert_iname", "cell_id", "n_signatures"]].copy()
        b["col"] = phase.split("_")[0] + "_" + b["cell_id"]
        parts.append(b)
    allb = pd.concat(parts, ignore_index=True)
    wide = allb.pivot_table(index=["pert_id"], columns="col", values="n_signatures", aggfunc="sum", fill_value=0)
    names = allb.groupby("pert_id")["pert_iname"].agg(lambda s: "|".join(sorted(set(s.dropna()))))
    wide.insert(0, "pert_iname", names)
    wide = wide.reset_index().sort_values("pert_iname", key=lambda s: s.str.lower())
    wide.to_csv(OUT / "prostate_compounds_union.csv", index=False)
    return len(wide)


def combined_across_phases(frames: dict[str, dict]) -> dict:
    """Union of compounds (by pert_id) per prostate line across both GEO releases."""
    per_line: dict[str, set] = {}
    sig_counts: dict[str, int] = {}
    for fr in frames.values():
        for _, r in fr["by_line"].iterrows():
            per_line.setdefault(r["cell_id"], set()).add(r["pert_id"])
            sig_counts[r["cell_id"]] = sig_counts.get(r["cell_id"], 0) + int(r["n_signatures"])
    union_all = set().union(*per_line.values()) if per_line else set()
    return {
        "per_line_unique_compounds_union_of_phases": {k: len(v) for k, v in sorted(per_line.items())},
        "per_line_compound_signatures_sum_of_phases": dict(sorted(sig_counts.items())),
        "unique_compounds_any_prostate_line_union_of_phases": len(union_all),
    }


def write_markdown(results: dict, manifests: dict) -> None:
    out = [f"# Gate 0b: LINCS L1000 prostate coverage\n\nGenerated {now()} by scripts/gate0b_lincs_audit.py. Numbers only.\n"]
    for phase, res in results.items():
        f = res["_frames"]
        out.append(f"\n## {phase}\n")
        for k, v in manifests[phase]["files"].items():
            out.append(f"- {v['file']}: {v['bytes']:,} bytes, retrieved {v['retrieved_utc']}, SHA-512 check: {v['verified']}")
        t, tot = res["tables"], res["totals"]
        out.append(
            f"\nTables: cell_info {t['cell_info_rows']} rows, pert_info {t['pert_info_rows']} rows, sig_info {t['sig_info_rows']} rows."
            f"\nAll lines: {tot['n_cell_lines']}. Compound signatures (all lines): {tot['n_compound_signatures_all_lines']}. "
            f"Unique compounds (pert_id, all lines): {tot['n_unique_compounds_all_lines_by_pert_id']}."
        )
        out.append(f"\nsig_info pert_type counts: {tot['sig_info_pert_type_counts']}")
        out.append(f"\n### Prostate cell lines by primary_site (n = {res['prostate_by_primary_site']['n']})\n")
        pr = pd.DataFrame(res["prostate_by_primary_site"]["rows"])
        keep = [c for c in ("cell_id", "cell_type", "primary_site", "subtype", "cell_lineage", "modification", "sample_type") if c in pr.columns]
        out.append(md_table(pr[keep]) if len(pr) else "none")
        out.append("\n### Per-line signature and compound counts\n")
        s = f["summary"].drop(columns=["n_signatures_by_pert_type"])
        out.append(md_table(s))
        out.append("\nSignatures by perturbation type per prostate line:\n")
        for r in res["per_line_summary"]:
            out.append(f"- {r['cell_id']}: {r['n_signatures_by_pert_type']}")
        out.append("\n### PROJECT.md lines of interest (name match)\n")
        out.append(md_table(f["interest"]))
        out.append(f"\nName match but primary_site not prostate: {res['name_match_not_prostate_site']}")
        out.append(f"\nprimary_site prostate but not in name list: {res['prostate_site_not_in_name_list']}")
        out.append(
            f"\nCompound signatures in prostate lines: {res['n_compound_signatures_in_prostate_lines']}. "
            f"Unique compounds in any prostate line (pert_id): {res['n_unique_compounds_any_prostate_line_by_pert_id']}."
        )
        out.append("\n### Drug coverage (signature counts)\n")
        cov = f["cov"]
        wide = cov.pivot_table(index="drug", columns="cell_id", values="n_signatures", aggfunc="sum").reindex(ALL_DRUGS)
        wide.insert(0, "in_pert_info", cov.groupby("drug")["in_pert_info"].first().reindex(ALL_DRUGS))
        wide.insert(1, "pert_ids", cov.groupby("drug")["pert_ids"].first().reindex(ALL_DRUGS))
        out.append(md_table(wide.reset_index()))
        out.append("\nDose and time of each searched-drug signature in prostate lines:\n")
        det = f["detail"]
        out.append(md_table(det) if len(det) else "none")
    comb = combined_across_phases({p: r["_frames"] for p, r in results.items()})
    out.append("\n## Both releases combined (union by pert_id)\n")
    out.append(f"Unique compounds per prostate line: {comb['per_line_unique_compounds_union_of_phases']}")
    out.append(f"\nCompound signatures per prostate line (sum of phases): {comb['per_line_compound_signatures_sum_of_phases']}")
    out.append(f"\nUnique compounds in any prostate line: {comb['unique_compounds_any_prostate_line_union_of_phases']}")
    out.append("\nFull compound list: results/gate0b/prostate_compounds_union.csv (one row per compound, signature counts per phase and line).")
    (OUT / "findings.md").write_text("\n".join(out) + "\n", encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true", help="use archived files only; do not download")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    manifests, results = {}, {}
    for phase, spec in PHASES.items():
        manifests[phase] = fetch_phase(phase, spec, args.offline)
        results[phase] = audit_phase(phase, spec)

    serialisable = {
        "generated_utc": now(),
        "drugs_searched": {"PROJECT.md section 7": PROJECT_DRUGS, "Tahoe prostate drugs (section 6)": TAHOE_PROSTATE_DRUGS},
        "manifests": manifests,
        "combined_across_phases": combined_across_phases({p: r["_frames"] for p, r in results.items()}),
        "phases": {p: {k: v for k, v in r.items() if k != "_frames"} for p, r in results.items()},
    }
    (OUT / "findings.json").write_text(json.dumps(serialisable, indent=2, default=str), encoding="utf-8")
    n_union = write_compound_union({p: r["_frames"] for p, r in results.items()})
    print(f"compound union rows written: {n_union}")
    write_markdown(results, manifests)
    print((OUT / "findings.md").read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
