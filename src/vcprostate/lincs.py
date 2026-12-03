"""Pure helpers for the Gate 0b LINCS L1000 coverage audit.

No network, no file writes. Everything here is unit-tested on tiny fixtures
in tests/test_lincs.py so the audit script can be trusted on the real tables.
"""
from __future__ import annotations

import re
from typing import Iterable

import pandas as pd

COMPOUND_PERT_TYPE = "trt_cp"

# Lines named in PROJECT.md (validation sets, AR axis) with common aliases.
# Keys are the canonical label used in reports; values are aliases. All are
# compared after norm(), so punctuation and case do not matter.
LINES_OF_INTEREST: dict[str, list[str]] = {
    "LNCaP": ["LNCAP", "LNCaP clone FGC", "LNCAP-FGC"],
    "VCaP": ["VCAP"],
    "C4-2": ["C42", "C4-2B", "C42B"],
    "22Rv1": ["22RV1", "CWR22Rv1"],
    "PC3": ["PC-3"],
    "DU145": ["DU-145"],
    "NCI-H660": ["NCIH660", "H660"],
    "LAPC4": ["LAPC-4"],
    "MDA-PCa-2b": ["MDAPCA2B"],
}


def norm(s: object) -> str:
    """Upper-case alphanumerics only: 'PC-3' -> 'PC3'."""
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


def prostate_cell_lines(cell_info: pd.DataFrame) -> pd.DataFrame:
    """Rows of cell_info whose primary_site is prostate (case-insensitive)."""
    site = cell_info["primary_site"].fillna("").str.strip().str.lower()
    return cell_info[site == "prostate"].copy()


def lines_of_interest_in(cell_info: pd.DataFrame) -> pd.DataFrame:
    """For each line of interest, which cell_info rows match it by name.

    Matches on normalised cell_id, base_cell_id (when present) and cell_type.
    Returns one row per (label, cell_id) match, plus one row with cell_id=None
    for labels with no match, so absence is reported rather than dropped.
    """
    cols = [c for c in ("cell_id", "base_cell_id", "cell_type") if c in cell_info.columns]
    out = []
    for label, aliases in LINES_OF_INTEREST.items():
        keys = {norm(label), *(norm(a) for a in aliases)}
        mask = pd.Series(False, index=cell_info.index)
        for c in cols:
            mask |= cell_info[c].map(norm).isin(keys)
        hit = cell_info[mask]
        if hit.empty:
            out.append({"label": label, "cell_id": None, "primary_site": None, "found": False})
        else:
            for _, r in hit.iterrows():
                out.append(
                    {
                        "label": label,
                        "cell_id": r["cell_id"],
                        "primary_site": r.get("primary_site"),
                        "found": True,
                    }
                )
    return pd.DataFrame(out)


def compound_signatures(sig_info: pd.DataFrame) -> pd.DataFrame:
    return sig_info[sig_info["pert_type"] == COMPOUND_PERT_TYPE].copy()


def per_line_summary(sig_info: pd.DataFrame, cell_ids: Iterable[str]) -> pd.DataFrame:
    """Signature and compound counts per cell line, by perturbation type.

    A signature is one row of sig_info (a Level 5 consensus signature).
    """
    cell_ids = list(cell_ids)
    sub = sig_info[sig_info["cell_id"].isin(cell_ids)]
    rows = []
    for cid in cell_ids:
        s = sub[sub["cell_id"] == cid]
        cp = s[s["pert_type"] == COMPOUND_PERT_TYPE]
        rows.append(
            {
                "cell_id": cid,
                "n_signatures_all_types": len(s),
                "n_compound_signatures": len(cp),
                "n_unique_compounds_by_pert_id": cp["pert_id"].nunique(),
                "n_unique_compounds_by_pert_iname": cp["pert_iname"].nunique(),
                "n_signatures_by_pert_type": dict(s["pert_type"].value_counts()),
            }
        )
    return pd.DataFrame(rows)


def compounds_by_line(sig_info: pd.DataFrame, cell_ids: Iterable[str]) -> pd.DataFrame:
    """One row per (cell line, compound) with signature count, doses, times."""
    cp = compound_signatures(sig_info)
    cp = cp[cp["cell_id"].isin(list(cell_ids))]
    dose_col = "pert_idose" if "pert_idose" in cp.columns else None
    time_col = "pert_itime" if "pert_itime" in cp.columns else None

    def uniq(series: pd.Series) -> str:
        return "|".join(sorted(set(series.dropna().astype(str))))

    g = cp.groupby(["cell_id", "pert_id", "pert_iname"], dropna=False)
    out = g.size().rename("n_signatures").reset_index()
    if dose_col:
        out["doses"] = g[dose_col].apply(uniq).values
    if time_col:
        out["times"] = g[time_col].apply(uniq).values
    return out.sort_values(["cell_id", "pert_iname"]).reset_index(drop=True)


def find_drug_pert_ids(pert_info: pd.DataFrame, drug: str) -> pd.DataFrame:
    """pert_info rows matching a drug name.

    Exact (case-insensitive) match on pert_iname, or on any pipe/semicolon/comma
    separated entry of compound_aliases if that column exists. The match method
    is recorded so a reviewer can see why a row was included. Substring matches
    are deliberately NOT used: they would pull in salts and unrelated names.
    """
    key = drug.strip().lower()
    inames = pert_info["pert_iname"].fillna("").str.strip().str.lower()
    by_name = pert_info[inames == key].assign(match_method="pert_iname")
    parts = [by_name]
    if "compound_aliases" in pert_info.columns:
        alias_sets = pert_info["compound_aliases"].fillna("").map(
            lambda s: {a.strip().lower() for a in re.split(r"[|;,]", s) if a.strip()}
        )
        by_alias = pert_info[alias_sets.map(lambda a: key in a) & (inames != key)].assign(
            match_method="compound_aliases"
        )
        parts.append(by_alias)
    return pd.concat(parts, ignore_index=True)


def drug_coverage(
    sig_info: pd.DataFrame, pert_info: pd.DataFrame, drugs: Iterable[str], cell_ids: Iterable[str]
) -> pd.DataFrame:
    """Per drug and prostate line: does LINCS hold any signature, and how many.

    Every (drug, line) pair is reported, with zero where absent, and drugs
    absent from pert_info entirely are marked in_pert_info=False.
    """
    cell_ids = list(cell_ids)
    cp = compound_signatures(sig_info)
    rows = []
    for drug in drugs:
        m = find_drug_pert_ids(pert_info, drug)
        ids = set(m["pert_id"]) if len(m) else set()
        methods = "|".join(sorted(set(m["match_method"]))) if len(m) else ""
        any_line = cp[cp["pert_id"].isin(ids)]
        for cid in cell_ids:
            n = int(((any_line["cell_id"] == cid)).sum())
            rows.append(
                {
                    "drug": drug,
                    "in_pert_info": bool(ids),
                    "pert_ids": "|".join(sorted(ids)),
                    "match_method": methods,
                    "cell_id": cid,
                    "n_signatures": n,
                }
            )
        rows.append(
            {
                "drug": drug,
                "in_pert_info": bool(ids),
                "pert_ids": "|".join(sorted(ids)),
                "match_method": methods,
                "cell_id": "<any line>",
                "n_signatures": int(len(any_line)),
            }
        )
    return pd.DataFrame(rows)
