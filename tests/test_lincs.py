"""Unit tests for the Gate 0b helpers on tiny hand-built fixtures."""
import pandas as pd

from vcprostate import lincs


def cell_info():
    return pd.DataFrame(
        {
            "cell_id": ["PC3", "VCAP", "A375", "LNCAP", "DU145"],
            "base_cell_id": ["PC3", "VCAP", "A375", "LNCAP", "DU145"],
            "cell_type": ["cancer", "cancer", "cancer", "cancer", "cancer"],
            "primary_site": ["Prostate", "prostate", "skin", None, " prostate "],
        }
    )


def sig_info():
    return pd.DataFrame(
        {
            "sig_id": [f"s{i}" for i in range(7)],
            "pert_id": ["BRD-1", "BRD-1", "BRD-2", "BRD-2", "CGS-1", "BRD-3", "BRD-1"],
            "pert_iname": ["docetaxel", "docetaxel", "olaparib", "olaparib", "KRAS", "other", "docetaxel"],
            "pert_type": ["trt_cp", "trt_cp", "trt_cp", "trt_cp", "trt_sh", "trt_cp", "trt_cp"],
            "cell_id": ["PC3", "PC3", "VCAP", "A375", "PC3", "PC3", "A375"],
            "pert_idose": ["10 uM", "1 uM", "10 uM", "10 uM", "-666", "10 uM", "10 uM"],
            "pert_itime": ["24 h"] * 7,
        }
    )


def pert_info():
    return pd.DataFrame(
        {
            "pert_id": ["BRD-1", "BRD-2", "BRD-9"],
            "pert_iname": ["docetaxel", "olaparib", "Taxotere-like"],
            "compound_aliases": ["", "", "cabazitaxel|jevtana"],
        }
    )


def test_norm():
    assert lincs.norm("PC-3") == "PC3"
    assert lincs.norm("C4-2B") == "C42B"


def test_prostate_by_primary_site_handles_case_and_whitespace():
    got = set(lincs.prostate_cell_lines(cell_info())["cell_id"])
    assert got == {"PC3", "VCAP", "DU145"}  # LNCAP has missing site: not guessed


def test_lines_of_interest_reports_absence():
    res = lincs.lines_of_interest_in(cell_info())
    found = set(res[res.found]["label"])
    assert {"PC3", "VCaP", "LNCaP", "DU145"} <= found
    assert not res[res.label == "22Rv1"].iloc[0]["found"]
    assert not res[res.label == "NCI-H660"].iloc[0]["found"]


def test_per_line_summary_counts_compounds_only_for_compound_fields():
    s = lincs.per_line_summary(sig_info(), ["PC3", "VCAP"]).set_index("cell_id")
    assert s.loc["PC3", "n_signatures_all_types"] == 4
    assert s.loc["PC3", "n_compound_signatures"] == 3
    assert s.loc["PC3", "n_unique_compounds_by_pert_id"] == 2  # BRD-1, BRD-3
    assert s.loc["VCAP", "n_compound_signatures"] == 1


def test_compounds_by_line_excludes_other_lines_and_shrna():
    out = lincs.compounds_by_line(sig_info(), ["PC3"])
    assert set(out["cell_id"]) == {"PC3"}
    assert "KRAS" not in set(out["pert_iname"])
    row = out[out.pert_iname == "docetaxel"].iloc[0]
    assert row["n_signatures"] == 2
    assert row["doses"] == "1 uM|10 uM"


def test_drug_matching_is_exact_not_substring():
    m = lincs.find_drug_pert_ids(pert_info(), "docetaxel")
    assert list(m["pert_id"]) == ["BRD-1"]
    assert lincs.find_drug_pert_ids(pert_info(), "taxel").empty


def test_drug_matching_by_alias_is_labelled():
    m = lincs.find_drug_pert_ids(pert_info(), "cabazitaxel")
    assert list(m["pert_id"]) == ["BRD-9"]
    assert list(m["match_method"]) == ["compound_aliases"]


def test_drug_coverage_reports_zero_and_missing_drugs():
    cov = lincs.drug_coverage(sig_info(), pert_info(), ["docetaxel", "enzalutamide"], ["PC3", "VCAP"])
    d = cov[cov.drug == "docetaxel"].set_index("cell_id")
    assert d.loc["PC3", "n_signatures"] == 2
    assert d.loc["VCAP", "n_signatures"] == 0
    assert d.loc["<any line>", "n_signatures"] == 3  # PC3 x2 + A375 x1
    e = cov[cov.drug == "enzalutamide"]
    assert not e["in_pert_info"].any()
    assert (e["n_signatures"] == 0).all()
