"""Task 3.3 (D3, D11, D19): the family tier is derived by code from a committed measurement file.

The tier describes the family model's own evidence. The call status describes the call's
measurement. Neither implies the other.
"""

import csv
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "resources" / "sorting_hat" / "family_table.tsv"
MEASURE = ROOT / "resources" / "sorting_hat" / "family_measure.tsv"


def row(**over):
    """A per-family measurement row that derives ``estimated``: 25/25, 22/22, narrow intervals."""
    base = {
        "pfam_acc": "PF00001",
        "name": "X",
        "measure_basis": "per_family_reviewed",
        "denominator": "family_members",
        "n_pos": "25",
        "pos_hits": "",
        "pos_denominator": "",
        "coverage": "",
        "n_neg": "25",
        "n_clusters_pos": "22",
        "n_clusters_neg": "22",
        "neg_hits": "1",
        "neg_clusters_hit": "1",
        "negative_basis": "curated",
        "sensitivity": "0.9",
        "sens_lo": "0.85",
        "sens_hi": "0.95",
        "specificity": "0.9",
        "spec_lo": "0.85",
        "spec_hi": "0.95",
        "n_pos_in_reference": "0",
        "n_pos_unknown": "0",
    }
    base.update(over)
    return base


# ---- derivation ---------------------------------------------------------------------------------


def test_a_reviewed_per_family_measure_with_enough_data_is_estimated():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row()) == "estimated"


def test_the_same_measure_on_shared_descriptive_sets_is_capped_at_smoke():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row(measure_basis="descriptive_shared_sets")) == "smoke"


def test_five_and_five_derive_smoke():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row(n_pos="5", n_neg="5", n_clusters_pos="5", n_clusters_neg="5")) == "smoke"


def test_no_row_derives_untested():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(None) == "untested"


def test_no_positive_or_no_negative_derives_untested():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row(n_pos="0")) == "untested"
    assert derive_tier(row(n_neg="0")) == "untested"


def test_a_row_without_n_clusters_pos_derives_at_most_smoke():
    """FD-A3: the E1 positives are not clustered, so the floor must not be skipped."""
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row(n_clusters_pos="")) == "smoke"
    assert derive_tier(row(n_clusters_neg="")) == "smoke"


def test_negatives_that_are_not_curated_derive_at_most_smoke():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row(negative_basis="assumed")) == "smoke"


def test_positives_that_are_mostly_in_reference_or_unknown_cap_the_tier_at_smoke():
    from cellsurface_sorting_hat.family_tier import derive_tier

    assert derive_tier(row(n_pos_in_reference="20")) == "smoke"
    assert derive_tier(row(n_pos_unknown="20")) == "smoke"
    assert derive_tier(row(n_pos_in_reference="6", n_pos_unknown="6")) == "estimated"


def test_an_unknown_measure_basis_is_refused():
    from cellsurface_sorting_hat.family_tier import derive_tier

    with pytest.raises(ValueError, match="measure_basis"):
        derive_tier(row(measure_basis="vibes"))


def test_a_descriptive_row_counts_the_hits_as_positives():
    """A descriptive row has no member list of its own: the E1 hits are its positives (D19)."""
    from cellsurface_sorting_hat.family_tier import derive_tier

    descriptive = row(
        measure_basis="descriptive_shared_sets",
        denominator="e1_adhesins_all_classes",
        n_pos="",
        pos_hits="9",
        pos_denominator="54",
        coverage="0.167",
        sensitivity="",
        sens_lo="",
        sens_hi="",
        specificity="",
        spec_lo="",
        spec_hi="",
        n_neg="137",
        n_clusters_pos="",
        n_clusters_neg="76",
    )
    assert derive_tier(descriptive) == "smoke"
    assert derive_tier({**descriptive, "pos_hits": "0"}) == "untested"  # Hyr1: no E1 hit


# ---- the committed measurement file -------------------------------------------------------------


def _read(path):
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader), reader.fieldnames


def test_the_measurement_file_uses_coverage_not_sensitivity_for_the_shared_sets():
    rows, header = _read(MEASURE)
    assert "coverage" in header and "measure_basis" in header
    assert {r["measure_basis"] for r in rows} == {"descriptive_shared_sets"}
    assert all(r["sensitivity"] == "" for r in rows)  # D19: coverage is never sensitivity
    assert len(rows) == 24


def test_the_committed_measures_derive_no_tier_above_smoke_and_hyr1_is_untested():
    from cellsurface_sorting_hat.family_tier import derive_tiers

    tiers = derive_tiers(TABLE, MEASURE)
    assert set(tiers.values()) <= {"untested", "smoke"}
    by_name = {r["name"]: tiers[r["pfam_acc"]] for r in _read(TABLE)[0]}
    assert by_name["Hyr1"] == "untested"
    assert by_name["PIR1-like_C"] == "untested"  # 0 of 54 E1 positives
    assert by_name["CFEM"] == "smoke"
    assert by_name["PA14"] == "smoke"


def test_the_committed_table_equals_the_derived_tiers():
    from cellsurface_sorting_hat.family_tier import check

    assert check(TABLE, MEASURE) == []


def test_a_table_with_one_stronger_tier_fails(tmp_path):
    from cellsurface_sorting_hat.family_tier import check

    rows, header = _read(TABLE)
    for r in rows:
        if r["name"] == "CFEM":
            r["specificity_tier"] = "estimated"
    path = tmp_path / "family_table.tsv"
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    problems = check(path, MEASURE)
    assert len(problems) == 1 and "PF05730" in problems[0] and "estimated" in problems[0]


def test_write_changes_only_the_tier_column(tmp_path):
    from cellsurface_sorting_hat.family_tier import main

    header = ["pfam_acc", "name", "specificity_tier", "note"]
    table = tmp_path / "t.tsv"
    table.write_text(
        "\t".join(header) + "\nPF05730\tCFEM\testimated\tkeep me\nPF99999\tOther\tsmoke\tand me\n"
    )
    measure = tmp_path / "m.tsv"
    lines = MEASURE.read_text().splitlines(keepends=True)
    measure.write_text("".join(ln for ln in lines if ln.startswith(("pfam_acc", "PF05730"))))
    assert main(["--check", "--table", str(table), "--measure", str(measure)]) == 1
    assert main(["--write", "--table", str(table), "--measure", str(measure)]) == 0
    rows = _read(table)[0]
    assert [(r["pfam_acc"], r["specificity_tier"], r["note"]) for r in rows] == [
        ("PF05730", "smoke", "keep me"),
        ("PF99999", "untested", "and me"),
    ]
    assert main(["--check", "--table", str(table), "--measure", str(measure)]) == 0


def test_the_measurement_file_is_what_the_converter_makes_from_the_family_test(tmp_path):
    from cellsurface_sorting_hat.family_tier import main

    source = (
        ROOT / "docs" / "reports" / "data" / "sorting_hat" / "family_tests" / "family_tests.tsv"
    )
    out = tmp_path / "family_measure.tsv"
    assert main(["--convert", str(source), "--out", str(out)]) == 0
    assert out.read_text() == MEASURE.read_text()


# ---- code location (D15) ------------------------------------------------------------------------


ANALYSIS_IMPORT = re.compile(
    r"^\s*(from|import)\s+(?:analysis|pipelines|truth|explorations)\b"  # import analysis...
    r"|sys\.path[^\n]*(?:analysis|pipelines|truth|explorations)"  # sys.path tricks
    # importlib loads by path, also over several lines: spec_from_file_location(..., "analysis/...")
    r"|spec_from_file_location\([^)]*(?:analysis|pipelines|truth|explorations)"
    r"|importlib[^\n]*(?:analysis|pipelines|truth|explorations)",
    re.MULTILINE,
)


def test_no_test_of_the_blocking_suite_imports_from_analysis():
    offenders = [
        str(p.relative_to(ROOT))
        for p in Path(__file__).parent.rglob("*.py")
        if p != Path(__file__) and ANALYSIS_IMPORT.search(p.read_text(encoding="utf-8"))
    ]
    assert offenders == []


@pytest.mark.parametrize(
    "line",
    [
        "import analysis.family_tests",
        "from analysis.x import y",
        "sys.path.insert(0, str(ROOT / 'analysis'))",
        "spec = importlib.util.spec_from_file_location('m', ROOT / 'analysis' / 'g.py')",
        "spec_from_file_location('m', 'pipelines/class_table/make.py')",
        "spec_from_file_location(\n    'm',\n    ROOT / 'analysis' / 'g.py',\n)",
    ],
)
def test_the_analysis_import_guard_catches_each_way_of_loading(line):
    assert ANALYSIS_IMPORT.search(line)


def test_the_analysis_import_guard_ignores_a_path_in_a_string_compare():
    """A plain path string is not a load (test_repeats.py checks a command line)."""
    assert not ANALYSIS_IMPORT.search('assert cmd[1].endswith("pipelines/cocci_repeats/x.py")')


def test_the_tier_code_is_in_src_not_in_analysis():
    assert not (ROOT / "explorations" / "family_tests" / "derive_tier.py").exists()
