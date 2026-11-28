"""Tests for analysis/rhodotorula_mucilage/outgroup_set.py."""

import csv

import outgroup_set as og
import pytest

BUSCO_TEXT = "\t***\n\tC:%s%%[S:%s%%,D:%s%%],F:1.0%%,M:5.0%%,n:1122\n"


def busco(c, d=1.0):
    return {"complete": c, "single": c - d, "duplicated": d, "fragmented": 1.0, "missing": 5.0}


def row(species, genus, order="Sporidiobolales", c=95.0, d=1.0, asm="GCA_1", tag="T", mag=False):
    return {
        "ASMID": asm,
        "SPECIES_IN": species,
        "STRAIN": "s",
        "SPECIES": species,
        "GENUS": genus,
        "ORDER": order,
        "CLASS": "Microbotryomycetes",
        "LOCUSTAG": tag,
        "busco": busco(c, d) if c is not None else None,
        "mag": mag,
    }


def test_parse_busco_reads_the_summary_line():
    parsed = og.parse_busco(BUSCO_TEXT % ("96.0", "95.0", "1.0"))
    assert parsed["complete"] == 96.0 and parsed["duplicated"] == 1.0


def test_parse_busco_returns_none_when_there_is_no_summary():
    assert og.parse_busco("# nothing here") is None


@pytest.mark.parametrize(
    "name",
    ["GCA_1_bin.12", "x_MAG", "Foo CONCOCT bin", "uncultured Microbotryomycetes", "bar_metaWRAP"],
)
def test_metagenome_material_is_flagged(name):
    assert og.is_mag({"ASMID": name})


def test_a_normal_assembly_is_not_flagged():
    assert not og.is_mag({"ASMID": "GCF_039999085.1_Rhomi1", "SPECIES": "Cystobasidium minutum"})


def test_the_focal_genus_is_never_an_outgroup():
    chosen, reasons = og.select([row("Rhodotorula toruloides", "Rhodotorula")], 80)
    assert chosen == [] and reasons["focal_genus"] == 1


def test_mags_and_missing_busco_and_low_busco_are_excluded_with_reasons():
    rows = [
        row("A a", "Aa", mag=True),
        row("B b", "Bb", c=None),
        row("C c", "Cc", c=50),
        row("D d", "Dd", c=95),
    ]
    chosen, reasons = og.select(rows, 90)
    assert [r["SPECIES"] for r in chosen] == ["D d"]
    assert reasons["mag"] == 1 and reasons["no_busco"] == 1 and reasons["below_gate"] == 1


def test_one_genome_per_species_the_most_complete_wins():
    rows = [row("S x", "S", c=91, asm="low"), row("S x", "S", c=97, asm="high")]
    chosen, _ = og.select(rows, 80)
    assert [r["ASMID"] for r in chosen] == ["high"]


def test_ties_on_completeness_go_to_fewer_duplicates():
    rows = [row("S x", "S", c=95, d=5, asm="dup"), row("S x", "S", c=95, d=1, asm="clean")]
    chosen, _ = og.select(rows, 80)
    assert [r["ASMID"] for r in chosen] == ["clean"]


def test_a_genus_is_capped():
    rows = [row(f"G s{i}", "G", c=99 - i) for i in range(10)]
    chosen, _ = og.select(rows, 80, per_genus=3)
    assert len(chosen) == 3
    assert [r["SPECIES"] for r in chosen] == ["G s0", "G s1", "G s2"]


def test_pucciniales_are_capped_even_across_genera():
    rows = [row(f"P{i} x", f"P{i}", order="Pucciniales", c=99 - i) for i in range(6)]
    chosen, _ = og.select(rows, 80)
    assert len(chosen) == og.ORDER_CAPS["Pucciniales"]


def test_the_gate_is_required_before_a_selection(tmp_path):
    samples = tmp_path / "s.csv"
    samples.write_text("ASMID,SPECIES_IN,STRAIN,SUBPHYLUM,GENUS,SPECIES,ORDER,CLASS,LOCUSTAG\n")
    root = tmp_path / "b"
    root.mkdir()
    with pytest.raises((SystemExit, og.OutgroupError)):
        og.main(
            ["--samples", str(samples), "--busco-root", str(root), "--out", str(tmp_path / "o.tsv")]
        )


def test_end_to_end_with_files(tmp_path):
    root = tmp_path / "b" / "00"
    root.mkdir(parents=True)
    (root / "TAG1.BUSCO_summary.fungi_odb12.txt").write_text(BUSCO_TEXT % ("97.0", "96.0", "1.0"))
    (root / "TAG2.BUSCO_summary.fungi_odb12.txt").write_text(BUSCO_TEXT % ("60.0", "59.0", "1.0"))
    samples = tmp_path / "samples.csv"
    with open(samples, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "ASMID",
                "SPECIES_IN",
                "STRAIN",
                "SUBPHYLUM",
                "CLASS",
                "ORDER",
                "GENUS",
                "SPECIES",
                "LOCUSTAG",
            ]
        )
        w.writerow(
            [
                "GCA_a",
                "Cystobasidium minutum",
                "x",
                "Pucciniomycotina",
                "C",
                "O",
                "Cystobasidium",
                "Cystobasidium minutum",
                "TAG1",
            ]
        )
        w.writerow(
            [
                "GCA_b",
                "Kondoa malvinella",
                "y",
                "Pucciniomycotina",
                "C",
                "O",
                "Kondoa",
                "Kondoa malvinella",
                "TAG2",
            ]
        )
        w.writerow(
            [
                "GCA_c",
                "Saccharomyces",
                "z",
                "Saccharomycotina",
                "C",
                "O",
                "Saccharomyces",
                "S c",
                "TAG3",
            ]
        )
    out = tmp_path / "out.tsv"
    assert (
        og.main(
            [
                "--samples",
                str(samples),
                "--busco-root",
                str(tmp_path / "b"),
                "--out",
                str(out),
                "--min-complete",
                "90",
            ]
        )
        == 0
    )
    lines = out.read_text().splitlines()
    assert len(lines) == 2 and "Cystobasidium minutum" in lines[1]


def test_distribution_ignores_mags_and_the_focal_genus():
    rows = [
        row("A a", "Aa", c=90),
        row("B b", "Bb", c=80, mag=True),
        row("R r", "Rhodotorula", c=10),
    ]
    assert og.distribution(rows)["n"] == 1


def test_refuses_to_overwrite(tmp_path):
    out = tmp_path / "o.tsv"
    out.write_text("x")
    with pytest.raises(SystemExit):
        og.main(["--samples", "x", "--busco-root", "y", "--out", str(out), "--report-only"])
