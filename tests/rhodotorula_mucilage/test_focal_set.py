import csv

import focal_set as fs


def row(name, species, strain, pop, n, c, d=0.5):
    return {
        "proteome": name,
        "species": species,
        "strain": strain,
        "pop": pop,
        "n_proteins": n,
        "busco": (c, d) if c is not None else None,
    }


def test_parse_busco():
    assert fs.parse_busco("\tC:96.1%[S:95.5%,D:0.6%],F:1%,M:2%,n:1") == (96.1, 0.6)
    assert fs.parse_busco("nothing") is None


def test_match_strain_prefers_longest():
    strains = [("A b", "X_1"), ("A b", "1"), ("C d", "DBVPG_4380")]
    assert fs.match_strain("Old_name_X_1", strains) == ("A b", "X_1")
    assert fs.match_strain("Old_name_DBVPG_4380", strains) == ("C d", "DBVPG_4380")
    assert fs.match_strain("Old_zzz", strains) is None


def test_species_rep_best_busco_and_skips_inflated():
    rows = [
        row("a1", "Rhodotorula foo", "s1", "", 7000, 95.0),
        row("a2", "Rhodotorula foo", "s2", "", 7000, 97.0),
        row("a3", "Rhodotorula foo", "s3", "", 15000, 99.0),
    ]
    chosen, _ = fs.select(rows)
    assert [(r["proteome"], r["flag"]) for r in chosen] == [("a2", "")]


def test_only_inflated_available_is_taken_and_flagged():
    chosen, _ = fs.select([row("b1", "Rhodotorula bar", "s", "", 12000, 92.0)])
    assert chosen[0]["flag"] == "inflated_or_hybrid"


def test_gate_and_non_rhodotorula_and_missing_busco_excluded():
    rows = [
        row("c1", "Rhodotorula low", "s", "", 7000, 85.0),
        row("c2", "Cystobasidium sp.", "s", "", 7000, 99.0),
        row("c3", "Rhodotorula nob", "s", "", 7000, None),
        row("c4", None, None, "", 7000, 99.0),
    ]
    chosen, notes = fs.select(rows)
    assert chosen == [] and notes["no_species"] == 1


def test_doubled_busco_is_flagged_and_a_haplotype_stands_in():
    m = fs.MUC
    rows = [
        row("S_diploid", m, "S", "5", 7000, 98.5, 93.9),
        row("S_hap1", m, "S", "5", 7000, 97.0, 0.4),
    ]
    chosen, _ = fs.select(rows)
    assert [(r["proteome"], r["flag"]) for r in chosen] == [("S_hap1", "")]


def test_match_strain_ignores_hap_suffix():
    assert fs.match_strain("Old_X_1_hap1", [("A b", "X_1")]) == ("A b", "X_1")


def test_muc_reference_then_one_per_uncovered_pop():
    m = fs.MUC
    rows = [
        row("ref", m, fs.REFERENCE, "1", 7000, 96.0),
        row("p1better", m, "x", "1", 7000, 99.0),
        row("p2a", m, "y", "2", 7000, 97.0),
        row("p2b", m, "z", "2", 7000, 98.0),
        row("nopop", m, "w", "", 7000, 99.5),
    ]
    chosen, notes = fs.select(rows)
    got = {r["proteome"]: r["role"] for r in chosen}
    assert got == {"ref": "reference", "p2b": "pop_rep"}
    assert notes["muc_without_pop"] == 1


def test_muc_reference_missing_is_reported():
    chosen, notes = fs.select([row("p", fs.MUC, "x", "1", 7000, 97.0)])
    assert notes["reference_missing"] == fs.REFERENCE and chosen[0]["role"] == "pop_rep"


def test_main_end_to_end_and_no_overwrite(tmp_path):
    pep = tmp_path / "pep"
    busco = tmp_path / "busco"
    pep.mkdir()
    (tmp_path / "empty").mkdir()
    busco.mkdir()
    (pep / "Old_name_S1.proteins.fa").write_text(">a\nM\n>b\nM\n")
    (busco / "Old_name_S1.BUSCO_summary.fungi_odb12.txt").write_text("C:96.0%[S:95.0%,D:1.0%]")
    (tmp_path / "g.csv").write_text("Species,Strain\nRhodotorula foo,S1\n")
    (tmp_path / "p.csv").write_text("Strain,Pop\nS1,1\n")
    out = tmp_path / "out.tsv"
    args = [
        "--genomes",
        str(tmp_path / "g.csv"),
        "--pep-dir",
        str(pep),
        "--busco-dir",
        str(tmp_path / "empty"),
        "--busco-dir",
        str(busco),
        "--pop",
        str(tmp_path / "p.csv"),
        "--out",
        str(out),
    ]
    assert fs.main(args) == 0
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    assert rows[0]["species"] == "Rhodotorula foo" and rows[0]["n_proteins"] == "2"
    try:
        fs.main(args)
    except SystemExit as exc:
        assert exc.code == 1
    else:
        raise AssertionError("overwrote")


def test_exclude_drops_a_proteome_before_selection():
    rows = [
        row("a", "Rhodotorula foo", "s1", "", 7000, 99.0),
        row("b", "Rhodotorula foo", "s2", "", 7000, 95.0),
    ]
    chosen, _ = fs.select(rows, exclude={"a"})
    assert chosen[0]["proteome"] == "b"


def test_drop_flagged_leaves_out_species_and_clusters_with_only_doubled_proteomes():
    m = fs.MUC
    rows = [
        row("bar", "Rhodotorula bar", "s", "", 12000, 92.0),
        row("ok", m, "x", "1", 7000, 97.0),
        row("dbl", m, "y", "5", 14000, 98.0, 90.0),
    ]
    chosen, notes = fs.select(rows, drop_flagged=True)
    assert [r["proteome"] for r in chosen] == ["ok"]
    assert notes["pops_without_clean_proteome"] == ["5"]
