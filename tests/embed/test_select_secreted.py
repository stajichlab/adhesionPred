import gzip

import pytest
import select_secreted as ss


def _gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def _bfd(tmp_path):
    pep = tmp_path / "input" / "pep"
    fn = tmp_path / "results" / "function" / "signalp"
    _gz(pep / "Aa_bb_S1.proteins.fa.gz", ">AAAA1111_1 x\n" + "M" * 100 + "\n>AAAA1111_2\nGGGG\n")
    _gz(pep / "Aa_bb_S2.proteins.fa.gz", ">AAAA2222_1\nMMMM\n")
    _gz(pep / "Cc_dd_S1.proteins.fa.gz", ">CCCC3333_1\nMKT\n")
    _gz(
        fn / "00" / "AAAA1111.signalp.gff3.gz",
        "## gff-version 3\nAAAA1111_1 g\tSignalP-6.0\tsignal_peptide\t1\t3\t0.99\t.\t.\t.\n",
    )
    return tmp_path


def test_species_and_one_per_species():
    assert ss.species_of("Aa_bb_strain_1.proteins.fa.gz") == "Aa_bb"
    got = ss.pick_one_per_species(["Aa_bb_S2.proteins.fa.gz", "Aa_bb_S1.proteins.fa.gz"])
    assert got == {"Aa_bb": "Aa_bb_S1.proteins.fa.gz"}


def test_sample_is_seeded_and_one_species_per_genus():
    per = {f"G{g}_s{i}": "x" for g in range(10) for i in range(3)}
    a = ss.sample_species(per, 4, seed=1)
    assert a == ss.sample_species(per, 4, seed=1)
    assert len({s.split("_")[0] for s in a}) == 4


def test_extracts_secreted_with_cleavage_and_marks_missing_signalp(tmp_path):
    bfd = _bfd(tmp_path)
    out = tmp_path / "out"
    rows = ss.run(bfd, out, n_species=10, seed=1)
    assert ("Aa_bb_S1", 2, 1, "ok") in rows and ("Cc_dd_S1", 1, 0, "no_signalp") in rows
    assert (
        out / "secreted.faa"
    ).read_text() == ">Aa_bb_S1|AAAA1111_1\n" + "M" * 80 + "\n" + "M" * 20 + "\n"
    assert (out / "cleavage.tsv").read_text() == "id\tcleavage\nAa_bb_S1|AAAA1111_1\t3\n"


def test_list_scope_takes_exactly_the_listed_proteomes():
    names = ["Aa_bb_S1.proteins.fa.gz", "Aa_bb_S2.proteins.fa.gz", "Cc_dd_S1.proteins.fa.gz"]
    assert ss.choose_proteomes(names, "list", listed=["Aa_bb_S2.proteins.fa.gz"]) == [
        "Aa_bb_S2.proteins.fa.gz"
    ]
    with pytest.raises(ValueError, match="not in input/pep"):
        ss.choose_proteomes(names, "list", listed=["Zz_yy_S1.proteins.fa.gz"])
    with pytest.raises(ValueError, match="needs proteome"):
        ss.choose_proteomes(names, "list", listed=[])


def test_extra_signalp_folder_supplies_missing_proteome(tmp_path):
    bfd = _bfd(tmp_path)
    _gz(bfd / "input" / "pep" / "Dd_ee_S1.proteins.fa.gz", ">DDDD4444_1\n" + "M" * 40 + "\n")
    extra = tmp_path / "extra"
    extra.mkdir()
    _gz(
        extra / "DDDD4444.signalp.gff3.gz",
        "## gff-version 3\nDDDD4444_1 g\tSignalP-6.0\tsignal_peptide\t1\t5\t0.99\t.\t.\t.\n",
    )
    out = tmp_path / "out"
    rows = ss.run(bfd, out, 1, 1, "list", ["Dd_ee_S1.proteins.fa.gz"], signalp_extra=extra)
    assert rows == [("Dd_ee_S1", 1, 1, "ok")]
    assert (out / "cleavage.tsv").read_text() == "id\tcleavage\nDd_ee_S1|DDDD4444_1\t5\n"
    # without the extra folder the same proteome has no SignalP file
    rows2 = ss.run(bfd, tmp_path / "out2", 1, 1, "list", ["Dd_ee_S1.proteins.fa.gz"])
    assert rows2 == [("Dd_ee_S1", 1, 0, "no_signalp")]
