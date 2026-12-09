import pytest
import select_secreted as ss
import split_chunks as sc


def _write(path, text):
    path.write_text(text)
    return path


def _inputs(tmp_path, ids_seqs):
    """secreted.faa and cleavage.tsv written the way select_secreted.py writes them."""
    fa = _write(tmp_path / "secreted.faa", "".join(f">{i}\n{s}\n" for i, s in ids_seqs))
    cl = _write(
        tmp_path / "cleavage.tsv",
        "id\tcleavage\n" + "".join(f"{i}\t{len(s) % 30 + 1}\n" for i, s in ids_seqs),
    )
    return fa, cl


def test_chunks_end_on_proteome_boundary(tmp_path):
    recs = [
        ("A|p1", "M" * 10),
        ("A|p2", "M" * 10),
        ("A|p3", "M" * 10),
        ("B|p1", "M" * 10),
        ("B|p2", "M" * 10),
        ("C|p1", "M" * 10),
    ]
    fa, cl = _inputs(tmp_path, recs)
    rows = sc.split(fa, cl, tmp_path / "chunks", max_proteins=2)
    # A has 3 proteins (more than the limit): it stays whole. B is 2 and fills chunk 2; C goes in chunk 3.
    assert rows == [
        ("chunk_000", 3, "A", "A"),
        ("chunk_001", 2, "B", "B"),
        ("chunk_002", 1, "C", "C"),
    ]


def test_chunk_contents_match_inputs(tmp_path):
    recs = [("A|p1", "MKT" * 40), ("A|p2", "GGG"), ("B|p1", "MMM")]
    fa, cl = _inputs(tmp_path, recs)
    sc.split(fa, cl, tmp_path / "chunks", max_proteins=2)
    got = list(sc.read_records(tmp_path / "chunks" / "chunk_000.faa"))
    assert got == recs[:2]
    got_cl = list(sc.read_cleavage(tmp_path / "chunks" / "chunk_000.cleavage.tsv"))
    assert [i for i, _ in got_cl] == ["A|p1", "A|p2"]
    assert (tmp_path / "chunks" / "chunks.tsv").read_text().startswith("chunk\tproteins\t")


def test_long_sequence_wrapped_at_80_and_rejoined(tmp_path):
    seq = "ACDEFGHIKL" * 20  # 200 residues
    fa, cl = _inputs(tmp_path, [("A|p1", seq)])
    sc.split(fa, cl, tmp_path / "chunks", max_proteins=5)
    lines = (tmp_path / "chunks" / "chunk_000.faa").read_text().splitlines()
    assert all(len(x) <= 80 for x in lines[1:])
    assert list(sc.read_records(tmp_path / "chunks" / "chunk_000.faa")) == [("A|p1", seq)]


def test_mismatched_cleavage_is_an_error(tmp_path):
    fa = _write(tmp_path / "s.faa", ">A|p1\nMKT\n>A|p2\nMKT\n")
    cl = _write(tmp_path / "c.tsv", "id\tcleavage\nA|p2\t3\nA|p1\t3\n")
    with pytest.raises(ValueError, match="out of step"):
        sc.split(fa, cl, tmp_path / "chunks", max_proteins=5)


def test_short_cleavage_and_extra_cleavage_are_errors(tmp_path):
    fa = _write(tmp_path / "s.faa", ">A|p1\nMKT\n>A|p2\nMKT\n")
    short = _write(tmp_path / "short.tsv", "id\tcleavage\nA|p1\t3\n")
    with pytest.raises(ValueError, match="ends before"):
        sc.split(fa, short, tmp_path / "c1", max_proteins=5)
    extra = _write(tmp_path / "extra.tsv", "id\tcleavage\nA|p1\t3\nA|p2\t3\nA|p3\t3\n")
    with pytest.raises(ValueError, match="after the end"):
        sc.split(fa, extra, tmp_path / "c2", max_proteins=5)


def test_max_proteins_must_be_positive(tmp_path):
    fa, cl = _inputs(tmp_path, [("A|p1", "MKT")])
    with pytest.raises(ValueError):
        sc.split(fa, cl, tmp_path / "c", max_proteins=0)


def test_scopes_choose_expected_proteomes():
    names = [
        "Aa_bb_S1.proteins.fa.gz",
        "Aa_bb_S2.proteins.fa.gz",
        "Cc_dd_S1.proteins.fa.gz",
        "Cc_dd_S2.proteins.fa.gz",
    ]
    assert ss.choose_proteomes(names, "all-species") == [
        "Aa_bb_S1.proteins.fa.gz",
        "Cc_dd_S1.proteins.fa.gz",
    ]
    assert ss.choose_proteomes(names, "all-proteomes") == sorted(names)
    assert len(ss.choose_proteomes(names, "sample", n_species=1, seed=1)) == 1
    with pytest.raises(ValueError):
        ss.choose_proteomes(names, "everything")


def test_all_species_run_writes_every_species(tmp_path):
    from test_select_secreted import _bfd  # the fixture used by the pilot test

    bfd = _bfd(tmp_path)
    rows = ss.run(bfd, tmp_path / "out", n_species=1, seed=1, scope="all-species")
    assert {r[0] for r in rows} == {"Aa_bb_S1", "Cc_dd_S1"}
