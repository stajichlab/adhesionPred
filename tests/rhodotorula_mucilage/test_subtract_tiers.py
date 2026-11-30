import csv

import pytest
import subtract_tiers as st

MANIFEST = [
    {"file": "m1.proteins.fa", "tier": "focal", "species": "Rhodotorula mucilaginosa"},
    {"file": "m2.proteins.fa", "tier": "focal", "species": "Rhodotorula mucilaginosa"},
    {"file": "m3.proteins.fa", "tier": "focal", "species": "Rhodotorula mucilaginosa"},
    {"file": "r1.proteins.fa", "tier": "focal", "species": "Rhodotorula foo"},
    {"file": "r2.proteins.fa", "tier": "focal", "species": "Rhodotorula bar"},
    {"file": "o1.proteins.fa", "tier": "outgroup", "species": "Genus one"},
]
COLS = ["m1.proteins", "m2.proteins", "m3.proteins", "r1.proteins", "r2.proteins", "o1.proteins"]


def table(path, rows):
    with open(path, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["Orthogroup", *COLS])
        for r in rows:
            w.writerow(r)


@pytest.fixture
def run(tmp_path):
    og = tmp_path / "og.tsv"
    un = tmp_path / "un.tsv"
    table(
        og,
        [
            [
                "OG1",
                "a1",
                "a2",
                "a3",
                "",
                "",
                "",
            ],  # muc only, in 3: Tier A, and B? focal species 1 < 3
            ["OG2", "b1", "b2", "b3", "b4", "b5", ""],  # muc + 2 rhodo, no outgroup: Tier B only
            ["OG3", "c1", "c2", "c3", "c4", "", "c5"],  # outgroup member: neither
            ["OG4", "d1", "", "", "", "", ""],  # only 1 muc proteome: below min
        ],
    )
    table(un, [["", "", "", "", "u1", "", "u2"]])
    out = tmp_path / "out"
    totals = st.run(str(og), str(un), MANIFEST, str(out))
    return out, totals


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def test_classify():
    cl = st.classify(MANIFEST)
    assert (
        cl["m1.proteins"] == "muc"
        and cl["r1.proteins"] == "rhodo"
        and cl["o1.proteins"] == "outgroup"
    )


def test_group_flags(run):
    out, totals = run
    flags = {r["group"]: (r["tier_A"], r["tier_B"]) for r in read(out / "group_summary.tsv")}
    assert flags == {"OG1": ("1", "0"), "OG2": ("0", "1"), "OG3": ("0", "0"), "OG4": ("0", "0")}
    assert totals["groups"] == 4 and totals["A"] == 1 and totals["B"] == 1 and totals["both"] == 0


def test_candidate_genes_exclude_outgroup_and_nonflagged(run):
    out, _ = run
    genes = {r["gene"] for r in read(out / "candidate_genes.tsv")}
    assert genes == {"a1", "a2", "a3", "b1", "b2", "b3", "b4", "b5"}


def test_unassigned_counts_and_focal_only(run):
    out, totals = run
    assert totals["unassigned"] == {"muc": 0, "rhodo": 1, "outgroup": 1}
    assert [r["gene"] for r in read(out / "unassigned_focal.tsv")] == ["u1"]


def test_both_class(tmp_path):
    og = tmp_path / "og.tsv"
    un = tmp_path / "un.tsv"
    table(og, [["OG1", "a", "a", "a", "", "", ""]])
    table(un, [])
    totals = st.run(str(og), str(un), MANIFEST, str(tmp_path / "o"), min_muc=3, min_focal=1)
    assert totals["both"] == 1


def test_unknown_column_is_fatal(tmp_path):
    og = tmp_path / "og.tsv"
    og.write_text("Orthogroup\tzzz.proteins\nOG1\tx\n")
    with pytest.raises(st.SubtractError):
        list(st.read_groups(str(og), st.classify(MANIFEST)))


def test_refuses_to_overwrite(tmp_path):
    (tmp_path / "out").mkdir()
    with pytest.raises(SystemExit):
        st.main(
            [
                "--orthogroups",
                "x",
                "--unassigned",
                "y",
                "--manifest",
                "z",
                "--out-dir",
                str(tmp_path / "out"),
            ]
        )
