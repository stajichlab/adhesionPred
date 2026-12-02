import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..", "..", "analysis", "rhodotorula_mucilage", "dairenensis")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


pangenome = load("pangenome_groups")


def test_classify():
    assert (
        pangenome.classify({"a1": 0, "a2": 0, "b1": 1, "b2": 2}, ["a1", "a2"], ["b1", "b2"])
        == "absent_in_A"
    )
    assert (
        pangenome.classify({"a1": 2, "a2": 3, "b1": 0, "b2": 0}, ["a1", "a2"], ["b1", "b2"])
        == "absent_in_B"
    )
    assert (
        pangenome.classify({"a1": 3, "a2": 3, "b1": 1, "b2": 2}, ["a1", "a2"], ["b1", "b2"])
        == "more_copies_in_A"
    )
    assert (
        pangenome.classify({"a1": 1, "a2": 3, "b1": 1, "b2": 2}, ["a1", "a2"], ["b1", "b2"]) == ""
    )


def test_column_for_needs_one_match():
    cols = ["X_DBVPG_3769.proteins", "X_DBVPG_3771.proteins"]
    assert pangenome.column_for(cols, "3769") == cols[0]
    try:
        pangenome.column_for(cols, "DBVPG")
    except ValueError:
        return
    raise AssertionError("two matches must raise")


def test_main_end_to_end(tmp_path):
    counts = tmp_path / "c.tsv"
    counts.write_text(
        "Orthogroup\tS_3769.proteins\tS_3768.proteins\tTotal\nOG1\t0\t2\t2\nOG2\t1\t1\t2\n"
    )
    uns = tmp_path / "u.tsv"
    uns.write_text("Orthogroup\tS_3769.proteins\tS_3768.proteins\nOG3\tg1, g2\t\n")
    out = tmp_path / "o.tsv"
    assert (
        pangenome.main(
            [
                "--counts",
                str(counts),
                "--unassigned",
                str(uns),
                "--a",
                "3769",
                "--b",
                "3768",
                "--out",
                str(out),
            ]
        )
        == 0
    )
    rows = [r.split("\t")[:2] for r in out.read_text().splitlines()[1:]]
    assert rows == [["OG1", "absent_in_A"], ["OG3", "absent_in_B"]]
