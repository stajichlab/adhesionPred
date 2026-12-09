import baseline_eval as be
import numpy as np
import pytest


def test_composition_fractions_and_length():
    f = be.aa_composition("AAAC")
    assert f[0] == pytest.approx(0.75)  # A is the first residue in AA
    assert f[1] == pytest.approx(0.25)  # C is the second
    assert sum(f[:-1]) == pytest.approx(1.0)
    assert f[-1] == pytest.approx(np.log10(4))


def test_composition_ignores_unknown_residues():
    assert be.aa_composition("AXX")[0] == pytest.approx(1.0)


def test_fold_is_class_when_listed_else_group():
    folds = {
        "Saccharomycetes": {"scored": True, "level": "class"},
        "Agaricomycotina": {"scored": True, "level": "group"},
    }
    groups = {"Saccharomycetes": "Saccharomycotina", "Agaricomycetes": "Agaricomycotina"}
    assert be.fold_of("Saccharomycetes", folds, groups) == "Saccharomycetes"
    assert be.fold_of("Agaricomycetes", folds, groups) == "Agaricomycotina"


def test_benchmark_rows_skip_moonlighting(tmp_path):
    p = tmp_path / "proteins.tsv"
    p.write_text(
        "accession\tclade_class\ttier\n"
        "A1\tSaccharomycetes\tpositive\n"
        "A2\tSaccharomycetes\thard_negative\n"
        "A3\tSaccharomycetes\tpositive_moonlighting\n"
    )
    folds = {"Saccharomycetes": {"scored": True, "level": "class"}}
    rows = be.benchmark_rows(p, folds, {}, {"A1": "MK", "A2": "MM", "A3": "MM"})
    assert [(r["accession"], r["label"]) for r in rows] == [("A1", 1), ("A2", 0)]


def test_read_copies_defaults_signalp_flag_to_one(tmp_path):
    p = tmp_path / "copies.tsv"
    p.write_text("accession\tbfd_id\tsignalp\nA1\tX|1\t1\nA2\tX|2\t0\n")
    assert be.read_copies(p) == {"A1": ("X|1", 1), "A2": ("X|2", 0)}
    q = tmp_path / "old.tsv"
    q.write_text("accession\tbfd_id\nA1\tX|1\n")
    assert be.read_copies(q) == {"A1": ("X|1", 1)}


def test_sp_flag_is_appended_to_feature_sets():
    row = {"sequence": "AAC", "copy": "X|1", "sp": 0}
    emb = {"X|1": {"mean": np.ones(4), "max": np.ones(4), "nterm": np.ones(4)}}
    assert be.features(row, emb, "sp").tolist() == [0.0]
    assert len(be.features(row, emb, "comp+sp")) == 22
    assert len(be.features(row, emb, "mean+sp")) == 5
    assert len(be.features(row, emb, "full+sp")) == 13
    assert be.features(row, emb, "full+sp")[-1] == 0.0
    assert len(be.features(row, emb, "mean")) == 4


def test_out_of_fold_predicts_only_held_out_fold_and_skips_unscored():
    rng = np.random.default_rng(0)
    X = np.vstack([rng.normal(size=(20, 3)) + 2, rng.normal(size=(20, 3)) - 2])
    y = np.array([1] * 20 + [0] * 20)
    folds = ["a"] * 10 + ["b"] * 10 + ["a"] * 10 + ["b"] * 10
    p = be.out_of_fold(X, y, folds)
    assert not np.isnan(p).any()
    assert p[y == 1].mean() > p[y == 0].mean()
    p2 = be.out_of_fold(X, y, ["a"] * 40)  # one fold only: nothing held out
    assert np.isnan(p2).all()


def test_unscored_rows_are_never_held_out_or_predicted_as_a_fold():
    rng = np.random.default_rng(1)
    X = np.vstack(
        [rng.normal(size=(15, 2)) + 2, rng.normal(size=(15, 2)) - 2, rng.normal(size=(5, 2))]
    )
    y = np.array([1] * 15 + [0] * 15 + [1] * 5)
    # None = unscored fold: trained on, never held out
    folds = ["a"] * 10 + ["b"] * 10 + [None] * 15
    p = be.out_of_fold(X, y, folds)
    assert np.isnan(p[np.array([f is None for f in folds])]).all()
    assert not np.isnan(p[:20]).any()


def test_metrics_pooled_per_fold_and_strata():
    y = np.array([1, 1, 0, 0, 1, 1, 0, 0])
    p = np.array([0.9, 0.8, 0.1, 0.2, 0.7, 0.6, 0.3, 0.4])
    folds = ["a"] * 4 + ["b"] * 4
    sp = np.array([1, 1, 1, 1, 0, 0, 0, 0])
    m = be.metrics(y, p, folds, sp, n_boot=50)
    assert m["pooled_auc"] == pytest.approx(1.0)
    assert m["per_fold_auc"] == {"a": 1.0, "b": 1.0}
    assert m["strata"]["sp_positive"]["n"] == 4 and m["strata"]["sp_positive"][
        "auc"
    ] == pytest.approx(1.0)
    assert m["strata"]["sp_negative"]["n_pos"] == 2


def test_stratum_with_one_class_reports_none():
    y = np.array([1, 0, 1, 1])
    p = np.array([0.9, 0.1, 0.8, 0.7])
    sp = np.array([0, 0, 1, 1])
    m = be.metrics(y, p, ["a"] * 4, sp, n_boot=10)
    assert m["strata"]["sp_negative"]["auc"] == pytest.approx(1.0)
    assert m["strata"]["sp_positive"]["auc"] is None


def test_locate_and_load_rows(tmp_path):
    d = tmp_path / "chunk_000"
    d.mkdir()
    np.savez(
        d / "embeddings.npz",
        ids=np.array(["X|1", "X|2"]),
        mean=np.arange(6, dtype=np.float32).reshape(2, 3),
        max=np.ones((2, 3), dtype=np.float32),
        nterm=np.zeros((2, 3), dtype=np.float32),
    )
    where = be.locate_rows([d], {"X|2"})
    assert where == {"X|2": (d / "embeddings.npz", 1)}
    emb = be.load_embeddings(where)
    assert emb["X|2"]["mean"].tolist() == [3.0, 4.0, 5.0]
