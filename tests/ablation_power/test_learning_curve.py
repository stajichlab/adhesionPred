"""Tests for explorations/ablation_power/learning_curve.py (subsampling and the exponent fit)."""

import benchmark_data as bd
import learning_curve as lc
import numpy as np
import pytest
from test_benchmark_data import make_benchmark

pytest.importorskip("sklearn")


@pytest.fixture
def bench(tmp_path):
    """Two scorable folds, 8 positive clusters each (one protein per cluster, plus one paralogue)."""
    rng = np.random.default_rng(1)
    proteins, clusters, seqs = [], [], {}
    for clade in ("Alpha", "Beta"):
        for i in range(24):
            tier = "positive" if i < 8 else "hard_negative"
            acc = f"{clade}{i}"
            seq = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 60))
            proteins.append({"accession": acc, "tier": tier, "clade_class": clade, "length": 60})
            # the last positive of each clade is a paralogue of the first: one shared cluster
            rep = f"{clade}0" if (tier == "positive" and i == 7) else acc
            clusters.append({"accession": acc, "cluster_representative": rep})
            seqs[acc] = seq
    folds = [
        {
            "fold": c,
            "level": "class",
            "members": c,
            "n_positive": 8,
            "n_hard_negative": 16,
            "scored": "yes",
        }
        for c in ("Alpha", "Beta")
    ]
    return bd.load(make_benchmark(tmp_path, proteins, clusters, folds, seqs))


def positive_clusters(b):
    return {c for c, y in zip(b.cluster, b.y, strict=False) if y == 1}


def test_subsample_keeps_exactly_k_positive_clusters(bench):
    order = lc.positive_cluster_order(bench, np.random.default_rng(0))
    sub = lc.subsample_positive_clusters(bench, order, 5)
    assert len(positive_clusters(sub)) == 5


def test_subsample_keeps_every_negative(bench):
    order = lc.positive_cluster_order(bench, np.random.default_rng(0))
    sub = lc.subsample_positive_clusters(bench, order, 5)
    assert int((sub.y == 0).sum()) == int((bench.y == 0).sum())


def test_a_cluster_is_kept_or_dropped_whole(bench):
    """A paralogue family is one observation: never keep half of it."""
    order = lc.positive_cluster_order(bench, np.random.default_rng(0))
    for k in range(1, len(order) + 1):
        sub = lc.subsample_positive_clusters(bench, order, k)
        full = {
            c: sum(1 for x, y in zip(bench.cluster, bench.y, strict=False) if x == c and y == 1)
            for c in positive_clusters(sub)
        }
        kept = {
            c: sum(1 for x, y in zip(sub.cluster, sub.y, strict=False) if x == c and y == 1)
            for c in positive_clusters(sub)
        }
        assert kept == full


def test_subsamples_are_nested_within_a_draw(bench):
    order = lc.positive_cluster_order(bench, np.random.default_rng(3))
    small = positive_clusters(lc.subsample_positive_clusters(bench, order, 4))
    large = positive_clusters(lc.subsample_positive_clusters(bench, order, 9))
    assert small < large


def test_k_equal_to_all_clusters_is_the_whole_benchmark(bench):
    order = lc.positive_cluster_order(bench, np.random.default_rng(0))
    sub = lc.subsample_positive_clusters(bench, order, len(order))
    assert sorted(sub.accessions) == sorted(bench.accessions)


def test_k_larger_than_available_is_refused(bench):
    order = lc.positive_cluster_order(bench, np.random.default_rng(0))
    with pytest.raises(lc.LearningCurveError):
        lc.subsample_positive_clusters(bench, order, len(order) + 1)


def test_same_seed_gives_the_same_order(bench):
    a = lc.positive_cluster_order(bench, np.random.default_rng(7))
    b = lc.positive_cluster_order(bench, np.random.default_rng(7))
    assert a == b


def test_a_fold_with_no_positive_left_is_no_longer_scorable(bench):
    alpha_first = lc.positive_cluster_order(bench, np.random.default_rng(0))
    alpha = [c for c in alpha_first if c.startswith("Alpha")]
    beta = [c for c in alpha_first if c.startswith("Beta")]
    sub = lc.subsample_positive_clusters(bench, beta + alpha[:0], len(beta))
    assert "Alpha" not in sub.scored_folds
    assert "Beta" in sub.scored_folds


def test_positive_clusters_outside_scored_folds_are_not_subsampled(tmp_path):
    """Training-only positives are not part of the sample size being varied."""
    rng = np.random.default_rng(2)
    proteins, clusters, seqs = [], [], {}
    for clade in ("Alpha", "Gamma"):
        for i in range(12):
            tier = "positive" if i < 4 else "hard_negative"
            acc = f"{clade}{i}"
            seqs[acc] = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 50))
            proteins.append({"accession": acc, "tier": tier, "clade_class": clade, "length": 50})
            clusters.append({"accession": acc, "cluster_representative": acc})
    folds = [
        {
            "fold": "Alpha",
            "level": "class",
            "members": "Alpha",
            "n_positive": 4,
            "n_hard_negative": 8,
            "scored": "yes",
        },
        {
            "fold": "Gamma",
            "level": "class",
            "members": "Gamma",
            "n_positive": 4,
            "n_hard_negative": 8,
            "scored": "no",
        },
    ]
    b = bd.load(make_benchmark(tmp_path, proteins, clusters, folds, seqs))
    order = lc.positive_cluster_order(b, np.random.default_rng(0))
    assert all(c.startswith("Alpha") for c in order)
    sub = lc.subsample_positive_clusters(b, order, 2)
    gamma_pos = sum(1 for f, y in zip(sub.fold, sub.y, strict=False) if f == "Gamma" and y == 1)
    assert gamma_pos == 4


# ------------------------------------------------------------------ the exponent fit
def test_fit_recovers_a_known_power_law():
    ks = [12, 12, 18, 18, 24, 24, 33, 33]
    mdes = [0.9 * (k / 33) ** -0.5 * 0.5 for k in ks]
    fit = lc.fit_exponent(ks, mdes)
    assert fit["exponent"] == pytest.approx(-0.5, abs=1e-9)
    assert fit["n_points"] == 8


def test_fit_ignores_censored_points_and_says_how_many():
    fit = lc.fit_exponent([12, 18, 24, 33], [None, 0.7, 0.6, 0.5])
    assert fit["n_points"] == 3
    assert fit["n_censored"] == 1


def test_fit_needs_two_distinct_sizes():
    with pytest.raises(lc.LearningCurveError):
        lc.fit_exponent([33, 33, 33], [0.5, 0.5, 0.5])
    with pytest.raises(lc.LearningCurveError):
        lc.fit_exponent([12, 18], [None, None])


def test_families_needed_inverts_the_fit():
    fit = lc.fit_exponent([12, 33], [0.5 * (12 / 33) ** -0.5, 0.5])
    assert lc.families_needed(fit, 0.5) == pytest.approx(33)
    assert lc.families_needed(fit, 0.25) == pytest.approx(33 * 4)


def test_bootstrap_interval_contains_the_point_estimate():
    ks = [12] * 4 + [18] * 4 + [24] * 4 + [33] * 4
    rng = np.random.default_rng(0)
    mdes = [0.5 * (k / 33) ** -0.5 * float(np.exp(rng.normal(0, 0.05))) for k in ks]
    fit = lc.fit_exponent(ks, mdes)
    low, high = lc.bootstrap_exponent(ks, mdes, n=300, seed=0)
    assert low <= fit["exponent"] <= high
    assert high - low < 0.3
