"""End-to-end test of run_learning_curve.py on a toy benchmark (tiny replicate counts)."""

import json

import benchmark_data as bd
import numpy as np
import pytest
import run_learning_curve as rlc
from test_benchmark_data import make_benchmark

pytest.importorskip("sklearn")


@pytest.fixture
def bench_dir(tmp_path):
    rng = np.random.default_rng(0)
    proteins, clusters, seqs = [], [], {}
    for clade in ("Alpha", "Beta"):
        for i in range(24):
            tier = "positive" if i % 2 == 0 else "hard_negative"
            acc = f"{clade}{i}"
            frac = float(np.clip(rng.normal(0.30 if tier == "positive" else 0.22, 0.10), 0.02, 0.6))
            length = int(rng.normal(90, 25))
            n_ala = int(length * frac)
            seq = "A" * n_ala + "".join(rng.choice(list("CDEFGHIKL"), max(length - n_ala, 5)))
            proteins.append(
                {"accession": acc, "tier": tier, "clade_class": clade, "length": len(seq)}
            )
            clusters.append({"accession": acc, "cluster_representative": acc})
            seqs[acc] = seq
    folds = [
        {
            "fold": c,
            "level": "class",
            "members": c,
            "n_positive": 12,
            "n_hard_negative": 12,
            "scored": "yes",
        }
        for c in ("Alpha", "Beta")
    ]
    return make_benchmark(tmp_path, proteins, clusters, folds, seqs)


ARGS = [
    "--no-verify",
    "--replicates",
    "3",
    "--permutations",
    "50",
    "--draws",
    "2",
    "--ks",
    "8,16,24",
]


def test_runs_end_to_end_and_writes_every_output(bench_dir, tmp_path):
    out = tmp_path / "out"
    assert rlc.main(["--benchmark", str(bench_dir), "--out", str(out), *ARGS]) == 0
    for name in ("learning_curve.tsv", "power.tsv", "fit.json", "summary.md", "results.jsonl"):
        assert (out / name).exists(), name
    rows = [json.loads(line) for line in (out / "results.jsonl").read_text().splitlines()]
    # the full size (24) is run once, the others once per draw
    assert sorted((r["k"], r["draw"]) for r in rows) == [(8, 0), (8, 1), (16, 0), (16, 1), (24, 0)]


def test_refuses_to_overwrite_an_existing_output(bench_dir, tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    with pytest.raises(SystemExit):
        rlc.main(["--benchmark", str(bench_dir), "--out", str(out), *ARGS])


def test_refuses_a_size_larger_than_the_data(bench_dir, tmp_path):
    with pytest.raises(SystemExit):
        rlc.main(
            [
                "--benchmark",
                str(bench_dir),
                "--out",
                str(tmp_path / "o"),
                "--no-verify",
                "--ks",
                "8,99",
            ]
        )


def test_is_reproducible_from_the_seed(bench_dir, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    rlc.main(["--benchmark", str(bench_dir), "--out", str(a), *ARGS])
    rlc.main(["--benchmark", str(bench_dir), "--out", str(b), *ARGS])
    assert (a / "learning_curve.tsv").read_text() == (b / "learning_curve.tsv").read_text()


def test_rows_record_the_class_counts_they_were_fitted_on(bench_dir, tmp_path):
    out = tmp_path / "out"
    rlc.main(["--benchmark", str(bench_dir), "--out", str(out), *ARGS])
    rows = [json.loads(line) for line in (out / "results.jsonl").read_text().splitlines()]
    small = next(r for r in rows if r["k"] == 8)
    full = next(r for r in rows if r["k"] == 24)
    assert small["positives"] == 8 and full["positives"] == 24
    assert small["negatives"] == full["negatives"] == 24


def test_loads_through_the_same_loader_as_the_power_run(bench_dir):
    assert bd.load(bench_dir, verify=False).scored_folds
