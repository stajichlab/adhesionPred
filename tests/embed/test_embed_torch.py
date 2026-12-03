"""Needs torch and fair-esm and the ESM-2 8M weights (cached in CI). Skipped when they are missing."""

import numpy as np
import pytest

torch = pytest.importorskip("torch")
esm = pytest.importorskip("esm")
import embed_proteome as ep  # noqa: E402


@pytest.fixture(scope="module")
def model():
    m, alpha = esm.pretrained.load_model_and_alphabet("esm2_t6_8M_UR50D")
    return m.eval(), alpha


def _run(model, recs, batch_size, cleavage=None):
    m, alpha = model
    return ep.embed_proteins(recs, m, alpha, 6, torch.device("cpu"), batch_size, cleavage)


SHORT = ("short", "MKTAYIAKQRQISFVKSHFSRQ")
LONG = ("long", "MKTAYIAKQR" * 130)  # 1300 residues: two windows


def test_embedding_does_not_depend_on_the_batch(model):
    alone = _run(model, [SHORT], 1)
    mixed = _run(model, [LONG, SHORT, ("other", "GGGSSSTTT" * 5)], 8)
    i = mixed[0].index("short")
    assert np.allclose(alone[1][0], mixed[1][i], atol=1e-5)
    assert np.allclose(alone[3][0], mixed[3][i], atol=1e-5)


def test_long_protein_uses_several_windows_and_short_one(model):
    ids, mean, mx, nterm, st = _run(model, [LONG, SHORT], 4)
    assert st["n_long"] == 1 and st["n_windows"] == 3
    assert mean.shape == mx.shape == nterm.shape == (2, 320)
    assert np.all(mx >= mean - 1e-6)


def test_order_is_preserved_and_cleavage_changes_only_nterm(model):
    a = _run(model, [LONG, SHORT], 2)
    b = _run(model, [LONG, SHORT], 2, cleavage={"long": 23})
    assert a[0] == b[0] == ["long", "short"]
    assert np.allclose(a[1], b[1], atol=1e-5)
    assert not np.allclose(a[3][0], b[3][0])
    assert b[4]["n_sp_trimmed"] == 1
