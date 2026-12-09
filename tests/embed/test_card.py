import json

import embed_proteome as ep
import pytest


def _card(tmp_path, layer=6):
    fa = tmp_path / "x.faa"
    fa.write_text(">p1\nMKT\n")
    return ep.build_card(
        model_name="esm2_t12_35M_UR50D", repr_layer=layer, num_layers=12, fasta=fa, n_proteins=1,
        n_windows=1, n_long=0, n_sp_trimmed=0, n_changed=0, versions={"torch": "x"},
    )  # fmt: skip


def test_card_is_json_and_records_the_input_hash(tmp_path):
    card = _card(tmp_path)
    json.dumps(card)
    assert len(card["input"]["fasta_sha256"]) == 64
    assert card["model"]["repr_layer"] == 6 and card["windows"]["stride"] == 512


def test_matching_configuration_is_accepted(tmp_path):
    ep.check_card(_card(tmp_path), model_name="esm2_t12_35M_UR50D", repr_layer=6)


@pytest.mark.parametrize(
    "kw", [{"repr_layer": 12}, {"model_name": "esm2_t6_8M_UR50D"}, {"stride": 256}]
)
def test_a_mismatched_configuration_is_refused(tmp_path, kw):
    args = {"model_name": "esm2_t12_35M_UR50D", "repr_layer": 6} | kw
    with pytest.raises(ValueError, match="mismatch"):
        ep.check_card(_card(tmp_path), **args)


def test_read_fasta_and_cleavage(tmp_path):
    fa = tmp_path / "a.faa"
    fa.write_text(">a desc\nMK\nTT\n>b\nGG\n")
    assert list(ep.read_fasta(fa)) == [("a", "MKTT"), ("b", "GG")]
    t = tmp_path / "c.tsv"
    t.write_text("id\tcleavage\na\t18\nb\t\n")
    assert ep.read_cleavage(t) == {"a": 18, "b": 0}
