import pytest
import windows as win


def test_short_protein_is_one_window():
    assert win.window_starts(10) == [0]
    assert win.window_starts(win.MAX_RESIDUES) == [0]


def test_long_protein_windows_cover_everything_and_end_at_the_last_residue():
    for n in (1023, 1534, 1535, 3000, 5000):
        starts = win.window_starts(n)
        assert starts[0] == 0 and starts[-1] == n - win.MAX_RESIDUES
        covered = set()
        for s in starts:
            covered.update(range(s, s + win.MAX_RESIDUES))
        assert covered == set(range(n))
        assert all(b > a for a, b in zip(starts, starts[1:], strict=False))


def test_windows_text_and_c_terminus_is_kept():
    seq = "A" * 2000 + "GPIEND"
    ws = win.windows(seq)
    assert all(len(w) <= win.MAX_RESIDUES for w in ws)
    assert ws[-1].endswith("GPIEND")


def test_stride_larger_than_window_is_rejected():
    with pytest.raises(ValueError):
        win.window_starts(3000, size=100, stride=200)


def test_sanitize_drops_stops_and_maps_unknown_to_x():
    assert win.sanitize("ac-d*.eJ") == "ACDEX"


def test_nterm_domain_skips_the_signal_peptide():
    seq = "M" * 20 + "K" * 400
    nt, trimmed = win.nterm_domain(seq, cleavage=20)
    assert trimmed and nt == "K" * 300
    nt, trimmed = win.nterm_domain(seq, cleavage=None)
    assert not trimmed and nt == seq[:300]
    assert win.nterm_domain(seq, cleavage=0)[1] is False
