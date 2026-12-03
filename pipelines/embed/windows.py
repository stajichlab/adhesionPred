"""Sequence windows for ESM-2 embeddings. Standard library only.

ESM-2 reads at most MAX_RESIDUES residues (1,024 tokens with BOS and EOS). A longer protein is covered by
overlapping windows of MAX_RESIDUES residues with a stride of STRIDE, and the last window always ends at the
final residue, so the C-terminal region (GPI signal) is never dropped. The N-terminal domain window is the
first NTERM_LENGTH residues after the signal peptide (the binding domain of most adhesins).
"""

MAX_RESIDUES = 1022
STRIDE = 512
NTERM_LENGTH = 300
STRIP_CHARS = "*-."
ESM_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYXBUZO")


def sanitize(sequence):
    """Upper-case, drop stop and gap characters, map residues ESM-2 does not accept to X."""
    seq = sequence.upper()
    for ch in STRIP_CHARS:
        seq = seq.replace(ch, "")
    return "".join(ch if ch in ESM_RESIDUES else "X" for ch in seq)


def window_starts(length, size=MAX_RESIDUES, stride=STRIDE):
    """Start offsets of the windows that cover `length` residues. One window when length <= size."""
    if size <= 0 or stride <= 0:
        raise ValueError("size and stride must be positive")
    if stride > size:
        raise ValueError("stride larger than the window would leave gaps")
    if length <= size:
        return [0]
    starts = list(range(0, length - size + 1, stride))
    if starts[-1] != length - size:
        starts.append(length - size)  # last window ends at the final residue
    return starts


def windows(sequence, size=MAX_RESIDUES, stride=STRIDE):
    """The windows of an already sanitized sequence, in order."""
    return [sequence[s : s + size] for s in window_starts(len(sequence), size, stride)]


def nterm_domain(sequence, cleavage=None, length=NTERM_LENGTH):
    """First `length` residues after the signal peptide.

    `cleavage` is the number of residues of the signal peptide (the 1-based position of the last
    residue before the cleavage site). None means no signal peptide is known and the protein start is used;
    the caller must record that (`sp_trimmed`). Returns (window, sp_trimmed).
    """
    if cleavage is not None and cleavage > 0:
        return sequence[cleavage : cleavage + length], True
    return sequence[:length], False
