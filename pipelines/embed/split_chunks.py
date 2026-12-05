"""Cut secreted.faa and cleavage.tsv (from select_secreted.py) into chunks for array jobs. Standard library only.

  split_chunks.py --fasta DIR/secreted.faa --cleavage DIR/cleavage.tsv --out DIR/chunks --max-proteins 250000

Chunks end only at a proteome boundary, so one proteome is never split across two chunks (a proteome larger than
max-proteins is one chunk on its own). The two inputs are read side by side, so they must list the same ids in the
same order (select_secreted.py writes them that way); a mismatch is an error, not a silent re-sort.

Output: chunk_NNN.faa and chunk_NNN.cleavage.tsv, plus chunks.tsv (chunk, proteins, first and last proteome).
"""

import argparse
from pathlib import Path


def read_records(path):
    """(id, sequence) from a FASTA written by select_secreted.py (sequence wrapped at 80, joined here)."""
    pid, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(parts)
                pid, parts = line[1:].split()[0], []
            elif pid is not None:
                parts.append(line.strip())
    if pid is not None:
        yield pid, "".join(parts)


def read_cleavage(path):
    """(id, cleavage) pairs in file order, header skipped."""
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            pid, cut = line.rstrip("\n").split("\t")
            yield pid, cut


def proteome_of(uid):
    """Proteome stem of an id written as <proteome>|<protein>."""
    return uid.split("|", 1)[0]


def paired(fasta, cleavage):
    """(id, sequence, cleavage) for each record, checking that both files agree record by record."""
    cl = read_cleavage(cleavage)
    for uid, seq in read_records(fasta):
        try:
            cid, cut = next(cl)
        except StopIteration:
            raise ValueError(f"cleavage.tsv ends before {uid}") from None
        if cid != uid:
            raise ValueError(f"cleavage.tsv has {cid}, FASTA has {uid}: the files are out of step")
        yield uid, seq, cut
    if next(cl, None) is not None:
        raise ValueError("cleavage.tsv has records after the end of the FASTA")


def split(fasta, cleavage, out, max_proteins):
    if max_proteins < 1:
        raise ValueError("max_proteins must be at least 1")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    buf = []

    def flush():
        if not buf:
            return
        k = len(manifest)
        stem = f"chunk_{k:03d}"
        with open(out / f"{stem}.faa", "w") as fa, open(out / f"{stem}.cleavage.tsv", "w") as cl:
            cl.write("id\tcleavage\n")
            for uid, seq, cut in buf:
                fa.write(
                    f">{uid}\n" + "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80)) + "\n"
                )
                cl.write(f"{uid}\t{cut}\n")
        manifest.append((stem, len(buf), proteome_of(buf[0][0]), proteome_of(buf[-1][0])))
        buf.clear()

    last = None
    for uid, seq, cut in paired(fasta, cleavage):
        p = proteome_of(uid)
        if buf and len(buf) >= max_proteins and p != last:
            flush()
        buf.append((uid, seq, cut))
        last = p
    flush()

    with open(out / "chunks.tsv", "w") as mf:
        mf.write("chunk\tproteins\tfirst_proteome\tlast_proteome\n")
        for row in manifest:
            mf.write("\t".join(map(str, row)) + "\n")
    return manifest


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--cleavage", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-proteins", type=int, default=250000)
    a = ap.parse_args(argv)
    rows = split(a.fasta, a.cleavage, a.out, a.max_proteins)
    print(f"{len(rows)} chunks, {sum(r[1] for r in rows)} proteins")


if __name__ == "__main__":
    main()
