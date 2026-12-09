"""Embed a proteome with ESM-2 (frozen), with long-protein windows, and write the embeddings plus a model card.

Needs torch and fair-esm (run on the HPCC; see README.md). Output folder:

  embeddings.npz   ids, mean (mean of the window means), max (elementwise max over windows), nterm (N-terminal domain)
  card.json        everything needed to reproduce or refuse a mismatched use (model, layer, pooling, windows, hashes)

The pooled vector of one window is the mean over residue tokens only (BOS, EOS and padding excluded), so a
protein's embedding does not depend on the other proteins in its batch.
"""

import argparse
import datetime
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import windows as win  # noqa: E402

CARD_VERSION = 1


def read_fasta(path):
    """Yield (id, sequence) from a FASTA file; the id is the first word of the header."""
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


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_cleavage(path):
    """{id: signal-peptide length} from a TSV with columns id and cleavage (empty or 0 = no signal peptide)."""
    out = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_id, i_c = header.index("id"), header.index("cleavage")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[f[i_id]] = int(f[i_c]) if f[i_c] not in ("", "NA") else 0
    return out


def build_card(*, model_name, repr_layer, num_layers, fasta, n_proteins, n_windows, n_long, n_sp_trimmed,
               n_changed, versions, size=win.MAX_RESIDUES, stride=win.STRIDE, nterm=win.NTERM_LENGTH):  # fmt: skip
    return {
        "card_version": CARD_VERSION,
        "created": datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
        "model": {"name": model_name, "repr_layer": repr_layer, "num_layers": num_layers},
        "pooling": "mean over residue tokens per window (BOS, EOS and padding excluded)",
        "combine_windows": ["mean of window means", "elementwise max over windows"],
        "windows": {"size": size, "stride": stride, "last_window_ends_at_final_residue": True},
        "nterm_domain": {"length": nterm, "after_signal_peptide": True},
        "input": {
            "fasta": str(fasta),
            "fasta_sha256": sha256_file(fasta),
            "n_proteins": n_proteins,
            "n_windows": n_windows,
            "n_longer_than_one_window": n_long,
            "n_with_signal_peptide_trimmed": n_sp_trimmed,
            "n_with_characters_replaced": n_changed,
        },
        "software": versions,
    }


def check_card(
    card,
    *,
    model_name,
    repr_layer,
    size=win.MAX_RESIDUES,
    stride=win.STRIDE,
    nterm=win.NTERM_LENGTH,
):
    """Raise if a downstream model was trained on a different embedding configuration than `card` records."""
    want = {
        "model": (card["model"]["name"], model_name),
        "repr_layer": (card["model"]["repr_layer"], repr_layer),
        "window size": (card["windows"]["size"], size),
        "window stride": (card["windows"]["stride"], stride),
        "nterm length": (card["nterm_domain"]["length"], nterm),
    }
    bad = [f"{k}: card has {a!r}, model expects {b!r}" for k, (a, b) in want.items() if a != b]
    if bad:
        raise ValueError("embedding configuration mismatch: " + "; ".join(bad))


def embed_windows(model, alphabet, texts, repr_layer, device, batch_size):
    """Pooled vector of every text (a list of sanitized windows, each at most MAX_RESIDUES). Order preserved."""
    import numpy as np
    import torch

    conv = alphabet.get_batch_converter()
    order = sorted(range(len(texts)), key=lambda k: len(texts[k]))
    out = [None] * len(texts)
    for i in range(0, len(order), batch_size):
        idx = order[i : i + batch_size]
        _, _, tokens = conv([(str(k), texts[k]) for k in idx])
        tokens = tokens.to(device)
        with torch.no_grad():
            reps = model(tokens, repr_layers=[repr_layer], return_contacts=False)[
                "representations"
            ][repr_layer]
        keep = (
            (tokens != alphabet.padding_idx)
            & (tokens != alphabet.cls_idx)
            & (tokens != alphabet.eos_idx)
        ).unsqueeze(-1)
        pooled = ((reps * keep).sum(dim=1) / keep.sum(dim=1).clamp(min=1)).float().cpu().numpy()
        for k, v in zip(idx, pooled, strict=True):
            out[k] = v
    return np.stack(out)


def embed_proteins(records, model, alphabet, repr_layer, device, batch_size=8, cleavage=None):
    """Embed (id, sequence) pairs. Returns (ids, mean, max, nterm, stats). Every window of every protein is
    embedded once; a protein's vectors are combined afterwards, so batches never mix proteins' results."""
    import numpy as np

    ids, texts, owner, nt_texts = [], [], [], []
    stats = {"n_long": 0, "n_windows": 0, "n_sp_trimmed": 0, "n_changed": 0}
    for pid, raw in records:
        seq = win.sanitize(raw)
        if seq != raw.upper().replace("*", "").replace("-", "").replace(".", ""):
            stats["n_changed"] += 1
        ws = win.windows(seq)
        if len(ws) > 1:
            stats["n_long"] += 1
        nt, trimmed = win.nterm_domain(seq, (cleavage or {}).get(pid))
        stats["n_sp_trimmed"] += int(trimmed)
        ids.append(pid)
        nt_texts.append(nt or seq[: win.NTERM_LENGTH])
        for w in ws:
            texts.append(w)
            owner.append(len(ids) - 1)
    stats["n_windows"] = len(texts)
    vecs = embed_windows(model, alphabet, texts, repr_layer, device, batch_size)
    nterm = embed_windows(model, alphabet, nt_texts, repr_layer, device, batch_size)
    owner = np.array(owner)
    mean = np.stack([vecs[owner == i].mean(axis=0) for i in range(len(ids))])
    mx = np.stack([vecs[owner == i].max(axis=0) for i in range(len(ids))])
    return ids, mean, mx, nterm, stats


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True, help="output folder (embeddings.npz and card.json)")
    ap.add_argument("--model", default="esm2_t12_35M_UR50D")
    ap.add_argument(
        "--layer", type=int, required=True, help="no default: the layer is part of the card"
    )
    ap.add_argument("--cleavage", help="TSV with columns id and cleavage (signal-peptide length)")
    ap.add_argument("--batch-size", type=int, default=8)
    args = ap.parse_args(argv)

    import esm
    import numpy as np
    import torch

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model, alphabet = esm.pretrained.load_model_and_alphabet(args.model)
    model = model.eval().to(device)
    if not 0 < args.layer <= model.num_layers:
        raise SystemExit(f"layer {args.layer} but {args.model} has {model.num_layers} layers")
    records = list(read_fasta(args.fasta))
    cleavage = read_cleavage(args.cleavage) if args.cleavage else None
    ids, mean, mx, nterm, st = embed_proteins(
        records, model, alphabet, args.layer, device, args.batch_size, cleavage
    )
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "embeddings.npz", ids=np.array(ids), mean=mean, max=mx, nterm=nterm)
    card = build_card(
        model_name=args.model, repr_layer=args.layer, num_layers=model.num_layers, fasta=args.fasta,
        n_proteins=len(ids), n_windows=st["n_windows"], n_long=st["n_long"], n_sp_trimmed=st["n_sp_trimmed"],
        n_changed=st["n_changed"], versions={"torch": torch.__version__, "numpy": np.__version__,
        "fair-esm": getattr(esm, "__version__", "unknown")},
    )  # fmt: skip
    (out / "card.json").write_text(json.dumps(card, indent=2, sort_keys=True) + "\n")
    print(f"wrote {len(ids)} proteins, {st['n_windows']} windows to {out}")


if __name__ == "__main__":
    main()
