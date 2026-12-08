"""Baseline evaluation of the frozen benchmark: composition, mean embedding, full embedding, and a
signal-peptide flag.

  baseline_eval.py --benchmark DIR --copies copies.tsv --embed-dirs DIR [DIR ...] --out OUT

--benchmark   a frozen benchmark folder (proteins.tsv, folds.tsv, clade_groups.tsv, sequences.faa)
--copies      TSV with columns accession, bfd_id and optionally signalp (1 = signal peptide, 0 = none;
              default 1): the embedded copy used for each benchmark protein
--embed-dirs  folders holding embeddings.npz (ids, mean, max, nterm), as written by embed_proteome.py

Labels: positive = 1, hard_negative = 0; positive_moonlighting rows are not in the folds and are left out.
Folds: each scored fold of folds.tsv is held out in turn (train on every other benchmark protein; the
unscored folds are always in training). A protein's fold is its clade class when folds.tsv lists that
class, otherwise its group (clade_groups.tsv).

Feature sets (model = logistic regression, balanced class weights, standardised inputs):
  comp   20 amino-acid fractions and log10 length (21)
  mean   mean-pooled embedding (480)
  full   mean, max and N-terminal embeddings (1440)
  sp     the signal-peptide flag alone (1)
  X+sp   feature set X with the flag appended as one more column

Strata: the out-of-fold predictions are also scored separately within signal-peptide positives and
within signal-peptide negatives. A stratum is not a feature: the model is the same, only the scoring
is split, so a stratum AUC shows whether the ranking works inside that group.
"""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
BASE_KINDS = ("comp", "mean", "full", "sp")
KINDS = ("comp", "mean", "full", "sp", "comp+sp", "mean+sp", "full+sp")


def read_fasta(path):
    """{id: sequence} from a FASTA (first word of each header is the id)."""
    out, cur = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = line[1:].split()[0]
                out[cur] = ""
            elif cur is not None:
                out[cur] += line
    return out


def aa_composition(seq):
    """20 amino-acid fractions (in AA order) and log10 length. Residues outside AA are ignored."""
    n = sum(1 for c in seq if c in AA)
    counts = {a: 0 for a in AA}
    for c in seq:
        if c in counts:
            counts[c] += 1
    fracs = [counts[a] / n if n else 0.0 for a in AA]
    return fracs + [math.log10(max(len(seq), 1))]


def read_folds(path):
    """{fold: scored (bool), level}."""
    with open(path) as fh:
        return {
            r["fold"]: {"scored": r["scored"] == "yes", "level": r["level"]}
            for r in csv.DictReader(fh, delimiter="\t")
        }


def read_groups(path):
    """{clade_class: group} from clade_groups.tsv (comment lines skipped)."""
    with open(path) as fh:
        rows = [line for line in fh if not line.startswith("#")]
    return {r["clade_class"]: r["group"] for r in csv.DictReader(rows, delimiter="\t")}


def read_copies(path):
    """{accession: (bfd_id, signalp flag)}; the flag defaults to 1 when the column is absent."""
    with open(path) as fh:
        out = {}
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["accession"]] = (r["bfd_id"], int(r.get("signalp") or 1))
    return out


def fold_of(clade_class, folds, groups):
    """Class fold if folds.tsv has the class at class level, else the group."""
    if clade_class in folds and folds[clade_class]["level"] == "class":
        return clade_class
    return groups.get(clade_class, clade_class)


def benchmark_rows(proteins_tsv, folds, groups, seqs):
    """Rows for positive and hard_negative proteins: accession, label, fold, sequence."""
    rows = []
    with open(proteins_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            if r["tier"] not in ("positive", "hard_negative"):
                continue
            rows.append(
                {
                    "accession": r["accession"],
                    "label": 1 if r["tier"] == "positive" else 0,
                    "fold": fold_of(r["clade_class"], folds, groups),
                    "sequence": seqs[r["accession"]],
                }
            )
    return rows


def locate_rows(embed_dirs, wanted):
    """{bfd_id: (npz path, row index)} for the wanted ids, from the ids array of each embeddings.npz."""
    where = {}
    for d in embed_dirs:
        with np.load(Path(d) / "embeddings.npz", allow_pickle=False) as z:
            ids = [str(x) for x in z["ids"]]
        for i, pid in enumerate(ids):
            if pid in wanted and pid not in where:
                where[pid] = (Path(d) / "embeddings.npz", i)
    return where


def load_embeddings(where):
    """{bfd_id: {"mean", "max", "nterm"}} for the located rows, reading each npz once."""
    by_file = {}
    for pid, (path, i) in where.items():
        by_file.setdefault(path, []).append((pid, i))
    out = {}
    for path, items in by_file.items():
        with np.load(path, allow_pickle=False) as z:
            arrays = {k: z[k] for k in ("mean", "max", "nterm")}
        for pid, i in items:
            out[pid] = {k: arrays[k][i].astype(np.float64) for k in arrays}
    return out


def features(row, emb, kind):
    """Feature vector for one row. Kind is a base set, optionally followed by +sp."""
    parts = kind.split("+")
    base = parts[0]
    if base == "comp":
        v = np.array(aa_composition(row["sequence"]))
    elif base == "sp":
        v = np.zeros(0)
    else:
        e = emb[row["copy"]]
        if base == "mean":
            v = e["mean"]
        else:
            v = np.concatenate([e["mean"], e["max"], e["nterm"]])
    if "sp" in parts[1:]:
        v = np.concatenate([v, [float(row["sp"])]])
    if base == "sp":
        v = np.array([float(row["sp"])])
    return v


def out_of_fold(X, y, folds, C=1.0):
    """Predicted probability for each row from a model trained without its fold (scored folds only)."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    pred = np.full(len(y), np.nan)
    for f in sorted({x for x in folds if x is not None}):
        test = np.array([x == f for x in folds])
        if not test.any() or test.all():
            continue
        model = make_pipeline(
            StandardScaler(), LogisticRegression(C=C, class_weight="balanced", max_iter=5000)
        )
        model.fit(X[~test], y[~test])
        pred[test] = model.predict_proba(X[test])[:, 1]
    return pred


def _auc_or_none(y, p):
    from sklearn.metrics import roc_auc_score

    if len(set(y)) < 2:
        return None
    return float(roc_auc_score(y, p))


def metrics(y, p, folds, sp, seed=1, n_boot=1000):
    """Pooled ROC-AUC with a bootstrap 95% interval, PR-AUC, per-fold ROC-AUC (both classes only),
    and ROC-AUC within signal-peptide positives and negatives (strata)."""
    from sklearn.metrics import average_precision_score, roc_auc_score

    ok = ~np.isnan(p)
    y, p = y[ok], p[ok]
    folds = np.array(folds, dtype=object)[ok]
    sp = np.array(sp)[ok]
    auc = roc_auc_score(y, p)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        if len(set(y[idx])) == 2:
            boots.append(roc_auc_score(y[idx], p[idx]))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    per_fold = {}
    for f in sorted({x for x in folds if x is not None}):
        m = folds == f
        a = _auc_or_none(y[m], p[m])
        if a is not None:
            per_fold[f] = a
    strata = {}
    for name, flag in (("sp_positive", 1), ("sp_negative", 0)):
        m = sp == flag
        strata[name] = {
            "n": int(m.sum()),
            "n_pos": int(y[m].sum()),
            "auc": _auc_or_none(y[m], p[m]),
        }
    return {
        "n": int(len(y)),
        "n_pos": int(y.sum()),
        "pooled_auc": float(auc),
        "ci_lo": float(lo),
        "ci_hi": float(hi),
        "pr_auc": float(average_precision_score(y, p)),
        "mean_fold_auc": float(np.mean(list(per_fold.values()))) if per_fold else float("nan"),
        "per_fold_auc": per_fold,
        "strata": strata,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--benchmark", required=True)
    ap.add_argument("--copies", required=True)
    ap.add_argument("--embed-dirs", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    bench = Path(a.benchmark)
    folds = read_folds(bench / "folds.tsv")
    groups = read_groups(bench / "clade_groups.tsv")
    seqs = read_fasta(bench / "sequences.faa")
    rows = benchmark_rows(bench / "proteins.tsv", folds, groups, seqs)
    copy_of = read_copies(a.copies)
    missing = [r["accession"] for r in rows if r["accession"] not in copy_of]
    rows = [r for r in rows if r["accession"] in copy_of]
    for r in rows:
        r["copy"], r["sp"] = copy_of[r["accession"]]
    where = locate_rows(a.embed_dirs, {r["copy"] for r in rows})
    not_embedded = sorted({r["accession"] for r in rows if r["copy"] not in where})
    rows = [r for r in rows if r["copy"] in where]
    emb = load_embeddings(where)
    scored = {f for f, v in folds.items() if v["scored"]}
    y = np.array([r["label"] for r in rows])
    sp = np.array([r["sp"] for r in rows])
    fold_names = [r["fold"] if r["fold"] in scored else None for r in rows]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for kind in KINDS:
        X = np.vstack([features(r, emb, kind) for r in rows])
        p = out_of_fold(X, y, fold_names)
        results[kind] = metrics(y, p, fold_names, sp)
        with open(out / f"oof_{kind.replace('+', '_')}.tsv", "w") as fh:
            fh.write("accession\tlabel\tfold\tsignalp\tp\n")
            for r, pi in zip(rows, p, strict=False):
                val = "" if np.isnan(pi) else round(pi, 6)
                fh.write(f"{r['accession']}\t{r['label']}\t{r['fold']}\t{r['sp']}\t{val}\n")
    (out / "results.json").write_text(
        json.dumps(
            {
                "results": results,
                "missing_from_copies": missing,
                "copy_not_embedded": not_embedded,
                "n_nonsecreted": int((sp == 0).sum()),
            },
            indent=2,
        )
    )
    print(
        f"{len(rows)} proteins ({int(y.sum())} positive), {int((sp == 0).sum())} without a signal peptide, "
        f"{len(scored)} scored folds"
    )
    for kind, m in results.items():
        s = m["strata"]

        def fmt(v):
            return "  n/a" if v is None else f"{v:.3f}"

        print(
            f"{kind:8s} pooled AUC {m['pooled_auc']:.3f} [{m['ci_lo']:.3f}, {m['ci_hi']:.3f}]  "
            f"PR {m['pr_auc']:.3f}  SP+ AUC {fmt(s['sp_positive']['auc'])}  SP- AUC {fmt(s['sp_negative']['auc'])}"
        )


if __name__ == "__main__":
    main()
