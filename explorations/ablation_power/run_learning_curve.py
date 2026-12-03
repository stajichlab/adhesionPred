"""Learning curve for the power calibration: replace the 1/sqrt(N) assumption with a measurement.

    How does the minimum detectable sensitivity of a domain call (at 5% FPR on hard negatives,
    80% power) change as the number of curated positive families changes?

For each draw, one random order of the positive clusters in the scorable folds is made; each size k
is a prefix of that order, so sizes are nested. At every (k, draw) the real pipeline is re-run on
the subsample: the bar is re-chosen by inner CV, the binary-signal power curve is simulated, and the
minimum detectable sensitivity is interpolated. A log-log fit over all (k, draw) points gives the
exponent b in  MDE ~ k^b  with a bootstrap interval; the curation table assumed b = -0.5.

Not `python3 -I` (see run_power.py). Results are appended to results.jsonl as each (k, draw)
finishes, so a wall-clock timeout does not lose completed points.

    python3 explorations/ablation_power/run_learning_curve.py --benchmark truth/benchmark/adhesion_v1 \
        --out /path/to/NEW_DIR --train-pool all
"""

import argparse
import json
import platform
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402
from benchmark_data import TRAIN_POOLS, assert_no_leakage, load  # noqa: E402
from learning_curve import (  # noqa: E402
    LearningCurveError,
    bootstrap_exponent,
    families_needed,
    fit_exponent,
    positive_cluster_order,
    predict_mde,
    subsample_positive_clusters,
)
from model import choose_bar  # noqa: E402
from run_power import SENSITIVITY_GRID, TARGET_POWER, _package_versions, write_tsv  # noqa: E402
from simulate import minimum_detectable_effect, power_curve  # noqa: E402

TARGET_SENSITIVITIES = (0.60, 0.50, 0.40, 0.30, 0.25)


def fail(message):
    print(f"FATAL: {message}", file=sys.stderr)
    raise SystemExit(1)


def run_point(bench, k, order, args, draw):
    sub = subsample_positive_clusters(bench, order, k)
    assert_no_leakage(sub)
    if not sub.scored_folds:
        return {"k": k, "draw": draw, "scorable": False}
    seed = args.seed + 1_000_003 * k + draw
    bar_name, bar_scores, _family, bar_c = choose_bar(sub, tune=True, seed=seed)
    rows = power_curve(
        sub,
        bar_name,
        bar_scores,
        "binary",
        SENSITIVITY_GRID,
        c=bar_c,
        replicates=args.replicates,
        n_perm=args.permutations,
        seed=seed,
        alpha=args.alpha,
        workers=args.workers,
        fpr=args.binary_fpr,
    )
    found = minimum_detectable_effect(rows, TARGET_POWER)
    scored = np.array([f in set(sub.scored_folds) for f in sub.fold])
    return {
        "k": k,
        "draw": draw,
        "scorable": True,
        "bar": bar_name,
        "scored_folds": list(sub.scored_folds),
        "positives": int(sub.y[scored].sum()),
        "negatives": int((sub.y[scored] == 0).sum()),
        "mde_sensitivity": None if found is None else found[0],
        "mde_delta": None if found is None else found[1],
        "power": rows,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--benchmark", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--train-pool", choices=TRAIN_POOLS, default="all")
    parser.add_argument(
        "--ks", default="12,18,24,33", help="positive-cluster counts, comma-separated"
    )
    parser.add_argument(
        "--draws", type=int, default=8, help="random orders per size (1 at full size)"
    )
    parser.add_argument("--replicates", type=int, default=200)
    parser.add_argument("--permutations", type=int, default=500)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--binary-fpr", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--no-verify", action="store_true", help="skip SHA256SUMS (tests only)")
    args = parser.parse_args(argv)

    out = Path(args.out)
    if out.exists():
        fail(f"{out} exists; nothing is overwritten")
    ks = sorted({int(x) for x in args.ks.split(",")})

    bench = load(args.benchmark, train_pool=args.train_pool, verify=not args.no_verify)
    assert_no_leakage(bench)
    available = len(positive_cluster_order(bench, np.random.default_rng(0)))
    if max(ks) > available:
        fail(f"largest size {max(ks)} exceeds the {available} positive clusters in scorable folds")

    out.mkdir(parents=True)
    log = out / "results.jsonl"
    results = []
    for draw in range(args.draws):
        order = positive_cluster_order(bench, np.random.default_rng(args.seed + 7919 * draw))
        for k in ks:
            if k == available and draw > 0:
                continue  # the full set is the same data whatever the order
            point = run_point(bench, k, order, args, draw)
            results.append(point)
            with open(log, "a") as fh:
                fh.write(json.dumps(point) + "\n")
            print(
                f"k={k} draw={draw} mde={point.get('mde_sensitivity')}", file=sys.stderr, flush=True
            )

    usable = [r for r in results if r["scorable"]]
    write_tsv(
        out / "learning_curve.tsv",
        usable,
        ["k", "draw", "bar", "positives", "negatives", "mde_sensitivity", "mde_delta"],
    )
    write_tsv(
        out / "power.tsv",
        [{"k": r["k"], "draw": r["draw"], **p} for r in usable for p in r["power"]],
        ["k", "draw", "effect", "replicates", "power", "mean_delta"],
    )
    fit = None
    try:
        ks_all = [r["k"] for r in usable]
        mdes = [r["mde_sensitivity"] for r in usable]
        fit = fit_exponent(ks_all, mdes)
        fit["ci95"] = bootstrap_exponent(ks_all, mdes, seed=args.seed)
    except LearningCurveError as exc:
        fit = {"error": str(exc)}
    meta = {
        "benchmark_version": bench.version,
        "benchmark_sha256sums_digest": bench.digest,
        "train_pool": bench.train_pool,
        "settings": {
            "ks": ks,
            "draws": args.draws,
            "replicates": args.replicates,
            "permutations": args.permutations,
            "alpha": args.alpha,
            "binary_fpr": args.binary_fpr,
            "seed": args.seed,
            "workers": args.workers,
            "python": platform.python_version(),
            "packages": _package_versions(),
        },
        "positive_clusters_available": available,
        "fit": fit,
    }
    (out / "fit.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    (out / "summary.md").write_text(_summary(meta, usable, ks, available))
    print(f"wrote {out}")
    return 0


def _summary(meta, usable, ks, available):
    fit = meta["fit"]
    lines = [
        f"# Learning curve ({date.today().isoformat()})",
        "",
        f"Benchmark `{meta['benchmark_version']}`, training pool `{meta['train_pool']}`, "
        f"binary signal at {meta['settings']['binary_fpr']:.0%} FPR, 80% power.",
        "",
        "## Minimum detectable sensitivity by number of positive clusters",
        "",
        "| clusters | draws | reached target | median MDE | min | max |",
        "|---|---|---|---|---|---|",
    ]
    for k in ks:
        rows = [r for r in usable if r["k"] == k]
        got = [r["mde_sensitivity"] for r in rows if r["mde_sensitivity"] is not None]
        if got:
            lines.append(
                f"| {k} | {len(rows)} | {len(got)} | {np.median(got):.3f} | {min(got):.3f} | {max(got):.3f} |"
            )
        else:
            lines.append(f"| {k} | {len(rows)} | 0 | not reached on grid | | |")
    lines += ["", "## Fitted exponent", ""]
    if "error" in fit:
        lines.append(f"No fit: {fit['error']}")
    else:
        low, high = fit["ci95"]
        lines += [
            f"MDE ~ k^b with **b = {fit['exponent']:.2f}** (95% bootstrap interval {low:.2f} to {high:.2f}, "
            f"{fit['n_points']} points, {fit['n_censored']} censored). The curation table assumed b = -0.50.",
            "",
            "Censored points (grid never reached 80% power) are left out of the fit, which biases it "
            "toward small effects; the count is above.",
            "",
            f"Positive clusters needed (today: {available}), under the fitted curve:",
            "",
            "| target sensitivity | fitted | assuming b = -0.5 anchored at the fitted size-"
            f"{available} value |",
            "|---|---|---|",
        ]
        anchor = predict_mde(fit, available)
        for s in TARGET_SENSITIVITIES:
            try:
                fitted = f"{families_needed(fit, s):,.0f}"
            except LearningCurveError:
                fitted = "never (exponent >= 0)"
            lines.append(f"| {s:.2f} | {fitted} | {available * (anchor / s) ** 2:,.0f} |")
    lines += [
        "",
        "## Caveats",
        "",
        "- Subsamples are nested within a draw but the draws overlap heavily at large k (33 of 33 is one set), "
        "so the interval narrows toward the full size by construction, not by evidence.",
        "- Every negative is kept; only positives are removed. A smaller curated set would also have fewer negatives.",
        "- The signal is planted and independent of sequence, so this measures the benchmark's resolving "
        "power, not any real component's sensitivity.",
        "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    raise SystemExit(main())
