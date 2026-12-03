"""Learning curve for the power calibration: how does the detectable effect shrink with more truth?

The curation table in `docs/reports/data/ablation_calibration_2026-11-27/curation_requirement.md`
extrapolated the minimum detectable sensitivity as 1/sqrt(N) in independent positive families,
and validated it only at today's size (N = 33). Every number past 33 families rests on that
exponent, so this module measures it instead: re-run the binary-signal power curve on nested
subsamples of the positive clusters and fit  MDE ~ N^b.

What is varied, and what is not:

  * The unit is the positive CLUSTER, never the protein, because a paralogue family is one
    observation (the same rule the decision test uses).
  * Only positives in SCORABLE folds are subsampled. Training-only positives from unscored clades
    are not part of the sample size being varied.
  * Every negative is kept. Subsampling positives changes the class balance as well as the
    count; that is part of what a smaller curated set would look like, and is stated, not hidden.
  * Subsamples are NESTED within a draw (a prefix of one random order), so the points of a draw
    differ only in how much truth they hold.

Only the binary ("domain call at fixed FPR") shape is used: it is the actionable one.
"""

import numpy as np
from benchmark_data import Benchmark


class LearningCurveError(Exception):
    pass


def _scored_positive_rows(bench):
    scored = set(bench.scored_folds)
    return [
        i
        for i, (y, f) in enumerate(zip(bench.y, bench.fold, strict=False))
        if y == 1 and f in scored
    ]


def positive_cluster_order(bench, rng):
    """A random order of the positive clusters that live in scorable folds."""
    clusters = sorted({bench.cluster[i] for i in _scored_positive_rows(bench)})
    perm = rng.permutation(len(clusters))
    return [clusters[i] for i in perm]


def subsample_positive_clusters(bench, order, k):
    """The benchmark restricted to the first `k` positive clusters of `order`.

    Positives of other scored clusters are removed whole; negatives and positives outside the
    scorable folds are untouched. A fold left with no positive, or no negative, stops being
    scorable.
    """
    if k > len(order):
        raise LearningCurveError(f"asked for {k} clusters, only {len(order)} available")
    if k < 1:
        raise LearningCurveError("k must be at least 1")
    keep_clusters = set(order[:k])
    # Everything scorable that is not kept is dropped, whether or not `order` lists it.
    droppable = {bench.cluster[i] for i in _scored_positive_rows(bench)} - keep_clusters
    keep = [
        i
        for i, (y, c) in enumerate(zip(bench.y, bench.cluster, strict=False))
        if not (y == 1 and c in droppable)
    ]
    sub = bench.subset(keep)
    y = np.asarray(sub.y)
    fold = np.asarray(sub.fold)
    usable = [
        f
        for f in bench.scored_folds
        if np.any((fold == f) & (y == 1)) and np.any((fold == f) & (y == 0))
    ]
    out = Benchmark(
        sub.accessions,
        sub.y,
        sub.fold,
        sub.cluster,
        sub.features,
        sub.version,
        sub.digest,
        sub.train_pool,
    )
    out._scored_folds = usable
    return out


def fit_exponent(ks, mdes):
    """Fit log MDE = a + b log k over the points that reached the target; return the fit.

    `None` or non-finite MDEs are censored (the grid never reached the target power): they are
    counted and left out, which biases the fit toward the smaller effects, and the count is
    reported so that can be seen.
    """
    pairs = [(k, m) for k, m in zip(ks, mdes, strict=False) if m is not None and np.isfinite(m)]
    n_censored = len(ks) - len(pairs)
    if len({k for k, _ in pairs}) < 2:
        raise LearningCurveError("need MDEs at two or more distinct sizes to fit an exponent")
    x = np.log([k for k, _ in pairs])
    y = np.log([m for _, m in pairs])
    slope, intercept = np.polyfit(x, y, 1)
    return {
        "exponent": float(slope),
        "log_intercept": float(intercept),
        "n_points": len(pairs),
        "n_censored": int(n_censored),
    }


def predict_mde(fit, k):
    return float(np.exp(fit["log_intercept"] + fit["exponent"] * np.log(k)))


def families_needed(fit, sensitivity):
    """Positive families at which the fitted curve reaches `sensitivity`."""
    if fit["exponent"] >= 0:
        raise LearningCurveError("fitted exponent is not negative: more truth does not help")
    return float(np.exp((np.log(sensitivity) - fit["log_intercept"]) / fit["exponent"]))


def bootstrap_exponent(ks, mdes, n=1000, seed=0):
    """95% percentile interval for the exponent, resampling draws within each size."""
    rng = np.random.default_rng(seed)
    by_k = {}
    for k, m in zip(ks, mdes, strict=False):
        by_k.setdefault(k, []).append(m)
    slopes = []
    for _ in range(n):
        kk, mm = [], []
        for k, values in by_k.items():
            pick = rng.integers(0, len(values), len(values))
            kk += [k] * len(values)
            mm += [values[j] for j in pick]
        try:
            slopes.append(fit_exponent(kk, mm)["exponent"])
        except LearningCurveError:
            continue
    if not slopes:
        raise LearningCurveError("no bootstrap resample could be fitted")
    return float(np.percentile(slopes, 2.5)), float(np.percentile(slopes, 97.5))
