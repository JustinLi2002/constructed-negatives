"""Weighted AUROC and average precision for fixed scores and many weight vectors.

Shared by ap_ppi.py, ap_vep.py and ap_ptm.py (see ../POSTHOC_AP_PLAN.md).

Items are grouped by distinct score, highest score first; tied items form one
threshold. Every quantity is computed from per-threshold sums of positive and
negative weight, so one sort per model serves every bootstrap replicate.

    python -I ap_core.py          # self-tests against scikit-learn
"""
import numpy as np


class Thresholds:
    """Distinct-score groups for one model, with items stored in contiguous blocks.

    scores: 1-d array over all items; blocks: list of (start, stop) index ranges,
    for example positives, O negatives and U negatives.
    """

    def __init__(self, scores, blocks):
        s = np.asarray(scores, dtype=float)
        if s.ndim != 1 or not len(s) or not np.isfinite(s).all():
            raise ValueError("scores must be a non-empty, finite 1-d array")
        uniq, inv = np.unique(s, return_inverse=True)
        self.n = len(uniq)
        group = (self.n - 1) - inv  # 0 = highest score
        self.blocks = [(a, b, group[a:b]) for a, b in blocks]

    def sums(self, w):
        """Per-threshold weight sums of each block; w is aligned with the scores."""
        return [np.bincount(g, weights=w[a:b], minlength=self.n) for a, b, g in self.blocks]


def auroc(pw, nw):
    """AUROC from per-threshold positive and negative weights; ties earn half credit."""
    P, N = pw.sum(), nw.sum()
    if P <= 0 or N <= 0:
        return np.nan
    above = np.cumsum(pw) - pw  # positive weight strictly above each threshold
    return float(np.dot(nw, above + 0.5 * pw) / (P * N))


def average_precision(pw, nw):
    """Non-interpolated average precision, as scikit-learn's average_precision_score."""
    P = pw.sum()
    if P <= 0:
        return np.nan
    tp, fp = np.cumsum(pw), np.cumsum(nw)
    precision = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=pw > 0)
    return float(np.dot(pw, precision) / P)


def at_share(pw, nw, share):
    """Negative weights rescaled so that positives carry `share` of the total weight.

    Returns None when either class has no weight (the population is empty).
    """
    P, N = pw.sum(), nw.sum()
    if P <= 0 or N <= 0:
        return None
    return nw * (P * (1.0 - share) / share / N)


def ap_at_share(pw, nw, share):
    v = at_share(pw, nw, share)
    return np.nan if v is None else average_precision(pw, v)


def mixture(parts, fractions):
    """Negative weights mixing regions at fixed fractions of the negative weight.

    Each region is first normalized to total weight 1. Returns None if a region with
    a positive fraction is empty.
    """
    out = None
    for nw, f in zip(parts, fractions):
        if f == 0:
            continue
        N = nw.sum()
        if N <= 0:
            return None
        term = nw * (f / N)
        out = term if out is None else out + term
    return out


def percentile_ci(x):
    x = np.asarray(x, dtype=float)
    if np.isnan(x).all():
        return [np.nan, np.nan]
    lo, hi = np.nanpercentile(x, [2.5, 97.5])
    return [float(lo), float(hi)]


def excludes_zero(ci):
    return bool(ci[0] > 0 or ci[1] < 0)


def self_test():
    from sklearn.metrics import average_precision_score, roc_auc_score
    rng = np.random.default_rng(7)
    checked = 0
    for case in range(200):
        n_pos, n_neg = rng.integers(1, 60), rng.integers(1, 80)
        # Coarse scores make many ties, including ties across the two classes.
        levels = rng.integers(2, 12)
        sp = rng.integers(0, levels, n_pos) / levels + (rng.random() < .5) * rng.normal(0, .3, n_pos)
        sn = rng.integers(0, levels, n_neg) / levels
        wp, wn = rng.random(n_pos) * (rng.random(n_pos) < .9), rng.random(n_neg) * (rng.random(n_neg) < .9)
        if wp.sum() == 0 or wn.sum() == 0:
            continue
        s = np.concatenate([sp, sn])
        th = Thresholds(s, [(0, n_pos), (n_pos, n_pos + n_neg)])
        pw, nw = th.sums(np.concatenate([wp, wn]))
        y = np.r_[np.ones(n_pos), np.zeros(n_neg)]
        w = np.r_[wp, wn]
        np.testing.assert_allclose(average_precision(pw, nw), average_precision_score(y, s, sample_weight=w),
                                   rtol=0, atol=1e-12)
        np.testing.assert_allclose(auroc(pw, nw), roc_auc_score(y, s, sample_weight=w), rtol=0, atol=1e-12)
        # A fixed share equals scikit-learn with the rescaled negative weights.
        share = rng.uniform(.05, .95)
        k = wp.sum() * (1 - share) / share / wn.sum()
        np.testing.assert_allclose(ap_at_share(pw, nw, share),
                                   average_precision_score(y, s, sample_weight=np.r_[wp, wn * k]),
                                   rtol=0, atol=1e-12)
        # AP does not change when every weight is multiplied by one constant.
        np.testing.assert_allclose(average_precision(3.7 * pw, 3.7 * nw), average_precision(pw, nw),
                                   rtol=0, atol=1e-12)
        checked += 1
    # Integer weights equal duplicated items.
    sp, sn = np.array([.9, .4, .4, .2]), np.array([.8, .4, .1])
    s = np.r_[sp, sn]
    th = Thresholds(s, [(0, 4), (4, 7)])
    pw, nw = th.sums(np.array([1., 3, 0, 2, 2, 1, 1]))
    y_dup = np.r_[np.ones(6), np.zeros(4)]
    s_dup = np.r_[.9, .4, .4, .4, .2, .2, .8, .8, .4, .1]
    np.testing.assert_allclose(average_precision(pw, nw), average_precision_score(y_dup, s_dup), atol=1e-12)
    # AUROC is linear in the negative mixture; AP is not.
    rng = np.random.default_rng(11)
    sp, so, su = rng.normal(1, 1, 300), rng.normal(0, 1, 400), rng.normal(.6, 1.4, 500)
    th = Thresholds(np.r_[sp, so, su], [(0, 300), (300, 700), (700, 1200)])
    pw, no, nu = th.sums(np.ones(1200))
    f = .9
    mix = mixture([no, nu], [1 - f, f])
    np.testing.assert_allclose(auroc(pw, mix), (1 - f) * auroc(pw, no) + f * auroc(pw, nu), atol=1e-12)
    ap_mix = ap_at_share(pw, mix, .5)
    ap_lin = (1 - f) * ap_at_share(pw, no, .5) + f * ap_at_share(pw, nu, .5)
    assert abs(ap_mix - ap_lin) > 1e-3, "AP should not be linear in the mixture"
    # The positive share after rescaling is the stated one.
    v = at_share(pw, mix, .3)
    np.testing.assert_allclose(pw.sum() / (pw.sum() + v.sum()), .3, atol=1e-12)
    # An empty population gives NaN, not an error.
    assert np.isnan(ap_at_share(pw, np.zeros_like(pw), .5)) and np.isnan(auroc(pw, np.zeros_like(pw)))
    print(f"ap_core self-tests passed: {checked} random weighted cases with ties against scikit-learn "
          "(AP, AUROC, fixed share, scale invariance), duplication, mixture linearity, share, empty population")


if __name__ == "__main__":
    self_test()
