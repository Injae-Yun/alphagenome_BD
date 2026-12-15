"""Evaluation of variant scores against fine-mapping PIPs.

Note: high-PIP and low-PIP variants rarely share a locus (high-PIP variants sit in
small credible sets), so naive within-locus percentile ranks are biased upward for
small loci. A random score gets AUROC ~0.66 under that scheme. All metrics here
therefore use mid-ranks and are reported against a within-locus permutation null.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score


class _Loci:
    """Score/PIP arrays sorted by locus, with fast within-locus shuffling."""

    def __init__(self, d, score, locus, pip):
        d = d.sort_values(locus)
        self.codes = pd.factorize(d[locus])[0]
        self.score = d[score].to_numpy(float)
        self.pip = d[pip].to_numpy(float)
        self.n = np.bincount(self.codes)
        self.size = self.n[self.codes]

    def shuffled(self, rng):
        idx = np.lexsort((rng.random(len(self.codes)), self.codes))
        return self.score[idx]

    def midrank(self, s):
        r = np.empty_like(s)
        start = 0
        for k in self.n:
            r[start:start + k] = rankdata(s[start:start + k])
            start += k
        return (r - 0.5) / self.size

    def top1(self, s):
        """Fraction of loci whose top-scored variant is the max-PIP variant (ties share credit)."""
        smax = np.maximum.reduceat(s, np.r_[0, np.cumsum(self.n)[:-1]])[self.codes]
        pmax = np.maximum.reduceat(self.pip, np.r_[0, np.cumsum(self.n)[:-1]])[self.codes]
        is_top = s == smax
        credit = np.bincount(self.codes, is_top & (self.pip == pmax)) / np.bincount(self.codes, is_top)
        return credit.mean()


def evaluate_score(df, score, locus='study_locus_id', pip='pip', hi=0.5, lo=0.01,
                   min_size=2, max_size=10, n_perm=1000, seed=0):
    """Metrics for one score column, each with a within-locus permutation p-value.

    top1: in credible sets with min_size..max_size variants, how often the top-scored
          variant is the max-PIP variant (cf. Sweeney & Kang 2025: AlphaGenome 0.715).
    auroc: high-PIP vs low-PIP variants using within-locus mid-ranks.
    """
    rng = np.random.default_rng(seed)
    d = df.dropna(subset=[score])
    d = d[d.groupby(locus)[pip].transform('size') >= 2]
    small = d[d.groupby(locus)[pip].transform('size').between(min_size, max_size)]

    S = _Loci(small, score, locus, pip)
    A = _Loci(d, score, locus, pip)
    lab = (A.pip >= hi) | (A.pip < lo)
    y = (A.pip[lab] >= hi).astype(int)
    auc = lambda s: roc_auc_score(y, A.midrank(s)[lab]) if len(set(y)) == 2 else np.nan

    top1, auroc = S.top1(S.score), auc(A.score)
    null_top1 = np.array([S.top1(S.shuffled(rng)) for _ in range(n_perm)])
    null_auc = np.array([auc(A.shuffled(rng)) for _ in range(n_perm)])
    return dict(score=score, n_sets=len(S.n), top1=top1, top1_random=float(np.mean(1 / S.n)),
                top1_p=(1 + (null_top1 >= top1).sum()) / (1 + n_perm),
                auroc=auroc, auroc_null=np.nanmean(null_auc) if np.isfinite(null_auc).any() else np.nan,
                auroc_p=(1 + (null_auc >= auroc).sum()) / (1 + n_perm),
                n_hi=int(y.sum()), n_lo=int(len(y) - y.sum()))


def evaluate(df, scores, by='disease', **kw):
    return pd.DataFrame([{by: k, **evaluate_score(g, s, **kw)} for k, g in df.groupby(by) for s in scores])


def top1_family(df, scores, locus='study_locus_id', pip='pip', min_size=2, max_size=10,
                n_perm=1000, seed=0):
    """Top-1 for several scores under one shared set of within-locus permutations.

    Returns one row per score with the pointwise p-value and a family-wise p-value
    (max-statistic over all scores in each permutation), i.e. the chance that the
    best of this many scores would reach this top-1 by luck. Only credible sets
    where every score is present are used, so the rows are directly comparable.
    """
    d = df.dropna(subset=scores)
    d = d[d.groupby(locus)[pip].transform('size').between(min_size, max_size)].sort_values(locus)
    L = {s: _Loci(d, s, locus, pip) for s in scores}
    codes = L[scores[0]].codes
    obs = np.array([L[s].top1(L[s].score) for s in scores])
    rng = np.random.default_rng(seed)
    null = np.empty((n_perm, len(scores)))
    for i in range(n_perm):
        idx = np.lexsort((rng.random(len(d)), codes))
        null[i] = [L[s].top1(L[s].score[idx]) for s in scores]
    fam = null.max(axis=1)
    return pd.DataFrame(dict(score=scores, n_sets=len(L[scores[0]].n),
                             top1_random=float(np.mean(1 / L[scores[0]].n)), top1=obs,
                             p=(1 + (null >= obs).sum(axis=0)) / (1 + n_perm),
                             p_family=[(1 + (fam >= o).sum()) / (1 + n_perm) for o in obs]))
