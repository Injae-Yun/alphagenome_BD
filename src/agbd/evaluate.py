"""Within-locus evaluation of variant scores against fine-mapping PIPs."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score


def within_locus_metrics(df, score, locus='study_locus_id', pip='pip', hi=0.5, lo=0.01, seed=0):
    """Return pooled metrics for one score column.

    - rank_rho: Spearman between within-locus percentile ranks of score and PIP
    - top1: fraction of resolvable loci where argmax(score) is the max-PIP variant,
      with the random expectation mean(1/n) alongside
    - auroc: high-PIP vs low-PIP variants, scores ranked within locus
    """
    d = df.dropna(subset=[score]).copy()
    d = d[d.groupby(locus)[pip].transform('size') >= 2]
    d['score_rank'] = d.groupby(locus)[score].rank(pct=True)
    d['pip_rank'] = d.groupby(locus)[pip].rank(pct=True)
    rho = spearmanr(d.score_rank, d.pip_rank).statistic

    resolvable = d[d.groupby(locus)[pip].transform('max') >= hi]
    hits, expect = [], []
    for _, g in resolvable.groupby(locus):
        hits.append(g[score].idxmax() == g[pip].idxmax())
        expect.append(1 / len(g))

    lab = d[(d[pip] >= hi) | (d[pip] < lo)]
    y = (lab[pip] >= hi).astype(int)
    auroc = roc_auc_score(y, lab.score_rank) if y.nunique() == 2 else np.nan
    return dict(score=score, n_variants=len(d), n_loci=d[locus].nunique(), rank_rho=rho,
                top1=np.mean(hits), top1_random=np.mean(expect), n_resolvable=len(hits),
                auroc_hi_vs_lo=auroc, n_hi=int(y.sum()), n_lo=int((1 - y).sum()))


def evaluate(df, scores, by='disease'):
    rows = []
    for key, g in df.groupby(by):
        for s in scores:
            rows.append({by: key, **within_locus_metrics(g, s)})
    return pd.DataFrame(rows)


def locus_bootstrap_auroc(df, score, locus='study_locus_id', pip='pip', hi=0.5, lo=0.01,
                          n_boot=2000, seed=0):
    """AUROC (hi vs lo PIP, within-locus score ranks) with a locus-level bootstrap 95% CI."""
    d = df.dropna(subset=[score]).copy()
    d = d[d.groupby(locus)[pip].transform('size') >= 2]
    d['score_rank'] = d.groupby(locus)[score].rank(pct=True)
    d = d[(d[pip] >= hi) | (d[pip] < lo)]
    d['y'] = (d[pip] >= hi).astype(int)
    groups = {k: g for k, g in d.groupby(locus)}
    keys = np.array(list(groups))
    rng = np.random.default_rng(seed)
    point = roc_auc_score(d.y, d.score_rank)
    boots = []
    for _ in range(n_boot):
        s = pd.concat([groups[k] for k in rng.choice(keys, len(keys))])
        if s.y.nunique() == 2:
            boots.append(roc_auc_score(s.y, s.score_rank))
    lo_ci, hi_ci = np.percentile(boots, [2.5, 97.5])
    return point, lo_ci, hi_ci
