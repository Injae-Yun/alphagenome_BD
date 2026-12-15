"""Tier 2: do AG1/AG2 scores separate MPRA expression-modulating variants (emVars) from the rest?

Ground truth: Bond 2024 THP-1 macrophage MPRA (scripts/mpra_bond_skew.py), emVar = allelic
skew FDR < 0.05 in resting macrophages. This is an experimental label, so the "negative
control" cell (hepatocyte) is a real control here: if a macrophage MPRA is explained equally
well by hepatocyte predictions, the model is not using cell identity.

AG1/Atlas is evaluated on all tested variants; AG2 on the subset that was sent to the API
(all emVars + 200 clearly-null controls), with AG1 re-evaluated on that same subset.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.ag2 import condition_features, load_cache, variant_features
from agbd.annotate import load_tss, nearest_tss
from agbd.client import ROOT

AG1 = ['tss_proximity', 'avi_quantile', 'dnase_maxq_all', 'dnase_maxq_brain', 'rna_seq_maxq_all',
       'atac_maxq_all', 'cage_maxq_all']


def auc_ci(y, s, n_boot=1000, seed=0):
    ok = np.isfinite(s)
    y, s = np.asarray(y)[ok], np.asarray(s)[ok]
    if y.sum() < 3 or (1 - y).sum() < 3:
        return np.nan, np.nan, np.nan, int(ok.sum())
    rng = np.random.default_rng(seed)
    a = roc_auc_score(y, s)
    boots = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            boots.append(roc_auc_score(y[i], s[i]))
    return a, *np.percentile(boots, [2.5, 97.5]), int(ok.sum())


sk = pd.read_csv(ROOT / 'data' / 'results' / 'bond2024_skew.csv')
sk = sk[sk.p_con.notna()]
sk['atlas_variant'] = sk.chrom + ':' + sk.pos.astype(str) + ':' + sk.ref + '>' + sk.alt
sk = sk.join(pd.read_csv(ROOT / 'data' / 'results' / 'atlas_features_mpra.csv').set_index('atlas_variant'),
             on='atlas_variant')
sk = nearest_tss(sk, load_tss(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather'))
sk['tss_proximity'] = -np.log10(sk.tss_distance + 1)
sk['abs_skew'] = sk.skew_con.abs()
y = sk.emvar.astype(int).to_numpy()
print(f'{len(sk)} MPRA variants, {y.sum()} emVars (resting THP-1)\n')

rows = []
for s in AG1:
    a, lo, hi, n = auc_ci(y, sk[s].to_numpy(float))
    rho = spearmanr(sk[s], sk.abs_skew, nan_policy='omit').statistic
    rows.append(dict(scope='all', score=s, n=n, auroc=a, ci_lo=lo, ci_hi=hi, rho_abs_skew=rho))
pd.set_option('display.width', 200)
print('AG1/Atlas on all tested variants (emVar vs rest):')
print(pd.DataFrame(rows).round(3).to_string(index=False))

# --- AG2 subset -----------------------------------------------------------------
sub = pd.read_csv(ROOT / 'data' / 'mpra_ag2_variants.csv')
cache = ROOT / 'data' / 'cache' / 'ag2'
raw = load_cache(cache)
raw = raw[raw.variant_key.isin(sub.variant_id)]
if raw.empty:
    print('\nno AG2 scores for the MPRA subset yet')
    sys.exit()
feat = variant_features(condition_features(raw))
d = sub.join(feat, on='variant_id').join(sk.set_index('variant_id')[AG1 + ['abs_skew']], on='variant_id')
ag2 = [c for c in feat.columns if c.startswith('ag2_') and d[c].notna().mean() >= 0.9]  # only conditions run on this subset
for out in ['scatac', 'scexpr', 'rna']:  # cell-specificity: does microglia add anything over the control cell?
    if {f'ag2_{out}_microglia', f'ag2_{out}_hepatocyte'} <= set(d.columns):
        d[f'ag2_{out}_microglia_minus_liver'] = d[f'ag2_{out}_microglia'] - d[f'ag2_{out}_hepatocyte']
        ag2.append(f'ag2_{out}_microglia_minus_liver')
done = d[ag2].notna().all(axis=1) if ag2 else pd.Series(False, index=d.index)
print(f'\nAG2 subset: {done.sum()}/{len(d)} variants fully scored '
      f'({d[done].group.value_counts().to_dict()})')
d = d[done]
if d.group.nunique() < 2 or (d.group == 'emvar').sum() < 5:
    sys.exit()
yy = (d.group == 'emvar').astype(int).to_numpy()
rows = []
for s in ag2 + AG1:
    a, lo, hi, n = auc_ci(yy, d[s].to_numpy(float))
    rho = spearmanr(d[s], d.abs_skew, nan_policy='omit').statistic
    rows.append(dict(scope='ag2_subset', model='AG2' if s.startswith('ag2_') else 'AG1',
                     score=s, n=n, auroc=a, ci_lo=lo, ci_hi=hi, rho_abs_skew=rho))
res = pd.DataFrame(rows).sort_values('auroc', ascending=False)
print('\nemVar vs control on the AG2 subset (same variants for every row):')
print(res.round(3).to_string(index=False))
(ROOT / 'results').mkdir(exist_ok=True)
res.round(4).to_csv(ROOT / 'results' / 'mpra_bond2024_auroc.csv', index=False)
