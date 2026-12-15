"""Tier 2 on the Lee et al. 2025 microglia MPRA (HMC3 and iPSC microglia), the dataset
Choi & Jeong 2026 used (their expression-score AUC: HMC3 0.64, iMGL 0.48).

AG1/Atlas on every tested variant, per cell, emVar vs other *active* elements (an element
with no reporter activity cannot show allelic skew, so inactive elements are excluded,
as in the paper's emVar definition). AG2 (microglia, hepatocyte) on the 300-variant
subset sent to the API, with AG1 re-evaluated on the same variants.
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

AG1 = ['tss_proximity', 'avi_quantile', 'rna_seq_maxq_all', 'cage_maxq_all', 'dnase_maxq_all',
       'dnase_maxq_brain', 'atac_maxq_all']


def auc_ci(y, s, n_boot=500, seed=0):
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


m = pd.read_csv(ROOT / 'data' / 'results' / 'lee2025_skew.csv')
m['atlas_variant'] = m.chrom + ':' + m.pos.astype(str) + ':' + m.ref + '>' + m.alt
m = m.join(pd.read_csv(ROOT / 'data' / 'results' / 'atlas_features_lee.csv').set_index('atlas_variant'),
           on='atlas_variant')
m = nearest_tss(m, load_tss(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather'))
m['tss_proximity'] = -np.log10(m.tss_distance + 1)
pd.set_option('display.width', 200)

rows = []
for cell in ['hmc3', 'imgl']:
    d = m[m[f'active_{cell}'].fillna(False)]
    y = d[f'emvar_{cell}'].astype(int).to_numpy()
    for s in AG1:
        a, lo, hi, n = auc_ci(y, d[s].to_numpy(float))
        rho = spearmanr(d[s], d[f'skew_{cell}'].abs(), nan_policy='omit').statistic
        rows.append(dict(cell=cell, scope='all_active', n=n, n_emvar=int(y.sum()), score=s,
                         auroc=a, ci_lo=lo, ci_hi=hi, rho_abs_skew=rho))
res_all = pd.DataFrame(rows)
print('AG1/Atlas, all active elements (emVar vs non-emVar), per cell:')
print(res_all.round(3).to_string(index=False))
print('\nreference: Choi & Jeong 2026 expression score AUC = 0.64 (HMC3), 0.48 (iMGL)')

# --- AG2 subset --------------------------------------------------------------------
sub = pd.read_csv(ROOT / 'data' / 'mpra_lee_ag2_variants.csv')
raw = load_cache(ROOT / 'data' / 'cache' / 'ag2')
raw = raw[raw.variant_key.isin(sub.variant_id)]
out_rows = []
if not raw.empty:
    feat = variant_features(condition_features(raw))
    d = sub.join(feat, on='variant_id').join(m.set_index('variant_id')[AG1], on='variant_id')
    ag2 = [c for c in feat.columns if c.startswith('ag2_') and d[c].notna().mean() >= 0.9]
    for out in ['scatac', 'scexpr', 'rna']:
        if {f'ag2_{out}_microglia', f'ag2_{out}_hepatocyte'} <= set(d.columns):
            d[f'ag2_{out}_microglia_minus_liver'] = d[f'ag2_{out}_microglia'] - d[f'ag2_{out}_hepatocyte']
            ag2.append(f'ag2_{out}_microglia_minus_liver')
    done = d[ag2].notna().all(axis=1)
    d = d[done]
    print(f'\nAG2 subset: {done.sum()}/{len(sub)} variants scored ({d.group.value_counts().to_dict()})')
    if (d.group == 'imgl_emvar').sum() >= 10 and (d.group == 'imgl_control').sum() >= 10:
        labels = {'imgl': (d.group == 'imgl_emvar').astype(int).to_numpy()}
        h = d[d.active_hmc3.fillna(False)]
        if h.emvar_hmc3.sum() >= 10:
            labels['hmc3'] = None  # evaluated on h below
        for cell, y in labels.items():
            dd, yy = (d, y) if cell == 'imgl' else (h, h.emvar_hmc3.astype(int).to_numpy())
            for s in ag2 + AG1:
                a, lo, hi, n = auc_ci(yy, dd[s].to_numpy(float))
                out_rows.append(dict(cell=cell, scope='ag2_subset', n=n, n_emvar=int(yy.sum()),
                                     model='AG2' if s.startswith('ag2_') else 'AG1', score=s,
                                     auroc=a, ci_lo=lo, ci_hi=hi))
        res_sub = pd.DataFrame(out_rows)
        for cell, g in res_sub.groupby('cell'):
            print(f'\n{cell}: emVar vs control on the AG2 subset (same variants for every row):')
            print(g.sort_values('auroc', ascending=False).round(3).to_string(index=False))
(ROOT / 'results').mkdir(exist_ok=True)
pd.concat([res_all, pd.DataFrame(out_rows)], ignore_index=True).round(4) \
  .to_csv(ROOT / 'results' / 'mpra_lee2025_auroc.csv', index=False)
