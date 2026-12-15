"""AG1/Atlas baseline vs fine-mapping PIPs, with distance and coding-variant controls."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.annotate import CODING, load_tss, nearest_tss
from agbd.client import ROOT
from agbd.evaluate import evaluate

cs = pd.read_csv(ROOT / 'data' / 'credible_sets.csv')
cs['atlas_variant'] = cs.chrom + ':' + cs.pos.astype(str) + ':' + cs.ref + '>' + cs.alt
feat = pd.read_csv(ROOT / 'data' / 'results' / 'atlas_features.csv')
df = cs.merge(feat, on='atlas_variant', how='left').reset_index(drop=True)
df = nearest_tss(df, load_tss(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather'))
df['coding'] = df.consequence.isin(CODING)
df['tss_proximity'] = -np.log10(df.tss_distance + 1)  # baseline: closer = higher
df = df[df.avi_quantile.notna()]  # same SNV set for every score (Atlas has no indels)
df['random'] = np.random.default_rng(0).random(len(df))  # sanity: should sit at the null

scores = ['random', 'tss_proximity', 'avi_quantile'] + \
         [c for c in feat.columns if c.endswith(('_maxq_all', '_maxq_brain'))]
res = pd.concat([evaluate(d, scores).assign(subset=name)
                 for name, d in [('all', df), ('noncoding', df[~df.coding])]], ignore_index=True)
pd.set_option('display.width', 220)
print(res[['subset', 'disease', 'score', 'n_sets', 'top1', 'top1_random', 'top1_p',
           'auroc', 'auroc_null', 'auroc_p', 'n_hi', 'n_lo']].round(3).to_string(index=False))
(ROOT / 'results').mkdir(exist_ok=True)
res.round(4).to_csv(ROOT / 'results' / 'atlas_baseline_metrics.csv', index=False)
df.to_csv(ROOT / 'data' / 'results' / 'variants_annotated.csv', index=False)
