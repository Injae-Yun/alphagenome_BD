"""Replicate the Choi & Jeong (2026) style AG1/Atlas analysis on OT credible sets."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT
from agbd.evaluate import evaluate

cs = pd.read_csv(ROOT / 'data' / 'credible_sets.csv')
cs['atlas_variant'] = cs.chrom + ':' + cs.pos.astype(str) + ':' + cs.ref + '>' + cs.alt
feat = pd.read_csv(ROOT / 'data' / 'results' / 'atlas_features.csv')
df = cs.merge(feat, on='atlas_variant', how='left').reset_index(drop=True)

scores = [c for c in feat.columns if c.endswith(('_maxq_all', '_maxq_brain')) or c == 'avi_quantile']
res = evaluate(df, scores)
pd.set_option('display.width', 200)
print(res.round(3).to_string(index=False))
out = ROOT / 'results'
out.mkdir(exist_ok=True)
res.round(4).to_csv(out / 'atlas_baseline_metrics.csv', index=False)
