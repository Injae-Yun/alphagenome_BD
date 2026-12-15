"""AG1 baseline: query AlphaGenome Atlas for every credible-set SNV.

Writes per-variant summary features to data/results/atlas_features.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT, get_api_key
from alphagenome.atlas import atlas
from alphagenome.data import genome

BRAIN = 'brain|neur|astrocyte|microglia|cortex|cerebell|hippocamp|nigra|caudate|putamen|spinal|glia'
SCORERS = ['AVI_SCORE', 'RNA_SEQ', 'DNASE', 'ATAC', 'CAGE']

# usage: atlas_scores.py [input_csv] [output_csv]  (defaults: pilot credible sets -> atlas_features.csv)
IN = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / 'data' / 'credible_sets.csv'
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / 'data' / 'results' / 'atlas_features.csv'
cs = pd.read_csv(IN)
snv = cs[(cs.ref.str.len() == 1) & (cs.alt.str.len() == 1)].drop_duplicates('variant_id')
variants = [genome.Variant(r.chrom, int(r.pos), r.ref, r.alt) for r in snv.itertuples()]
print(f'{len(variants)} SNVs ({len(cs.variant_id.unique()) - len(variants)} indels skipped)', flush=True)

client = atlas.create(get_api_key())
feats = {}
for i in range(0, len(variants), 500):
    res = client.query_variants(variants[i:i + 500], requested_scorers=SCORERS, progress_bar=False)
    for name, ad in res.items():
        q = np.asarray(ad.layers['quantiles'], dtype=float)
        key = ad.obs['variant'].astype(str).values
        if name == 'AVI_SCORE':
            part = pd.DataFrame({'avi_quantile': q[:, 0], 'avi_raw': np.asarray(ad.X, float)[:, 0]}, index=key)
        else:
            brain = ad.var['biosample_name'].astype(str).str.contains(BRAIN, case=False).values
            absq = np.abs(q)
            part = pd.DataFrame({
                f'{name.lower()}_maxq_all': absq.max(axis=1),
                f'{name.lower()}_maxq_brain': absq[:, brain].max(axis=1) if brain.any() else np.nan,
            }, index=key)
            if 'gene_name' in ad.obs:
                part[f'{name.lower()}_gene'] = ad.obs['gene_name'].astype(str).values
                part = (part.sort_values(f'{name.lower()}_maxq_all', ascending=False)
                        .groupby(level=0).first())  # strongest gene per variant
        feats.setdefault(name, []).append(part)
    print(f'{min(i + 500, len(variants))}/{len(variants)}', flush=True)

out = pd.concat([pd.concat(v).groupby(level=0).first() for v in feats.values()], axis=1)
out.index.name = 'atlas_variant'
path = OUT
path.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(path)
print(out.shape, out.index[:3].tolist())
