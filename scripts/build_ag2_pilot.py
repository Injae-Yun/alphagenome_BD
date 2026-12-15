"""Select the AG2 pilot variant set: every noncoding SNV in credible sets with
2-10 variants, i.e. the exact sets used for the top-1 metric, so AG1 and AG2
can be compared on identical variants."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT

df = pd.read_csv(ROOT / 'data' / 'results' / 'variants_annotated.csv')  # SNVs with Atlas scores
df = df[~df.coding]
size = df.groupby('study_locus_id').pip.transform('size')
pilot = df[size.between(2, 10)].drop_duplicates('variant_id')

cols = ['disease', 'study_locus_id', 'l2g_gene', 'variant_id', 'rsid', 'chrom', 'pos', 'ref', 'alt',
        'pip', 'consequence', 'tss_distance', 'tss_gene']
pilot[cols].sort_values(['disease', 'study_locus_id', 'pip'], ascending=[True, True, False]) \
    .to_csv(ROOT / 'data' / 'ag2_pilot_variants.csv', index=False)
print(pilot.groupby('disease').agg(credible_sets=('study_locus_id', 'nunique'), variants=('variant_id', 'size')))
