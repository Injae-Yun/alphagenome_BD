"""Tier 1 sanity check: score literature-validated AD/PD regulatory variants
across brain cell conditions (plus a liver negative control)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT, create_model
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

# GRCh38 coordinates/alleles from Ensembl REST; ref = first allele in allele_string.
VARIANTS = {
    'rs6733839': dict(chromosome='chr2', position=127135234, reference_bases='C', alternate_bases='T',
                      target_gene='BIN1', expected_cell='microglia'),
    'rs356168': dict(chromosome='chr4', position=89753280, reference_bases='G', alternate_bases='A',
                     target_gene='SNCA', expected_cell='neuron'),
}

CONDITIONS = {
    'UBERON:0009834_CL:0000129': 'DLPFC microglia',
    'UBERON:0009834_CL:0000127': 'DLPFC astrocyte',
    'UBERON:0009834_CL:0000679': 'DLPFC glutamatergic neuron',
    'UBERON:0009834_CL:0000128': 'DLPFC oligodendrocyte',
    'UBERON:0001891_CL:0000700': 'midbrain dopaminergic neuron',
    'UBERON:0001891_CL:0000129': 'midbrain microglia',
    'CL:0000182': 'hepatocyte (negative control)',
}

SCORERS = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k]
           for k in ('SC_GENE_EXPRESSION', 'RNA_SEQ', 'SC_ATAC')]

out = ROOT / 'data' / 'results' / 'tier1_scores.csv'
out.parent.mkdir(parents=True, exist_ok=True)

model = create_model()
frames = []
for rsid, v in VARIANTS.items():
    variant = genome.Variant(**{k: v[k] for k in ('chromosome', 'position', 'reference_bases', 'alternate_bases')})
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    for cond, label in CONDITIONS.items():
        scores = model.score_variant(interval=interval, variant=variant,
                                     variant_scorers=SCORERS, condition=cond)
        df = variant_scorers.tidy_scores([scores])
        df['rsid'], df['condition_label'] = rsid, label
        frames.append(df)
        print(f'{rsid} / {label}: {len(df)} rows', flush=True)

res = pd.concat(frames, ignore_index=True)
res.to_csv(out, index=False)
print(res.columns.tolist())
