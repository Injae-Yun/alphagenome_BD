"""Load cached AG2 scores and turn them into per-variant features."""
from pathlib import Path

import numpy as np
import pandas as pd

CONDITIONS = {
    'UBERON:0009834_CL:0000129': 'microglia',
    'UBERON:0009834_CL:0000127': 'astrocyte',
    'UBERON:0009834_CL:0000679': 'glut_neuron',
    'UBERON:0009834_CL:0000128': 'oligodendrocyte',
    'UBERON:0001891_CL:0000700': 'da_neuron',
    'CL:0000182': 'hepatocyte',
}
BRAIN = [v for v in CONDITIONS.values() if v != 'hepatocyte']
OUTPUTS = {'SC_GENE_EXPRESSION': 'scexpr', 'RNA_SEQ': 'rna', 'SC_ATAC': 'scatac'}


def load_cache(cache_dir, extra_cols=()):
    files = sorted(Path(cache_dir).glob('*.parquet'))
    cols = ['variant_key', 'condition', 'output_type', 'gene_name', 'track_name', 'imputation_mode', 'raw_score', *extra_cols]
    return pd.concat([pd.read_parquet(f, columns=cols) for f in files], ignore_index=True)


def condition_features(raw):
    """One row per (variant, condition): max |raw_score| per output, over all tracks
    and over observed tracks only (the latter controls for imputed-assay bias)."""
    raw = raw.assign(abs_score=raw.raw_score.abs(), cell=raw.condition.map(CONDITIONS),
                     out=raw.output_type.map(OUTPUTS))
    allt = raw.pivot_table(index=['variant_key', 'cell'], columns='out', values='abs_score', aggfunc='max')
    obs = raw[raw.imputation_mode == 'observed'].pivot_table(
        index=['variant_key', 'cell'], columns='out', values='abs_score', aggfunc='max')
    return allt.join(obs.add_suffix('_obs'), how='left')


def variant_features(cond):
    """Wide per-variant table: one column per (output, cell), plus brain max and
    brain-minus-liver specificity. Brain aggregates are NaN unless all brain cells are present."""
    wide = cond.unstack('cell')
    wide.columns = [f'ag2_{o}_{c}' for o, c in wide.columns]
    for o in cond.columns:
        cols = [f'ag2_{o}_{c}' for c in BRAIN if f'ag2_{o}_{c}' in wide]
        if len(cols) == len(BRAIN):
            wide[f'ag2_{o}_brainmax'] = wide[cols].max(axis=1, skipna=False)
            if f'ag2_{o}_hepatocyte' in wide:
                wide[f'ag2_{o}_brain_vs_liver'] = wide[f'ag2_{o}_brainmax'] - wide[f'ag2_{o}_hepatocyte']
    return wide
