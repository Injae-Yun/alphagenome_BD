"""Lee/Ravi…Raj, Brennand 2025 microglia MPRA (RajLabMSSM/AD_MPRA): allelic activity in
HMC3 and iPSC-derived microglia (iMGL), hg38.

This is the dataset Choi & Jeong 2026 used for their exploratory MPRA check (expression
score AUC 0.64 in HMC3, 0.48 in iMGL). We prepare the same labels so AG1 accessibility
scores and AG2 cell conditions can be tested on identical data.

Allele convention (checked against hg38 reference bases on a random sample):
  REF_match == TRUE  -> non_effect_allele is the reference; skew = logFC
  REF_match == FALSE -> effect_allele is the reference;     skew = -logFC
emVar = CRS == 'active' and FDR < 0.05 (the paper calls elements with no activity 'remove').

Output: data/results/lee2025_skew.csv, one row per variant with per-cell columns.
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT

RAW = ROOT / 'data' / 'raw' / 'lee2025'
tabs = {}
for cell in ['HMC3', 'iMGL']:
    t = pd.read_csv(RAW / f'{cell}_MPRA_AllelicActivity.tsv.gz', sep='\t')
    t = t[t.REF_match.astype(str).str.upper().isin(['TRUE', 'FALSE'])]
    t = t.dropna(subset=['bp']).astype({'bp': int})  # HMC3 table has bp as float with a few blanks
    ref_is_non_effect = t.REF_match.astype(str).str.upper() == 'TRUE'
    t['ref'] = np.where(ref_is_non_effect, t.non_effect_allele, t.effect_allele)
    t['alt'] = np.where(ref_is_non_effect, t.effect_allele, t.non_effect_allele)
    t['skew'] = np.where(ref_is_non_effect, t.logFC, -t.logFC)
    t['active'] = t.CRS == 'active'
    t['emvar'] = t.active & (t.fdr < 0.05)
    t = t[(t.ref.str.len() == 1) & (t.alt.str.len() == 1)]
    t['variant_id'] = t.chr.str.replace('chr', '') + '_' + t.bp.astype(str) + '_' + t.ref + '_' + t.alt
    # a variant can appear in several oligos; keep the most significant one per variant
    t = t.sort_values('fdr').drop_duplicates('variant_id')
    tabs[cell] = t.set_index('variant_id')[['rsID', 'chr', 'bp', 'ref', 'alt', 'skew', 'fdr', 'active', 'emvar']] \
                  .rename(columns={'chr': 'chrom', 'bp': 'pos'})
    print(f'{cell}: {len(t)} SNVs, {t.active.sum()} active elements, {t.emvar.sum()} emVars')

# --- align every variant to the hg38 reference base (Ensembl, cached) -----------------
# The REF_match convention holds for most rows, but some library variants have neither
# listed allele equal to the reference (AlphaGenome rejects those), so check all of them.
from agbd.refbase import align_alleles
for cell, t in tabs.items():
    t = t.reset_index()
    t, summary = align_alleles(t, RAW / 'hg38_ref_bases.csv', flip_cols=['skew'])
    t['variant_id'] = t.chrom.str.replace('chr', '') + '_' + t.pos.astype(str) + '_' + t.ref + '_' + t.alt
    tabs[cell] = t.set_index('variant_id').drop(columns='hg38_ref')
    print(f'{cell} allele check vs hg38: {summary}')

# --- merge the two cells -------------------------------------------------------------
m = tabs['HMC3'].add_suffix('_hmc3').join(tabs['iMGL'].add_suffix('_imgl'), how='outer')
for c in ['rsID', 'chrom', 'pos', 'ref', 'alt']:
    m[c] = m[f'{c}_hmc3'].combine_first(m[f'{c}_imgl'])
    m = m.drop(columns=[f'{c}_hmc3', f'{c}_imgl'])
m['pos'] = m.pos.astype(int)
m.index.name = 'variant_id'
both = m.emvar_hmc3.fillna(False) & m.emvar_imgl.fillna(False)
print(f'merged: {len(m)} variants; emVar in both cells {both.sum()}, '
      f'HMC3 only {(m.emvar_hmc3.fillna(False) & ~both).sum()}, iMGL only {(m.emvar_imgl.fillna(False) & ~both).sum()}')
for name in ['credible_sets.csv', 'ag2_stage2_sets.csv', 'ag2_pilot_variants.csv']:
    cs = pd.read_csv(ROOT / 'data' / name)
    print(f'overlap with {name}: {m.index.isin(cs.variant_id).sum()} variants')
out = ROOT / 'data' / 'results' / 'lee2025_skew.csv'
m.reset_index().to_csv(out, index=False)
print('wrote', out, m.shape)
