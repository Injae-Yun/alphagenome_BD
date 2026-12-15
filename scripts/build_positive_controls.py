"""Turn the curated literature table of validated AD/PD regulatory variants into a
scoring job table for run_ag2_queue.py.

Input : data/positive_controls_literature.csv (hand-curated; see docs/06_positive_controls.md)
Output: data/positive_controls.csv

Coordinates and alleles come from Ensembl, never from the literature table, which lists
only rsIDs. Many of these loci are multi-allelic in dbSNP while the paper studied one
substitution, so `alt` is chosen using the reported risk allele.

Sign convention: every score downstream is alt-vs-ref. `expected_sign` is what the
target gene's score should be if the model reproduces the published mechanism:
  alt == risk allele  and risk allele raises the target ->  +1
  alt == risk allele  and risk allele lowers the target ->  -1
  risk allele == hg38 reference  -> alt is the non-risk allele, so the sign flips.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT
from agbd.refbase import rsid_coordinates

# literature cell type -> the AG2 condition we actually score (see agbd.ag2.CONDITIONS)
CELL_MAP = {
    'microglia': 'microglia',
    'glutamatergic_neuron': 'glut_neuron',
    'gabaergic_neuron': 'glut_neuron',  # no GABAergic condition in the scored panel
    'neuron': 'glut_neuron',
    'astrocyte': 'astrocyte',
    'oligodendrocyte': 'oligodendrocyte',
    'opc': 'oligodendrocyte',
    'dopaminergic_neuron': 'da_neuron',
}

lit = pd.read_csv(ROOT / 'data' / 'positive_controls_literature.csv')
lit['rsid'] = lit.rsid.str.strip().str.lower()
print(f'{len(lit)} curated variants ({lit.disease.value_counts().to_dict()})')

coord = rsid_coordinates(lit.rsid).rename(columns={'note': 'ensembl_note'})
d = lit.join(coord, on='rsid')
bad = d.ref.isna()
if bad.any():
    print('\ndropped (no usable hg38 SNV):')
    print(d.loc[bad, ['rsid', 'target_gene', 'ensembl_note']].to_string(index=False))
d = d[~bad].copy()

# --- pick alt from the risk allele -------------------------------------------------
d['risk_allele'] = d.risk_allele.str.strip().str.upper()
alt_opts = d.alt_options.str.split(',')
risk_is_ref = d.risk_allele == d.ref
risk_is_alt = [r in o for r, o in zip(d.risk_allele, alt_opts)]
unusable = ~risk_is_ref & ~pd.Series(risk_is_alt, index=d.index)
if unusable.any():
    print('\ndropped (risk allele not among Ensembl alleles):')
    print(d.loc[unusable, ['rsid', 'risk_allele', 'allele_string']].to_string(index=False))
d = d[~unusable].copy()
risk_is_ref = d.risk_allele == d.ref
# when the risk allele is the reference, score the first listed alternate instead
d['alt'] = np.where(risk_is_ref, [o[0] for o in d.alt_options.str.split(',')], d.risk_allele)
d['alt_is_risk'] = ~risk_is_ref

eff = d.risk_allele_effect.str.strip().str.lower()
sign = eff.map({'increase': 1, 'decrease': -1}).astype('Int64')
d['expected_sign'] = np.where(d.alt_is_risk, sign, -sign)
d.loc[eff.eq('unknown') | sign.isna(), 'expected_sign'] = pd.NA

d['expected_condition'] = d.expected_cell.str.strip().str.lower().map(CELL_MAP)
if d.expected_condition.isna().any():
    print('\nno AG2 condition for:', d.loc[d.expected_condition.isna(), 'expected_cell'].unique().tolist())

d['variant_id'] = d.chrom.str.replace('chr', '') + '_' + d.pos.astype(str) + '_' + d.ref + '_' + d.alt
d['study_locus_id'] = 'poscon_' + d.rsid          # run_ag2_queue groups jobs by this
d['pip'] = 1.0                                    # placeholder; these are not fine-mapped sets

cols = ['variant_id', 'rsid', 'chrom', 'pos', 'ref', 'alt', 'alt_is_risk', 'risk_allele',
        'allele_string', 'maf', 'consequence', 'ensembl_note', 'disease', 'target_gene', 'expected_sign',
        'expected_cell', 'expected_condition', 'evidence_type', 'citation', 'confidence',
        'study_locus_id', 'pip']
out = d[[c for c in cols if c in d.columns]]
path = ROOT / 'data' / 'positive_controls.csv'
out.to_csv(path, index=False)
print(f'\nwrote {path} ({len(out)} variants)')
print(out[['rsid', 'chrom', 'pos', 'ref', 'alt', 'alt_is_risk', 'target_gene',
           'expected_sign', 'expected_condition', 'confidence']].to_string(index=False))
print('\ncoding consequences (should be none):',
      out.consequence[out.consequence.str.contains('missense|stop|frameshift|synonymous', na=False)].tolist())
