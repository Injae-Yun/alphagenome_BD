"""Turn the curated literature table of validated AD/PD regulatory variants into a
scoring job table for run_ag2_queue.py.

Input : data/positive_controls_literature.csv (hand-curated; see docs/06_positive_controls.md)
Output: data/positive_controls.csv

Coordinates and alleles come from Ensembl, never from the literature table, which lists
only rsIDs. Many of these loci are multi-allelic in dbSNP while the paper studied one
substitution, so `alt` is chosen using the reported effect allele (or the risk allele for
rows without a usable direction).

Sign convention: every score downstream is alt-vs-ref, so the table is keyed on the
allele whose effect the paper actually measured (`effect_allele`), not on the risk allele.
A benchmark asks whether the model gets allele -> molecular effect right; which allele
carries disease risk is provenance, and several papers never state it. `expected_sign` is
what the readout's score should be if the model reproduces the published mechanism:
  alt == effect allele, effect allele raises the readout ->  +1
  alt == effect allele, effect allele lowers the readout ->  -1
  effect allele == hg38 reference -> alt is the other allele, so the sign flips.

`direction_readout` says what the direction was measured on, which decides the test a row
can enter: `gene_expression` rows test the model's expression outputs, `element_activity`
rows (reporter or accessibility only, often in a non-neural line) test accessibility, and
`none` rows carry no usable direction and are used only for effect size and cell type.

`direction_grade` stratifies directional evidence by biological reliability:
  A - single-SNP isogenic editing (prime/base/Cas9 allelic series or allele deletion) in
      a disease-relevant lineage measuring endogenous expression or chromatin accessibility
  B - convergent endogenous evidence: element-level CRISPR polarity in the disease cell
      type + concordant endogenous caQTL/ASE/eQTL/TF perturbation in the same lineage
  C - heterologous cell-line (HEK293T, K562, hepatoma) episomal reporter direction only
  D - direction withheld (`none`) due to cross-assay conflict or lack of allele-level data
`direction_flag` marks rows for sensitivity checks (`clean`, `isoform_or_bulk_disputed`,
`weak_reporter_effect`, `cross_assay_conflict`).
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
for c in ['effect_allele', 'effect', 'direction_readout', 'direction_grade', 'direction_flag',
          'risk_allele', 'expected_cell', 'confidence']:
    if c in lit.columns:
        lit[c] = lit[c].astype('string').str.strip()
lit['effect'] = lit.effect.str.lower().fillna('none')
lit['direction_readout'] = lit.direction_readout.str.lower().fillna('none')
lit['direction_grade'] = lit.direction_grade.str.upper()
lit['direction_flag'] = lit.direction_flag.str.lower().fillna('clean')
bad_rows = lit[(lit.effect.ne('none')) != (lit.direction_readout.ne('none'))]
if len(bad_rows):
    sys.exit(f'effect and direction_readout must both be set or both be none: {bad_rows.rsid.tolist()}')
bad_grade = lit[~lit.direction_grade.isin(['A', 'B', 'C', 'D'])
                | (lit.direction_grade.eq('D') != lit.direction_readout.eq('none'))]
if len(bad_grade):
    sys.exit(f'direction_grade must be A/B/C (with direction) or D (when direction is none): '
             f'{bad_grade.rsid.tolist()}')
print(f'{len(lit)} curated variants ({lit.disease.value_counts().to_dict()})')

coord = rsid_coordinates(lit.rsid).rename(columns={'note': 'ensembl_note'})
d = lit.join(coord, on='rsid')
bad = d.ref.isna()
if bad.any():
    print('\ndropped (no usable hg38 SNV):')
    print(d.loc[bad, ['rsid', 'target_gene', 'ensembl_note']].to_string(index=False))
d = d[~bad].copy()

# --- pick alt from the effect allele ---------------------------------------------
# The effect allele is the allele whose molecular effect the paper measured. When no
# direction is usable (effect == none) the row still needs one alt to score, and the
# risk allele is the natural choice; failing that, the first alternate allele.
d['effect_allele'] = d.effect_allele.str.upper()
d['risk_allele'] = d.risk_allele.str.upper()
alt_opts = d.alt_options.str.split(',')
pick = d.effect_allele.where(d.effect_allele.notna(), d.risk_allele)
pick = pick.where(pick.notna(), [o[0] for o in alt_opts])
pick_is_ref = pick == d.ref
pick_is_alt = pd.Series([a in o for a, o in zip(pick, alt_opts)], index=d.index)
unusable = ~pick_is_ref & ~pick_is_alt
if unusable.any():
    print('\ndropped (effect/risk allele not among Ensembl alleles):')
    print(d.loc[unusable, ['rsid', 'effect_allele', 'risk_allele', 'allele_string']].to_string(index=False))
d, pick, pick_is_ref = d[~unusable].copy(), pick[~unusable], pick_is_ref[~unusable]
# when the picked allele is the reference, score the first listed alternate instead
d['alt'] = np.where(pick_is_ref, [o[0] for o in d.alt_options.str.split(',')], pick)
d['alt_is_effect'] = ~pick_is_ref & d.effect_allele.notna()
d['alt_is_risk'] = d.alt == d.risk_allele

sign = d.effect.map({'increase': 1, 'decrease': -1}).astype('Int64')
d['expected_sign'] = np.where(d.alt_is_effect, sign, -sign)
d.loc[sign.isna(), 'expected_sign'] = pd.NA
d.loc[d.direction_readout.eq('none'), 'expected_sign'] = pd.NA

# expected cell: a brain cell type we score, or `non_brain` when the effect was shown
# in a cell line the panel does not contain (the row then skips the cell-type test)
cell = d.expected_cell.str.lower()
d['expected_condition'] = cell.map(CELL_MAP)
unknown = d.expected_condition.isna() & cell.ne('non_brain')
if unknown.any():
    sys.exit(f'unknown expected_cell: {d.loc[unknown, "expected_cell"].unique().tolist()}')

d['variant_id'] = d.chrom.str.replace('chr', '') + '_' + d.pos.astype(str) + '_' + d.ref + '_' + d.alt
d['study_locus_id'] = 'poscon_' + d.rsid          # run_ag2_queue groups jobs by this
d['pip'] = 1.0                                    # placeholder; these are not fine-mapped sets

cols = ['variant_id', 'rsid', 'chrom', 'pos', 'ref', 'alt', 'effect_allele', 'effect', 'alt_is_effect',
        'risk_allele', 'alt_is_risk', 'allele_string', 'maf', 'consequence', 'ensembl_note', 'disease',
        'target_gene', 'expected_sign', 'direction_readout', 'direction_grade', 'direction_flag',
        'expected_cell', 'expected_condition', 'evidence_type', 'citation', 'confidence',
        'study_locus_id', 'pip']
out = d[[c for c in cols if c in d.columns]]
path = ROOT / 'data' / 'positive_controls.csv'
out.to_csv(path, index=False)
print(f'\nwrote {path} ({len(out)} variants)')
print(out[['rsid', 'disease', 'chrom', 'pos', 'ref', 'alt', 'effect_allele', 'alt_is_effect', 'target_gene',
           'expected_sign', 'direction_readout', 'direction_grade', 'direction_flag',
           'expected_condition', 'confidence']].to_string(index=False))
print('\nby direction readout:', out.direction_readout.value_counts().to_dict(),
      '| by direction grade:', out.direction_grade.value_counts().sort_index().to_dict(),
      '| by confidence:', out.confidence.value_counts().to_dict())
print('\ncoding consequences (should be none):',
      out.consequence[out.consequence.str.contains('missense|stop|frameshift|synonymous', na=False)].tolist())
