"""Stage 2 candidate sets: multi-study credible sets whose max-PIP variant is a confident answer.

Why: in the pilot, 16/26 AD sets had a max PIP < 0.5, so the "correct" variant was
itself a coin flip. Here we pool SuSiE-inf credible sets from several AD/PD GWAS,
keep sets of 2-10 variants whose max PIP >= --min-pip, and collapse sets that
overlap across studies (same locus fine-mapped twice) to the most confident one.

Usage: python scripts/build_highconf_sets.py [--min-pip 0.5]
Writes data/ag2_stage2_sets.csv (all variants of the kept sets) and
       data/ag2_stage2_variants.csv (noncoding SNVs not already scored by AG2).
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.annotate import CODING
from agbd.client import ROOT

p = argparse.ArgumentParser()
p.add_argument('--min-pip', type=float, default=0.5)
p.add_argument('--min-size', type=int, default=2)
p.add_argument('--max-size', type=int, default=10)
args = p.parse_args()

cs = pd.read_csv(ROOT / 'data' / 'credible_sets_ext.csv')
cs = cs[cs.method.str.contains('SuSiE', case=False, na=False)]
n_cases = cs.groupby('study_id').lead_p.size()  # proxy for study weight if nCases missing

grp = cs.groupby('study_locus_id')
info = grp.agg(disease=('disease', 'first'), study_id=('study_id', 'first'), n=('pip', 'size'),
               pip_max=('pip', 'max'), chrom=('chrom', 'first'), start=('pos', 'min'), end=('pos', 'max'))
keep = info[info.n.between(args.min_size, args.max_size) & (info.pip_max >= args.min_pip)].copy()
print(f'sets of size {args.min_size}-{args.max_size} with max PIP >= {args.min_pip}, before dedup:')
print(keep.groupby(['disease', 'study_id']).size().to_string())

# collapse sets that share any variant (within disease); keep the highest max-PIP, then smallest set
members = cs[cs.study_locus_id.isin(keep.index)].groupby('study_locus_id').variant_id.apply(set)
keep = keep.sort_values(['pip_max', 'n'], ascending=[False, True])
chosen, taken = [], {dz: set() for dz in keep.disease.unique()}
for sid, row in keep.iterrows():
    if members[sid] & taken[row.disease]:
        continue
    chosen.append(sid)
    taken[row.disease] |= members[sid]
sets = cs[cs.study_locus_id.isin(chosen)].copy()
sets['coding'] = sets.consequence.isin(CODING)
sets['is_snv'] = (sets.ref.str.len() == 1) & (sets.alt.str.len() == 1)
sets['pip_max'] = sets.groupby('study_locus_id').pip.transform('max')
summary = sets.groupby('study_locus_id').agg(disease=('disease', 'first'), n=('pip', 'size'),
                                             pip_max=('pip', 'max'), n_coding=('coding', 'sum'),
                                             n_indel=('is_snv', lambda s: (~s).sum()))
print('\nafter dedup, per disease:')
print(summary.groupby('disease').agg(sets=('n', 'size'), variants=('n', 'sum'),
                                     sets_with_coding=('n_coding', lambda s: (s > 0).sum()),
                                     sets_with_indel=('n_indel', lambda s: (s > 0).sum())).to_string())
print('\nmax-PIP distribution of kept sets:')
print(summary.groupby('disease').pip_max.describe()[['count', 'min', '25%', '50%', '75%']].round(2).to_string())

sets.to_csv(ROOT / 'data' / 'ag2_stage2_sets.csv', index=False)

# variants still to score: noncoding SNVs in sets where every variant is a noncoding SNV
# (a set with a coding or indel variant cannot be fully ranked, so it is dropped from the top-1 task)
ok = sets.groupby('study_locus_id').apply(lambda g: (~g.coding).all() & g.is_snv.all(), include_groups=False)
todo = sets[sets.study_locus_id.isin(ok[ok].index)]
cache = ROOT / 'data' / 'cache' / 'ag2'
scored = {f.name.split('__')[0] for f in cache.glob('*.parquet')} if cache.exists() else set()
todo = todo.assign(already_scored=todo.variant_id.isin(scored))
print(f"\nfully rankable sets: {todo.groupby('disease').study_locus_id.nunique().to_dict()}, "
      f"variants: {todo.groupby('disease').size().to_dict()}, "
      f"new AG2 jobs: {(~todo.drop_duplicates('variant_id').already_scored).sum() * 6}")
todo.to_csv(ROOT / 'data' / 'ag2_stage2_variants.csv', index=False)
