"""Tier 1, done properly: do AG2 scores single out variants whose regulatory mechanism
is already experimentally established, and do they point at the right gene and cell?

Without a reference distribution a raw score of +0.19 means nothing, so every statistic
here is read against a background of the AD/PD noncoding variants already in the cache
(fine-mapped credible-set variants and MPRA-tested variants: a conservative background,
since those are themselves enriched for regulatory function).

Three questions, each with its own null:
  S1 effect size   - is max |score| in the upper tail of the background for that
                     (cell, output)?  null: the background distribution itself.
  S2 gene + sign   - is the published target gene ranked near the top of the genes in the
                     window, and does the alt-vs-ref sign match the published direction?
                     null: uniform gene ranks; 50% for the sign.
  S3 cell          - is the published cell type ranked first among the five brain
                     conditions?  null: the same statistic on background variants with a
                     permuted assignment of expected cells, so any systematic preference
                     for one cell type is already priced in.

Usage: eval_positive_controls.py [--min-confidence high]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.ag2 import BRAIN, CONDITIONS, load_cache
from agbd.annotate import load_tss
from agbd.client import ROOT

EXPR = ['SC_GENE_EXPRESSION', 'RNA_SEQ']
N_PERM = 2000

p = argparse.ArgumentParser()
p.add_argument('--min-confidence', default='medium', choices=['high', 'medium'])
p.add_argument('--tag', default='')
args = p.parse_args()

pc = pd.read_csv(ROOT / 'data' / 'positive_controls.csv')
if args.min_confidence == 'high':
    pc = pc[pc.confidence == 'high']
raw = load_cache(ROOT / 'data' / 'cache' / 'ag2')
raw['cell'] = raw.condition.map(CONDITIONS)

scored = set(raw.variant_key)
missing = pc[~pc.variant_id.isin(scored)]
pc = pc[pc.variant_id.isin(scored)]
print(f'positive controls: {len(pc)} scored, {len(missing)} not yet scored')
if len(missing):
    print('  pending:', missing.rsid.tolist())
if pc.empty:
    sys.exit('nothing to evaluate yet')

# background = every other cached variant with all five brain conditions present
full = raw.groupby('variant_key').cell.nunique()
bg_ids = set(full[full >= len(BRAIN) + 1].index) - set(pc.variant_id)
bg = raw[raw.variant_key.isin(bg_ids)]
print(f'background: {len(bg_ids)} variants with all conditions\n')
pd.set_option('display.width', 220)


def per_cell_max(df):
    """max |raw_score| per variant x cell x output, over every gene and track."""
    return (df.assign(a=df.raw_score.abs())
              .groupby(['variant_key', 'cell', 'output_type']).a.max().rename('max_abs'))


# ---------- S1: effect size against the background -----------------------------------
pc_raw = raw[raw.variant_key.isin(pc.variant_id)]
bg_max, pc_max = per_cell_max(bg), per_cell_max(pc_raw)
rows = []
for (cell, out), g in bg_max.groupby(['cell', 'output_type']):
    ref = g.to_numpy()
    for vid, val in pc_max.xs((cell, out), level=('cell', 'output_type')).items():
        rows.append(dict(variant_id=vid, cell=cell, output_type=out, max_abs=val,
                         pctile=(ref < val).mean(), n_bg=len(ref)))
s1 = pd.DataFrame(rows).merge(pc[['variant_id', 'rsid', 'target_gene', 'expected_condition']], on='variant_id')
s1_exp = s1[s1.cell == s1.expected_condition]

print('=' * 100)
print('S1. Effect size: percentile of max |score| within the background, in the EXPECTED cell')
print('=' * 100)
for out, g in s1_exp.groupby('output_type'):
    w = wilcoxon(g.pctile - 0.5, alternative='greater') if len(g) >= 6 else None
    print(f'\n{out}: n={len(g)}, median percentile {g.pctile.median():.2f}, '
          f'fraction above the background 90th percentile {np.mean(g.pctile > 0.9):.2f}'
          + (f', Wilcoxon p={w.pvalue:.3g}' if w else ''))
    print(g.sort_values('pctile', ascending=False)[['rsid', 'target_gene', 'cell', 'max_abs', 'pctile']]
          .round(3).to_string(index=False))

# ---------- S1b: the same question for AG1/Atlas, which has no cell conditioning -------
AG1 = ['avi_quantile', 'rna_seq_maxq_all', 'cage_maxq_all', 'dnase_maxq_all',
       'dnase_maxq_brain', 'atac_maxq_all']
atlas_files = {'poscon': 'atlas_features_poscon.csv', 'background': 'atlas_features.csv',
               'background_stage2': 'atlas_features_stage2.csv'}
atlas = {k: pd.read_csv(ROOT / 'data' / 'results' / v, index_col=0)
         for k, v in atlas_files.items() if (ROOT / 'data' / 'results' / v).exists()}
if 'poscon' in atlas:
    key = pc.assign(atlas_variant=pc.chrom + ':' + pc.pos.astype(str) + ':' + pc.ref + '>' + pc.alt)
    a_pc = key.join(atlas['poscon'], on='atlas_variant')
    a_bg = pd.concat([v for k, v in atlas.items() if k.startswith('background')])
    a_bg = a_bg[~a_bg.index.isin(key.atlas_variant)]
    print('\n' + '-' * 100)
    print(f'S1b. AG1/Atlas on the same variants (background: {len(a_bg)} AD/PD credible-set variants)')
    print('-' * 100)
    have = [c for c in AG1 if c in a_pc.columns and a_pc[c].notna().any()]
    pct = pd.DataFrame({c: [(a_bg[c].dropna() < v).mean() if pd.notna(v) else np.nan
                            for v in a_pc[c]] for c in have}, index=a_pc.rsid)
    print(pct.round(3).to_string())
    print('median percentile per score:')
    print(pct.median().round(3).to_string())
else:
    print('\n(AG1/Atlas skipped: run atlas_scores.py data/positive_controls.csv '
          'data/results/atlas_features_poscon.csv)')

# ---------- S2: is the published target gene ranked top, with the published sign? ------
expr = raw[raw.output_type.isin(EXPR) & raw.variant_key.isin(pc.variant_id)]
gene = (expr.assign(a=expr.raw_score.abs())
            .groupby(['variant_key', 'cell', 'output_type', 'gene_name'])
            .agg(signed=('raw_score', 'mean'), max_abs=('a', 'max')).reset_index())
gene['rank'] = gene.groupby(['variant_key', 'cell', 'output_type']).max_abs.rank(ascending=False)
gene['n_genes'] = gene.groupby(['variant_key', 'cell', 'output_type']).max_abs.transform('size')
gene['gene_pctile'] = 1 - (gene['rank'] - 0.5) / gene.n_genes

tg = gene.merge(pc[['variant_id', 'rsid', 'target_gene', 'expected_condition', 'expected_sign',
                    'disease', 'confidence']].rename(columns={'variant_id': 'variant_key'}),
                left_on=['variant_key', 'gene_name'], right_on=['variant_key', 'target_gene'])
tg_exp = tg[tg.cell == tg.expected_condition].copy()
tg_exp['sign_ok'] = np.sign(tg_exp.signed) == tg_exp.expected_sign
lost = set(pc.rsid) - set(tg.rsid)
if lost:
    print(f'\nWARNING: target gene not among the scored genes for {len(lost)} variant(s): '
          f'{sorted(lost)} - the gene is outside the window or under another symbol, '
          f'so these are excluded from S2/S3 rather than counted as failures')

# Distance baseline: if the target gene also happens to be the closest gene, a top model
# rank is no evidence that the model learned anything beyond proximity. Rank the same
# gene set by TSS distance so the two rankings can be compared variant by variant.
tss = load_tss(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather')
pos = pc.set_index('variant_id')[['chrom', 'pos']]
dist_rank = {}
for vid, g in gene.groupby('variant_key'):
    if vid not in pos.index:
        continue
    c, p = pos.loc[vid, 'chrom'], pos.loc[vid, 'pos']
    t = tss[tss.chrom == c].groupby('tss_gene').tss.apply(lambda s: np.min(np.abs(s - p)))
    names = g.gene_name.unique()
    d = pd.Series({n: t.get(n, np.inf) for n in names})
    r = d.rank(method='min')
    dist_rank.update({(vid, n): (r[n], d[n]) for n in names})
tg_exp['dist_rank'] = [dist_rank.get((v, g), (np.nan, np.nan))[0]
                       for v, g in zip(tg_exp.variant_key, tg_exp.gene_name)]
tg_exp['tss_distance'] = [dist_rank.get((v, g), (np.nan, np.nan))[1]
                          for v, g in zip(tg_exp.variant_key, tg_exp.gene_name)]

print('\n' + '=' * 100)
print('S2. Target gene: rank among genes in the window, and sign of the alt-vs-ref effect')
print('=' * 100)
for out, g in tg_exp.groupby('output_type'):
    g = g.sort_values('gene_pctile', ascending=False)
    print(f'\n{out} in the expected cell (n={len(g)}):')
    print(g[['rsid', 'target_gene', 'cell', 'signed', 'expected_sign', 'sign_ok', 'rank',
             'n_genes', 'gene_pctile', 'dist_rank', 'tss_distance']].round(4).to_string(index=False))
    if len(g) >= 5:
        w = wilcoxon(g.gene_pctile - 0.5, alternative='greater')
        print(f'  gene rank: median percentile {g.gene_pctile.median():.3f} '
              f'(uniform null 0.5), Wilcoxon p={w.pvalue:.3g}')
    cmp = g.dropna(subset=['dist_rank'])
    if len(cmp):
        better = (cmp['rank'] < cmp.dist_rank).sum()
        worse = (cmp['rank'] > cmp.dist_rank).sum()
        print(f'  vs distance baseline: model ranks the target better in {better}/{len(cmp)}, '
              f'worse in {worse}, tied in {len(cmp) - better - worse} '
              f'(nearest gene is the target in {int((cmp.dist_rank == 1).sum())}/{len(cmp)})')
    known = g.dropna(subset=['expected_sign'])
    if len(known) >= 5:
        b = binomtest(int(known.sign_ok.sum()), len(known), 0.5, alternative='greater')
        print(f'  direction: {int(known.sign_ok.sum())}/{len(known)} match the literature, p={b.pvalue:.3g}')
        liv = tg[(tg.cell == 'hepatocyte') & (tg.output_type == out)].copy()
        liv['sign_ok'] = np.sign(liv.signed) == liv.expected_sign
        liv = liv.dropna(subset=['expected_sign'])
        if len(liv):
            print(f'  (liver control, same genes: {int(liv.sign_ok.sum())}/{len(liv)} match)')

# ---------- S3: does the published cell type rank first? ------------------------------
print('\n' + '=' * 100)
print('S3. Cell specificity: rank of the expected cell among the five brain conditions')
print('=' * 100)
rng = np.random.default_rng(0)
want = pc.set_index('variant_id').expected_condition

for out in ['SC_ATAC'] + EXPR:
    # positive controls: the published target gene for expression, the variant itself for ATAC
    if out == 'SC_ATAC':
        v = (pc_raw[pc_raw.output_type == out].assign(a=lambda x: x.raw_score.abs())
             .groupby(['variant_key', 'cell']).a.max().unstack('cell'))
    else:
        v = (tg[tg.output_type == out].assign(a=lambda x: x.max_abs)
             .pivot_table(index='variant_key', columns='cell', values='a'))
    v = v.reindex(columns=BRAIN).dropna()
    if v.empty:
        print(f'\n{out}: no scored target genes'); continue
    exp_cell = want.reindex(v.index)
    ranks = v.rank(axis=1, ascending=False)
    obs_rank = np.array([ranks.loc[i, c] for i, c in exp_cell.items()])
    top = float(np.mean(obs_rank == 1))

    # background: one designated gene per variant, chosen cell-neutrally (largest mean
    # |score| across the brain conditions), then the same ranking across cells
    if out == 'SC_ATAC':
        bv = (bg[bg.output_type == out].assign(a=lambda x: x.raw_score.abs())
              .groupby(['variant_key', 'cell']).a.max().unstack('cell'))
    else:
        bgg = (bg[bg.output_type == out].assign(a=lambda x: x.raw_score.abs())
               .groupby(['variant_key', 'gene_name', 'cell']).a.max().unstack('cell'))
        bgg = bgg.reindex(columns=BRAIN).dropna()
        pick = bgg.mean(axis=1).groupby(level='variant_key').idxmax()
        bv = bgg.loc[pick.to_numpy()].reset_index(level='gene_name', drop=True)
    bv = bv.reindex(columns=BRAIN).dropna()
    bgr = bv.rank(axis=1, ascending=False).to_numpy()
    # null: give background variants the positive controls' mix of expected cells
    cols = {c: i for i, c in enumerate(BRAIN)}
    comp = np.array([cols[c] for c in exp_cell])
    null_top = np.array([(bgr[rng.integers(0, len(bgr), len(comp)), rng.permutation(comp)] == 1).mean()
                         for _ in range(N_PERM)])
    print(f'\n{out}: n={len(v)} variants, expected cell ranked first in {top:.2f} '
          f'(background with the same cell mix: {null_top.mean():.2f}, '
          f'permutation p={(1 + (null_top >= top).sum()) / (1 + N_PERM):.3g})')
    print(f'  mean rank {obs_rank.mean():.2f} of {len(BRAIN)} (null {bgr.mean():.2f})')
    show = pd.DataFrame({'rsid': pc.set_index('variant_id').rsid.reindex(v.index),
                         'expected': exp_cell, 'rank': obs_rank,
                         'top_cell': v.idxmax(axis=1)}).sort_values('rank')
    print(show.to_string(index=False))

(ROOT / 'results').mkdir(exist_ok=True)
s1.round(4).to_csv(ROOT / 'results' / f'poscon_effect_size{args.tag}.csv', index=False)
tg_exp.round(4).to_csv(ROOT / 'results' / f'poscon_target_gene{args.tag}.csv', index=False)
print(f'\nwrote results/poscon_effect_size{args.tag}.csv, results/poscon_target_gene{args.tag}.csv')
