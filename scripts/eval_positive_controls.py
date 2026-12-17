"""Tier 1, done properly: do AG2 scores single out variants whose regulatory mechanism
is already experimentally established, and do they point at the right gene and cell?

Without a reference distribution a raw score of +0.19 means nothing, so every statistic
here is read against a background of the AD/PD noncoding variants already in the cache
(fine-mapped credible-set variants and MPRA-tested variants: a conservative background,
since those are themselves enriched for regulatory function).

Three questions, each with its own null:
  S1 effect size   - is max |score| in the upper tail of the background for that
                     (cell, output)?  null: the background distribution itself.
                     Reported in the published cell when there is one, and as the max over
                     the five brain cells for every variant.
  S2 gene + sign   - is the published target gene ranked near the top of the genes in the
                     window, and does the alt-vs-ref sign match the published direction?
                     null: uniform gene ranks; 50% for the sign. The sign is tested on the
                     output the paper measured: expression outputs for `gene_expression`
                     rows, scATAC for `element_activity` rows (reporter/accessibility only).
  S3 cell          - is the published cell type ranked first among the five brain
                     conditions?  null: the same statistic on background variants with a
                     permuted assignment of expected cells, so any systematic preference
                     for one cell type is already priced in. Rows whose evidence comes from
                     a non-brain cell line (`non_brain`) are not in this test.

Usage: eval_positive_controls.py [--min-confidence high] [--disease AD,PD] [--tag _x]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.ag2 import BRAIN, CONDITIONS, load_cache
from agbd.annotate import load_tss
from agbd.client import ROOT

EXPR = ['SC_GENE_EXPRESSION', 'RNA_SEQ']
N_PERM = 2000

p = argparse.ArgumentParser()
p.add_argument('--min-confidence', default='medium', choices=['high', 'medium'])
p.add_argument('--disease', default=None, help='comma-separated subset, e.g. AD,PD')
p.add_argument('--tag', default='')
args = p.parse_args()

pc = pd.read_csv(ROOT / 'data' / 'positive_controls.csv')
if 'direction_grade' not in pc.columns:
    pc['direction_grade'] = np.where(pc.direction_readout.eq('none'), 'D', 'C')
if 'direction_flag' not in pc.columns:
    pc['direction_flag'] = 'clean'
if args.min_confidence == 'high':
    pc = pc[pc.confidence == 'high']
if args.disease:
    pc = pc[pc.disease.isin(args.disease.split(','))]
raw = load_cache(ROOT / 'data' / 'cache' / 'ag2')
raw['cell'] = raw.condition.map(CONDITIONS)

scored = set(raw.variant_key)
missing = pc[~pc.variant_id.isin(scored)]
pc = pc[pc.variant_id.isin(scored)].copy()
print(f'positive controls: {len(pc)} scored, {len(missing)} not yet scored')
if len(missing):
    print('  pending:', missing.rsid.tolist())
if pc.empty:
    sys.exit('nothing to evaluate yet')
print('  by disease:', pc.disease.value_counts().to_dict(),
      '| by readout:', pc.direction_readout.value_counts().to_dict(),
      '| by grade:', pc.direction_grade.value_counts().sort_index().to_dict(),
      '| with a brain cell:', int(pc.expected_condition.notna().sum()))

# background = every other cached AD/PD variant with all conditions present
# (exclude non-AD/PD genome-wide SingleBrain `cell_dominant_eqtl` variants if present in shared cache)
non_adpd = set()
t3_path = ROOT / 'data' / 'tier3_ag2_variants.csv'
if t3_path.exists():
    t3_v = pd.read_csv(t3_path)
    non_adpd = set(t3_v.loc[t3_v.panel == 'cell_dominant_eqtl', 'variant_id'])
full = raw.groupby('variant_key').cell.nunique()
bg_ids = set(full[full >= len(BRAIN) + 1].index) - set(pc.variant_id) - non_adpd
bg = raw[raw.variant_key.isin(bg_ids)]
print(f'background: {len(bg_ids)} variants with all conditions\n')
pd.set_option('display.width', 250)
pd.set_option('display.max_rows', 200)
meta = pc.set_index('variant_id')


def per_cell_max(df):
    """max |raw_score| per variant x cell x output, over every gene and track."""
    return (df.assign(a=df.raw_score.abs())
              .groupby(['variant_key', 'cell', 'output_type']).a.max().rename('max_abs'))


def pctile_of(values, ref):
    ref = np.asarray(ref)
    return np.array([(ref < v).mean() for v in values])


# ---------- S1: effect size against the background -----------------------------------
pc_raw = raw[raw.variant_key.isin(pc.variant_id)]
bg_max, pc_max = per_cell_max(bg), per_cell_max(pc_raw)
rows = []
for (cell, out), g in bg_max.groupby(['cell', 'output_type']):
    sub = pc_max.xs((cell, out), level=('cell', 'output_type'))
    for vid, pct in zip(sub.index, pctile_of(sub.to_numpy(), g.to_numpy())):
        rows.append(dict(variant_id=vid, cell=cell, output_type=out, max_abs=sub[vid], pctile=pct, n_bg=len(g)))
s1 = pd.DataFrame(rows).merge(pc[['variant_id', 'rsid', 'disease', 'target_gene', 'expected_condition']], on='variant_id')
s1_exp = s1[s1.cell == s1.expected_condition]

# brain max: one number per variant and output, comparable across rows with and without a cell
def brain_max(m):
    m = m.reset_index()
    return m[m.cell.isin(BRAIN)].groupby(['variant_key', 'output_type']).max_abs.max()
bm_bg, bm_pc = brain_max(bg_max), brain_max(pc_max)
bm_rows = []
for out, g in bm_bg.groupby('output_type'):
    sub = bm_pc.xs(out, level='output_type')
    bm_rows.append(pd.DataFrame({'variant_id': sub.index, 'output_type': out, 'brainmax': sub.to_numpy(),
                                 'pctile_brainmax': pctile_of(sub.to_numpy(), g.to_numpy())}))
s1_bm = pd.concat(bm_rows).merge(pc[['variant_id', 'rsid', 'disease', 'target_gene', 'expected_condition']], on='variant_id')

print('=' * 110)
print('S1. Effect size: percentile of max |score| within the background')
print('=' * 110)
for out in ['SC_ATAC'] + EXPR:
    g = s1_exp[s1_exp.output_type == out]
    b = s1_bm[s1_bm.output_type == out]
    print(f'\n{out}:')
    if len(g):
        w = wilcoxon(g.pctile - 0.5, alternative='greater') if len(g) >= 6 else None
        h = s1[(s1.cell == 'hepatocyte') & (s1.output_type == out) & s1.variant_id.isin(g.variant_id)]
        print(f'  in the published cell (n={len(g)}): AUROC(=mean pctile)={g.pctile.mean():.3f}, '
              f'median pctile={g.pctile.median():.2f}, >90th={np.mean(g.pctile > 0.9):.2f}'
              + (f', Wilcoxon p={w.pvalue:.3g}' if w else '')
              + (f' | hepatocyte AUROC={h.pctile.mean():.3f}, median={h.pctile.median():.2f}' if len(h) else ''))
    w = wilcoxon(b.pctile_brainmax - 0.5, alternative='greater') if len(b) >= 6 else None
    print(f'  brain max (n={len(b)}): AUROC(=mean pctile)={b.pctile_brainmax.mean():.3f}, '
          f'median pctile={b.pctile_brainmax.median():.2f}, >90th={np.mean(b.pctile_brainmax > 0.9):.2f}'
          + (f', Wilcoxon p={w.pvalue:.3g}' if w else ''))
    tab = b.merge(g[['variant_id', 'pctile']], on='variant_id', how='left')
    print(tab.sort_values('pctile_brainmax', ascending=False)
             [['rsid', 'disease', 'target_gene', 'expected_condition', 'brainmax', 'pctile_brainmax', 'pctile']]
             .rename(columns={'pctile': 'pctile_in_cell'}).round(3).to_string(index=False))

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
    print('\n' + '-' * 110)
    print(f'S1b. AG1/Atlas on the same variants (background: {len(a_bg)} AD/PD credible-set variants)')
    print('-' * 110)
    have = [c for c in AG1 if c in a_pc.columns and a_pc[c].notna().any()]
    pct = pd.DataFrame({c: [(a_bg[c].dropna() < v).mean() if pd.notna(v) else np.nan
                            for v in a_pc[c]] for c in have}, index=a_pc.rsid)
    print(pct.round(3).to_string())
    print('AUROC (=mean percentile) and median percentile per score:')
    print(pd.DataFrame({'auroc_mean_pctile': pct.mean(), 'median_pctile': pct.median()}).round(3).to_string())
    print(f'  ({int(a_pc[have[0]].isna().sum())} variants without Atlas scores)' if have else '')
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
                    'direction_readout', 'direction_grade', 'direction_flag',
                    'disease', 'confidence']].rename(columns={'variant_id': 'variant_key'}),
                left_on=['variant_key', 'gene_name'], right_on=['variant_key', 'target_gene'])
lost = set(pc.rsid) - set(tg.rsid)
if lost:
    lost_tab = pc[pc.rsid.isin(lost)][['rsid', 'target_gene']]
    print(f'\nWARNING: target gene not among the scored genes for {len(lost)} variant(s): '
          f'{lost_tab.to_dict("records")} - the gene is outside the window or under another '
          f'symbol, so these are excluded from S2/S3 rather than counted as failures')

# test cell: the published brain cell, or for non_brain rows the brain cell where the
# target gene moves most (cell-neutral choice: max over outputs of |score|)
best_cell = (tg[tg.cell.isin(BRAIN)].groupby(['variant_key', 'cell']).max_abs.max()
               .groupby(level='variant_key').idxmax().map(lambda t: t[1]))
tg['test_cell'] = tg.expected_condition.where(tg.expected_condition.notna(), tg.variant_key.map(best_cell))
tg_exp = tg[tg.cell == tg.test_cell].copy()

# accessibility sign at the variant itself, per cell: the scATAC track with the largest |score|
atac = raw[(raw.output_type == 'SC_ATAC') & raw.variant_key.isin(pc.variant_id)].copy()
atac['a'] = atac.raw_score.abs()
atac_sign = (atac.sort_values('a', ascending=False).drop_duplicates(['variant_key', 'cell'])
                 .set_index(['variant_key', 'cell']).raw_score)
tg_exp['atac_signed'] = [atac_sign.get((v, c), np.nan) for v, c in zip(tg_exp.variant_key, tg_exp.cell)]
# the sign is tested on the readout the paper measured
tg_exp['tested_signed'] = np.where(tg_exp.direction_readout == 'element_activity',
                                   tg_exp.atac_signed, tg_exp.signed)
valid = tg_exp.expected_sign.notna() & tg_exp.tested_signed.notna()
tg_exp['sign_ok'] = np.where(valid, np.sign(tg_exp.tested_signed) == tg_exp.expected_sign, np.nan)

# Distance baseline: if the target gene also happens to be the closest gene, a top model
# rank is no evidence that the model learned anything beyond proximity. Rank the same
# gene set by TSS distance so the two rankings can be compared variant by variant.
tss = load_tss(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather')
pos = pc.set_index('variant_id')[['chrom', 'pos']]
dist_rank = {}
for vid, g in gene.groupby('variant_key'):
    if vid not in pos.index:
        continue
    c, p0 = pos.loc[vid, 'chrom'], pos.loc[vid, 'pos']
    t = tss[tss.chrom == c].groupby('tss_gene').tss.apply(lambda s: np.min(np.abs(s - p0)))
    names = g.gene_name.unique()
    d = pd.Series({n: t.get(n, np.inf) for n in names})
    r = d.rank(method='min')
    dist_rank.update({(vid, n): (r[n], d[n]) for n in names})
tg_exp['dist_rank'] = [dist_rank.get((v, g), (np.nan, np.nan))[0]
                       for v, g in zip(tg_exp.variant_key, tg_exp.gene_name)]
tg_exp['tss_distance'] = [dist_rank.get((v, g), (np.nan, np.nan))[1]
                          for v, g in zip(tg_exp.variant_key, tg_exp.gene_name)]

def _fmt_binom(label, ok_series):
    ok_series = ok_series.dropna()
    n = len(ok_series)
    if not n:
        return
    n_ok = int(ok_series.sum())
    p_str = f', p={binomtest(n_ok, n, 0.5, alternative="greater").pvalue:.3g}' if n >= 5 else ''
    print(f'  {label}: {n_ok}/{n} ({n_ok / n:.2f}) match{p_str}')


print('\n' + '=' * 110)
print('S2. Target gene: rank among genes in the window, and sign of the alt-vs-ref effect')
print('=' * 110)
for out, g in tg_exp.groupby('output_type'):
    g = g.sort_values('gene_pctile', ascending=False)
    print(f'\n{out} in the test cell (n={len(g)}):')
    print(g[['rsid', 'disease', 'target_gene', 'cell', 'signed', 'atac_signed', 'direction_readout',
             'direction_grade', 'direction_flag', 'expected_sign', 'sign_ok', 'rank', 'n_genes',
             'gene_pctile', 'dist_rank', 'tss_distance']]
          .round(4).to_string(index=False))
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

    # Stratified direction evaluation by evidence grade (A+B endogenous vs C heterologous reporter)
    ab = g[g.direction_grade.isin(['A', 'B']) & g.sign_ok.notna()]
    ab_expr = ab[ab.direction_readout == 'gene_expression']
    ab_clean = ab_expr[ab_expr.direction_flag == 'clean']
    ab_atac_ok = pd.Series(np.sign(ab.atac_signed) == ab.expected_sign, index=ab.index)[ab.atac_signed.notna()]
    gc = g[(g.direction_grade == 'C') & g.sign_ok.notna()]
    gc_clean = gc[gc.direction_flag == 'clean']

    print('  --- Direction concordance (stratified by evidence grade) ---')
    _fmt_binom(f'Primary Grade A+B (matched readout: {out}/scATAC)', ab.sign_ok)
    _fmt_binom(f'Primary Grade A+B (gene_expression on {out})', ab_expr.sign_ok)
    _fmt_binom(f'Primary Grade A+B clean (excl. isoform/bulk disputed, on {out})', ab_clean.sign_ok)
    _fmt_binom('Primary Grade A+B local chromatin sign (tested on scATAC)', ab_atac_ok)
    _fmt_binom('Secondary Grade C (heterologous reporter, tested on scATAC)', gc.sign_ok)
    _fmt_binom('Secondary Grade C clean (excl. |log2FC|<0.25, tested on scATAC)', gc_clean.sign_ok)
    for readout, k in g.dropna(subset=['sign_ok']).groupby('direction_readout'):
        _fmt_binom(f'Combined A+B+C ({readout}, tested on {"scATAC" if readout == "element_activity" else out})',
                   k.sign_ok)

    # liver control for Grade A+B expression rows: check paired McNemar sign and paired Wilcoxon amplitude
    liv = tg[(tg.cell == 'hepatocyte') & (tg.output_type == out)
             & (tg.direction_readout == 'gene_expression') & tg.direction_grade.isin(['A', 'B'])].copy()
    liv = liv.dropna(subset=['expected_sign'])
    if len(liv):
        pair = ab_expr[['variant_key', 'signed', 'sign_ok']].merge(
            liv[['variant_key', 'signed', 'expected_sign']].rename(columns={'signed': 'liv_signed'}),
            on='variant_key',
        )
        pair['liv_ok'] = np.sign(pair.liv_signed) == pair.expected_sign
        ok = int(pair.liv_ok.sum())
        b_only = int((pair.sign_ok.astype(bool) & ~pair.liv_ok.astype(bool)).sum())
        l_only = int((~pair.sign_ok.astype(bool) & pair.liv_ok.astype(bool)).sum())
        mc_p = binomtest(b_only, b_only + l_only, 0.5, alternative='greater').pvalue if (b_only + l_only) else 1.0
        w_amp = wilcoxon(pair.signed.abs() - pair.liv_signed.abs(), alternative='greater').pvalue if len(pair) >= 5 else np.nan
        med_brain = pair.signed.abs().median()
        med_liv = pair.liv_signed.abs().median()
        print(f'  (liver control, Grade A+B expression rows: {ok}/{len(pair)} raw sign match, '
              f'paired McNemar p={mc_p:.3g} [brain_only={b_only}, liv_only={l_only}]; '
              f'median |signed| test_cell={med_brain:.4f} vs hepatocyte={med_liv:.4f}, '
              f'paired Wilcoxon p={w_amp:.3g})')

# ---------- S3: does the published cell type rank first? ------------------------------
print('\n' + '=' * 110)
print('S3. Cell specificity: rank of the expected cell among the five brain conditions')
print('=' * 110)
rng = np.random.default_rng(0)
want = pc.set_index('variant_id').expected_condition.dropna()

for out in ['SC_ATAC', 'SC_ATAC_OBS'] + EXPR + ['SC_GENE_EXPRESSION_OBS']:
    obs_only = out.endswith('_OBS')
    base_out = out[:-4] if obs_only else out
    pc_sub = pc_raw[pc_raw.imputation_mode == 'observed'] if obs_only else pc_raw
    bg_sub = bg[bg.imputation_mode == 'observed'] if obs_only else bg
    # positive controls: the published target gene for expression, the variant itself for ATAC
    if base_out == 'SC_ATAC':
        v = (pc_sub[pc_sub.output_type == base_out].assign(a=lambda x: x.raw_score.abs())
             .groupby(['variant_key', 'cell']).a.max().unstack('cell'))
    elif obs_only:
        pc_tg_obs = (pc_sub[pc_sub.output_type == base_out].assign(a=lambda x: x.raw_score.abs())
                     .groupby(['variant_key', 'cell', 'gene_name']).a.max().reset_index()
                     .merge(pc[['variant_id', 'target_gene']].rename(columns={'variant_id': 'variant_key'}),
                            left_on=['variant_key', 'gene_name'], right_on=['variant_key', 'target_gene']))
        v = pc_tg_obs.pivot_table(index='variant_key', columns='cell', values='a')
    else:
        v = (tg[tg.output_type == base_out].assign(a=lambda x: x.max_abs)
             .pivot_table(index='variant_key', columns='cell', values='a'))
    v = v.reindex(columns=BRAIN).dropna()
    v = v[v.index.isin(want.index)]
    if v.empty:
        print(f'\n{out}: no scored target genes with a brain cell'); continue
    exp_cell = want.reindex(v.index)
    ranks = v.rank(axis=1, ascending=False)
    obs_rank = np.array([ranks.loc[i, c] for i, c in exp_cell.items()])
    top = float(np.mean(obs_rank == 1))

    # background: one designated gene per variant, chosen cell-neutrally (largest mean
    # |score| across the brain conditions), then the same ranking across cells
    if base_out == 'SC_ATAC':
        bv = (bg_sub[bg_sub.output_type == base_out].assign(a=lambda x: x.raw_score.abs())
              .groupby(['variant_key', 'cell']).a.max().unstack('cell'))
    else:
        bgg = (bg_sub[bg_sub.output_type == base_out].assign(a=lambda x: x.raw_score.abs())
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
    # per expected cell: how often it ranks first here vs how often that cell is first in the background
    by_cell = pd.DataFrame({'expected': exp_cell.to_numpy(), 'top1': obs_rank == 1}).groupby('expected').top1.agg(['size', 'mean'])
    by_cell['background_top1'] = [(bgr[:, cols[c]] == 1).mean() for c in by_cell.index]
    print('  by expected cell (n, fraction ranked first, background rate for that cell):')
    print(by_cell.round(2).rename(columns={'size': 'n', 'mean': 'top1'}).to_string())
    show = pd.DataFrame({'rsid': meta.rsid.reindex(v.index), 'disease': meta.disease.reindex(v.index),
                         'expected': exp_cell, 'rank': obs_rank,
                         'top_cell': v.idxmax(axis=1)}).sort_values('rank')
    print(show.to_string(index=False))

# ---------- S3b: is "right cell first" just "gene expressed in that cell"? -----------
# An expression score is the predicted change of gene X in cell C, so a gene that is
# mostly expressed in microglia will move most in microglia for *any* nearby variant.
# Matched null: background variants in the same window that have the same target gene
# scored. If they rank the expected cell first as often as the positive controls do, the
# cell call is a property of the gene, not of the variant.
print('\n' + '=' * 110)
print('S3b. Same-gene control: expected cell ranked first for the SAME target gene under background variants')
print('=' * 110)
rng = np.random.default_rng(1)
for out in EXPR:
    v = (tg[tg.output_type == out].pivot_table(index='variant_key', columns='cell', values='max_abs')
           .reindex(columns=BRAIN).dropna())
    v = v[v.index.isin(want.index)]
    if v.empty:
        continue
    rows = []
    for vid in v.index:
        gname, c = meta.loc[vid, 'target_gene'], want[vid]
        b = bg[(bg.output_type == out) & (bg.gene_name == gname) & bg.cell.isin(BRAIN)]
        if b.empty:
            rows.append(dict(variant_id=vid, rsid=meta.loc[vid, 'rsid'], gene=gname, expected=c,
                             top1=bool(v.loc[vid].idxmax() == c), n_bg=0, bg_top1=np.nan)); continue
        bm = (b.assign(a=b.raw_score.abs()).groupby(['variant_key', 'cell']).a.max().unstack('cell')
                .reindex(columns=BRAIN).dropna())
        rows.append(dict(variant_id=vid, rsid=meta.loc[vid, 'rsid'], gene=gname, expected=c,
                         top1=bool(v.loc[vid].idxmax() == c), n_bg=len(bm),
                         bg_top1=float((bm.idxmax(axis=1) == c).mean())))
    r = pd.DataFrame(rows)
    have = r.dropna(subset=['bg_top1'])
    obs = int(have.top1.sum())
    sim = (rng.random((N_PERM, len(have))) < have.bg_top1.to_numpy()).sum(axis=1)
    print(f'\n{out}: {len(have)} positive controls with a same-gene background (median {int(have.n_bg.median())} variants each)')
    print(f'  expected cell first: {obs}/{len(have)} = {obs / len(have):.2f}; same-gene background rate '
          f'{have.bg_top1.mean():.2f} (expected {sim.mean():.1f} hits, p={(1 + (sim >= obs).sum()) / (1 + N_PERM):.3g})')
    print(r.round(2).to_string(index=False))

(ROOT / 'results').mkdir(exist_ok=True)
s1.round(4).to_csv(ROOT / 'results' / f'poscon_effect_size{args.tag}.csv', index=False)
s1_bm.round(4).to_csv(ROOT / 'results' / f'poscon_effect_size_brainmax{args.tag}.csv', index=False)
tg_exp.round(4).to_csv(ROOT / 'results' / f'poscon_target_gene{args.tag}.csv', index=False)
print(f'\nwrote results/poscon_effect_size{args.tag}.csv, results/poscon_effect_size_brainmax{args.tag}.csv, '
      f'results/poscon_target_gene{args.tag}.csv')
