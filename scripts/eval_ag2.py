"""Compare AG2 (brain cell-type conditions) with AG1/Atlas on the pilot credible sets.

Safe to run while the queue is still filling: each score is evaluated only on
credible sets where every variant has that score, and the AG1 scores are
evaluated on exactly the same sets so the comparison stays paired.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.annotate import load_tss, nearest_tss
from agbd.ag2 import CONDITIONS, condition_features, load_cache, variant_features
from agbd.client import ROOT
from agbd.evaluate import evaluate_score, top1_family

AG1_SCORES = ['tss_proximity', 'avi_quantile', 'dnase_maxq_all', 'dnase_maxq_brain', 'rna_seq_maxq_all']
N_PERM = 500

ap = argparse.ArgumentParser()
ap.add_argument('--sets', default=str(ROOT / 'data' / 'ag2_pilot_variants.csv'),
                help='variant table with disease, study_locus_id, variant_id, chrom, pos, ref, alt, pip')
ap.add_argument('--atlas', default=str(ROOT / 'data' / 'results' / 'atlas_features.csv'),
                help='AG1/Atlas features keyed by atlas_variant (chrN:pos:ref>alt)')
ap.add_argument('--min-pip-max', type=float, default=0, help='keep only sets whose max PIP >= this')
ap.add_argument('--tag', default='', help='suffix for results files')
args = ap.parse_args()

pilot = pd.read_csv(args.sets)
if args.min_pip_max:
    pilot = pilot[pilot.groupby('study_locus_id').pip.transform('max') >= args.min_pip_max]
pilot['atlas_variant'] = pilot.chrom + ':' + pilot.pos.astype(str) + ':' + pilot.ref + '>' + pilot.alt
atlas = pd.read_csv(args.atlas).set_index('atlas_variant')
pilot = pilot.join(atlas, on='atlas_variant')
pilot = nearest_tss(pilot.drop(columns=['tss_distance', 'tss_gene'], errors='ignore'),
                    load_tss(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather'))
pilot['tss_proximity'] = -np.log10(pilot.tss_distance + 1)
ag1 = pilot.drop_duplicates('variant_id').set_index('variant_id')[AG1_SCORES]
pilot = pilot.drop(columns=AG1_SCORES)
raw = load_cache(ROOT / 'data' / 'cache' / 'ag2')
raw = raw[raw.variant_key.isin(pilot.variant_id)]  # cache also holds other variant sets
cond = condition_features(raw)
feat = variant_features(cond)
df = pilot.join(ag1, on='variant_id').join(feat, on='variant_id')

# --- coverage -------------------------------------------------------------
n_jobs = len(pilot) * len(CONDITIONS)
done = cond.index.size
print(f'AG2 coverage: {done}/{n_jobs} variant x condition jobs ({done / n_jobs:.0%})')
cov = cond.reset_index().groupby('cell').variant_key.nunique().reindex(list(CONDITIONS.values()), fill_value=0)
print('variants scored per condition:', cov.to_dict())

# --- paired top-1 on complete credible sets ----------------------------------
# drop *_obs features that are all-NaN (that output has no observed track in that condition)
ag2_scores = [c for c in feat.columns if c.startswith('ag2_') and df[c].notna().any()]
rows = []
for s in ag2_scores:
    complete = df.groupby('study_locus_id')[s].transform(lambda x: x.notna().all())
    d = df[complete]
    if d.study_locus_id.nunique() < 3:
        continue
    for dz, g in d.groupby('disease'):
        if g.study_locus_id.nunique() < 3:
            continue
        r = evaluate_score(g, s, n_perm=N_PERM)
        # AG1 on the identical sets
        best_ag1 = max((evaluate_score(g, a, n_perm=N_PERM) for a in AG1_SCORES), key=lambda m: m['top1'])
        rows.append(dict(disease=dz, ag2_score=s, n_sets=r['n_sets'], top1_random=r['top1_random'],
                         ag2_top1=r['top1'], ag2_p=r['top1_p'],
                         best_ag1=best_ag1['score'], ag1_top1=best_ag1['top1'], ag1_p=best_ag1['top1_p']))
res = pd.DataFrame(rows)
pd.set_option('display.width', 220)
if res.empty:
    print('\nNo score yet has >=3 complete credible sets; paired top-1 comparison skipped.')
else:
    print('\nPaired top-1 (same credible sets):')
    print(res.round(3).sort_values(['disease', 'ag2_top1'], ascending=[True, False]).to_string(index=False))
    (ROOT / 'results').mkdir(exist_ok=True)
    res.round(4).to_csv(ROOT / 'results' / f'ag2_vs_ag1_top1{args.tag}.csv', index=False)

# --- multiple-testing check: best AG2 score vs a max-over-scores null ---------
# Only meaningful once every AG2 score is present on the same sets (i.e. the queue is done).
full = df.groupby('study_locus_id')[ag2_scores].transform(lambda x: x.notna().all()).all(axis=1)
if full.sum() and df[full].groupby('disease').study_locus_id.nunique().min() >= 3:
    print('\nFamily-wise top-1 (shared permutations; p_family = chance the best of all scores does this well):')
    fam = []
    for dz, g in df[full].groupby('disease'):
        a2 = top1_family(g, ag2_scores, n_perm=N_PERM).assign(disease=dz, family=f'AG2 ({len(ag2_scores)} scores)')
        a1 = top1_family(g, AG1_SCORES, n_perm=N_PERM).assign(disease=dz, family=f'AG1 ({len(AG1_SCORES)} scores)')
        fam += [a2.nlargest(5, 'top1'), a1.nlargest(2, 'top1')]
    fam = pd.concat(fam, ignore_index=True)
    print(fam[['disease', 'family', 'score', 'n_sets', 'top1_random', 'top1', 'p', 'p_family']]
          .round(3).to_string(index=False))
    fam.round(4).to_csv(ROOT / 'results' / f'ag2_top1_familywise{args.tag}.csv', index=False)

# --- interim descriptive checks (work with partial data) ---------------------
print('\nAG1 vs AG2 agreement (Spearman over scored variants):')
for a, b in [('dnase_maxq_brain', 'ag2_scatac_microglia'), ('dnase_maxq_brain', 'ag2_scatac_glut_neuron'),
             ('rna_seq_maxq_all', 'ag2_scexpr_microglia'), ('rna_seq_maxq_all', 'ag2_rna_microglia')]:
    x = df[[a, b]].dropna() if b in df else pd.DataFrame()
    if len(x) >= 8:
        print(f'  {a} vs {b}: rho={spearmanr(x[a], x[b]).statistic:.2f} (n={len(x)})')

print('\nMedian AG2 |score| by PIP group and cell (scATAC / sc expression):')
c = cond.reset_index().merge(pilot[['variant_id', 'pip']], left_on='variant_key', right_on='variant_id')
c['pip_group'] = pd.cut(c.pip, [-1, 0.1, 0.5, 1.01], labels=['<0.1', '0.1-0.5', '>=0.5'])
print(c.groupby(['cell', 'pip_group'], observed=True)[['scatac', 'scexpr']].median()
      .unstack('pip_group').round(4).to_string())
