"""Allelic skew from the Bond 2024 THP-1 macrophage MPRA (GEO GSE273887, hg19).

For each AD-associated variant the library carries one oligo per allele. The
aggregated count table gives log(RNA/DNA) per oligo and replicate (9 resting
"con" replicates, 6 LPS+IFN "treat" replicates). Allelic skew per replicate is
log(RNA/DNA)[alt] - log(RNA/DNA)[ref]; we test the mean skew across replicates
with a one-sample t-test and control FDR (BH) per condition.

Output: data/results/bond2024_skew.csv in hg38 coordinates (pyliftover), with
variant_id in the Open Targets style N_pos_ref_alt so it joins our credible sets.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pyliftover import LiftOver
from scipy.stats import ttest_1samp, false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT

RAW = ROOT / 'data' / 'raw' / 'bond2024' / 'GSE273887_AD_MPRA_aggregated_counts.txt.gz'
MIN_DNA = 20  # mean DNA count per oligo across replicates; below this the ratio is noise

df = pd.read_csv(RAW, sep='\t')
m = df.variant.str.extract(r'^(chr[0-9XY]+)_(\d+)_ad:([ACGT]):([ACGT])_([ACGT])$')
m.columns = ['chrom', 'pos19', 'ref', 'alt', 'oligo_allele']
df = pd.concat([m, df.drop(columns=['SNP', 'allele'], errors='ignore')], axis=1).dropna(subset=['chrom'])
df['pos19'] = df.pos19.astype(int)
df['which'] = np.where(df.oligo_allele == df.ref, 'ref', np.where(df.oligo_allele == df.alt, 'alt', None))
df = df[df.which.notna()]
print(f'{df.variant.nunique()} allele oligos, {df.groupby(["chrom", "pos19", "ref", "alt"]).ngroups} variants')

cond_cols = {c: sorted(x for x in df.columns if re.fullmatch(rf'logrnadna{c}\d+', x)) for c in ['con', 'treat']}
dna_cols = {c: sorted(x for x in df.columns if re.fullmatch(rf'dna{c}\d+', x)) for c in ['con', 'treat']}

key = ['chrom', 'pos19', 'ref', 'alt']
wide = df.set_index(key + ['which'])
rows = []
for k, g in wide.groupby(level=key):
    if set(g.index.get_level_values('which')) != {'ref', 'alt'}:
        continue
    ref, alt = g.xs('ref', level='which').iloc[0], g.xs('alt', level='which').iloc[0]
    r = dict(zip(key, k))
    for c, cols in cond_cols.items():
        ok = min(ref[dna_cols[c]].mean(), alt[dna_cols[c]].mean()) >= MIN_DNA
        d = (alt[cols].to_numpy(float) - ref[cols].to_numpy(float))
        d = d[np.isfinite(d)]
        r[f'skew_{c}'] = d.mean() if ok and len(d) >= 3 else np.nan
        r[f'p_{c}'] = ttest_1samp(d, 0).pvalue if ok and len(d) >= 3 else np.nan
        r[f'activity_{c}'] = np.nanmean(np.r_[ref[cols].to_numpy(float), alt[cols].to_numpy(float)])
    rows.append(r)
sk = pd.DataFrame(rows)
for c in ['con', 'treat']:
    ok = sk[f'p_{c}'].notna()
    sk.loc[ok, f'fdr_{c}'] = false_discovery_control(sk.loc[ok, f'p_{c}'])
sk['emvar_con'] = sk.fdr_con < 0.05
sk['emvar_treat'] = sk.fdr_treat < 0.05
sk['emvar'] = sk.emvar_con | sk.emvar_treat

lo = LiftOver(str(ROOT / 'data' / 'raw' / 'liftover' / 'hg19ToHg38.over.chain.gz'))
def lift(r):
    out = lo.convert_coordinate(r.chrom, r.pos19 - 1)
    return out[0][1] + 1 if out and out[0][0] == r.chrom else np.nan
sk['pos'] = sk.apply(lift, axis=1)
sk = sk.dropna(subset=['pos'])
sk['pos'] = sk.pos.astype(int)

# The oligo names give the two alleles, not necessarily hg38 ref/alt (and the reference base
# can change between builds). Check the hg38 reference base via Ensembl REST (batched, cached)
# and swap alleles (negating the skew) when the second allele is the reference one.
import json
import time
import urllib.error
import urllib.request
ref_cache = ROOT / 'data' / 'raw' / 'bond2024' / 'hg38_ref_bases.csv'
have = pd.read_csv(ref_cache, index_col=0).base.to_dict() if ref_cache.exists() else {}
need = [(c, p) for c, p in zip(sk.chrom, sk.pos) if f'{c}:{p}' not in have]
for i in range(0, len(need), 50):
    regions = [f'{c[3:]}:{p}..{p}:1' for c, p in need[i:i + 50]]
    req = urllib.request.Request('https://rest.ensembl.org/sequence/region/human',
                                 json.dumps({'regions': regions}).encode(),
                                 {'Content-Type': 'application/json', 'Accept': 'application/json'})
    try:
        for (c, p), r in zip(need[i:i + 50], json.load(urllib.request.urlopen(req, timeout=120))):
            have[f'{c}:{p}'] = r['seq'].upper()
    except urllib.error.HTTPError:  # batch rejected: fall back to one region per request
        for (c, p), reg in zip(need[i:i + 50], regions):
            try:
                r = urllib.request.Request(f'https://rest.ensembl.org/sequence/region/human/{reg}',
                                           headers={'Accept': 'application/json'})
                have[f'{c}:{p}'] = json.load(urllib.request.urlopen(r, timeout=60))['seq'].upper()
            except urllib.error.HTTPError as e:
                print('  skip', reg, e.code)
                have[f'{c}:{p}'] = 'N'
    pd.Series(have, name='base').to_csv(ref_cache)
    time.sleep(0.2)
sk['hg38_ref'] = [have[f'{c}:{p}'] for c, p in zip(sk.chrom, sk.pos)]
swap = sk.hg38_ref == sk.alt
bad = ~swap & (sk.hg38_ref != sk.ref)
print(f'allele check vs hg38: {(~swap & ~bad).sum()} as given, {swap.sum()} swapped, {bad.sum()} dropped (neither allele is ref)')
sk.loc[swap, ['ref', 'alt']] = sk.loc[swap, ['alt', 'ref']].to_numpy()
for c in ['skew_con', 'skew_treat']:
    sk.loc[swap, c] = -sk.loc[swap, c]
sk = sk[~bad]
sk['variant_id'] = sk.chrom.str.replace('chr', '') + '_' + sk.pos.astype(str) + '_' + sk.ref + '_' + sk.alt

print(f'tested (DNA >= {MIN_DNA}, lifted to hg38): {sk.p_con.notna().sum()} resting, {sk.p_treat.notna().sum()} LPS+IFN')
print(f'emVars FDR<0.05: resting {sk.emvar_con.sum()}, LPS+IFN {sk.emvar_treat.sum()}, either {sk.emvar.sum()} '
      f'(paper: 47)')
for name in ['credible_sets.csv', 'ag2_stage2_sets.csv']:
    cs = pd.read_csv(ROOT / 'data' / name)
    ov = sk[sk.variant_id.isin(cs.variant_id)]
    print(f'overlap with {name}: {len(ov)} variants, {ov.emvar.sum()} emVars')
out = ROOT / 'data' / 'results' / 'bond2024_skew.csv'
sk.to_csv(out, index=False)
print('wrote', out, sk.shape)
