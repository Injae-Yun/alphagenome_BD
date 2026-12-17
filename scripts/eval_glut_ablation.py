"""Controlled 4-arm ablation of the `glut_neuron` cell-specificity failure in AlphaGenome 2.

Why did `UBERON:0009834_CL:0000679` ("DLPFC glutamatergic neuron") perform at random chance
(~20-27% top-1) in both Tier 1 (validated regulatory variants) and Tier 3 (SingleBrain adult
human DLPFC excitatory-neuron `Ext` cis-eQTLs), while microglia, oligodendrocyte, and astrocyte
all reached 43-73%?

Track provenance inspection revealed an ontology-level atlas split inside `UBERON:0009834` (DLPFC):
  - Broad parent terms `CL:0000679` (glutamatergic neuron) and `CL:0000127` (astrocyte) use
    observed tracks from DEVELOPING fetal-pediatric cortex (Zhu et al. 2023, 10.1126/sciadv.adg3754).
  - Adult SEA-AD DLPFC (Gabitto et al. 2024, 10.1038/s41593-024-01774-5, dataset 6f7fd0f1) instead
    stored its astrocytes under `CL:0002605` (astrocyte of the cerebral cortex) and its excitatory
    neurons under layer-specific subtype terms (`CL:4030059` L2/3 IT, `CL:4030064` L5 IT, etc.),
    alongside `CL:0000129` (microglia) and `CL:0000128` (oligodendrocyte).

This script runs a controlled 4-arm ablation on the 60 `cell_dominant_eqtl` variants (15 per cell
on ubiquitously expressed protein-coding genes), 12 Tier 1 neuron controls, and 40 matched
background variants (for an unbiased permutation null in every arm):
  Arm 0: Original 4-DLPFC panel (mixed adult SEA-AD glia + developing cortex glut/astro), raw |score|
  Arm 1: Original 4-DLPFC panel, per-cell empirical quantile-calibrated against background
  Arm 2: Homogeneous adult SEA-AD 4-DLPFC panel (`CL:0000129` MG, `CL:0000128` OD,
         `CL:0002605` cortical Ast, `CL:4030059` L2/3 IT glutamatergic neuron)
  Arm 3: Homogeneous adult SEA-AD 4-DLPFC panel with laminar excitatory pooling `max(L2/3 IT, L5 IT)`
         (with the exact same 2-subtype max applied to the background permutation null!)
"""
import concurrent.futures
import logging
import random
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.ag2 import CONDITIONS, load_cache
from agbd.client import ROOT, create_model
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

SEAAD_SUBTYPES = {
    'UBERON:0009834_CL:0002605': 'seaad_astrocyte',
    'UBERON:0009834_CL:4030059': 'seaad_L23_IT',
    'UBERON:0009834_CL:4030064': 'seaad_L5_IT',
}
SCORER_KEYS = ('SC_GENE_EXPRESSION', 'RNA_SEQ')
AB_CACHE = ROOT / 'data' / 'cache' / 'ag2_ablation'
AB_CACHE.mkdir(parents=True, exist_ok=True)
N_PERM = 2000

logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
log = logging.getLogger()

assoc = pd.read_csv(ROOT / 'data' / 'tier3_eqtl_associations.csv')
cd = assoc[assoc.panel == 'cell_dominant_eqtl'].copy()
pc = pd.read_csv(ROOT / 'data' / 'positive_controls.csv')
pc_neur = pc[pc.expected_condition == 'glut_neuron'].copy()

# Load base cache to pick 40 fully-scored background variants deterministically
raw_base = load_cache(ROOT / 'data' / 'cache' / 'ag2', extra_cols=('gene_id',))
raw_base['cell'] = raw_base.condition.map(CONDITIONS)
raw_base['ensg'] = raw_base['gene_id'].astype(str).str.split('.').str[0]
full_vids = set(raw_base.groupby('variant_key').cell.nunique().loc[lambda s: s >= 6].index)
bg_pool = sorted(full_vids - set(assoc.variant_id) - set(pc.variant_id))
rng_bg = np.random.default_rng(42)
bg_pick = list(rng_bg.choice(bg_pool, size=min(40, len(bg_pool)), replace=False))

# Build variant coordinate lookup for cd + pc_neur + bg_pick
coord_sources = [
    cd[['variant_id', 'chrom', 'pos', 'ref', 'alt']],
    pc_neur[['variant_id', 'chrom', 'pos', 'ref', 'alt']],
    pd.read_csv(ROOT / 'data' / 'credible_sets_ext.csv')[['variant_id', 'chrom', 'pos', 'ref', 'alt']],
    pd.read_csv(ROOT / 'data' / 'mpra_ag2_variants.csv')[['variant_id', 'chrom', 'pos', 'ref', 'alt']],
    pd.read_csv(ROOT / 'data' / 'mpra_lee_ag2_variants.csv')[['variant_id', 'chrom', 'pos', 'ref', 'alt']],
]
coords = pd.concat(coord_sources, ignore_index=True).drop_duplicates('variant_id').set_index('variant_id')
target_vids = sorted(set(cd.variant_id) | set(pc_neur.variant_id) | set(bg_pick))
target_df = coords.loc[[v for v in target_vids if v in coords.index]].reset_index()


def ab_path(vid, cond):
    return AB_CACHE / f"{vid}__{cond.replace(':', '-')}.parquet"


jobs = [(r, c) for r in target_df.itertuples() for c in SEAAD_SUBTYPES if not ab_path(r.variant_id, c).exists()]
log.info(f'Ablation scoring: {len(jobs)} jobs pending across {len(target_df)} variants x {len(SEAAD_SUBTYPES)} SEA-AD conditions')

if jobs:
    model = create_model()
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in SCORER_KEYS]
    lock = threading.Lock()
    state = {'done': 0, 'errors': 0}

    def score_one(item):
        r, cond = item
        if ab_path(r.variant_id, cond).exists():
            return
        variant = genome.Variant(chromosome=r.chrom, position=int(r.pos),
                                 reference_bases=r.ref, alternate_bases=r.alt)
        interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
        for attempt in range(4):
            try:
                sc = model.score_variant(interval=interval, variant=variant,
                                         variant_scorers=scorers, condition=cond)
                df = variant_scorers.tidy_scores([sc])
                df['variant_key'], df['condition'] = r.variant_id, cond
                tmp = ab_path(r.variant_id, cond).with_suffix(f'.{threading.get_ident()}.tmp')
                df.astype({c: str for c in df.columns if df[c].dtype == object}).to_parquet(tmp)
                tmp.replace(ab_path(r.variant_id, cond))
                with lock:
                    state['done'] += 1
                    d_now = state['done']
                if d_now <= 6 or d_now % 25 == 0 or d_now == len(jobs):
                    log.info(f'[{d_now}/{len(jobs)}] {r.variant_id} / {SEAAD_SUBTYPES[cond]} ok')
                break
            except Exception as e:  # noqa: BLE001
                wait = 15 * (2 ** attempt)
                log.warning(f'{r.variant_id}/{cond} err ({type(e).__name__}: {str(e)[:120]}); retry in {wait}s')
                time.sleep(wait)
        time.sleep(random.uniform(1.2, 2.5))

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        list(ex.map(score_one, jobs))

# Load ablation cache and combine with base cache for target_vids
ab_files = sorted(AB_CACHE.glob('*.parquet'))
cols = ['variant_key', 'condition', 'output_type', 'gene_id', 'gene_name', 'track_name', 'imputation_mode', 'raw_score']
raw_ab = pd.concat([pd.read_parquet(f, columns=cols) for f in ab_files], ignore_index=True)
raw_ab['cell'] = raw_ab.condition.map(SEAAD_SUBTYPES)
raw_ab['ensg'] = raw_ab['gene_id'].astype(str).str.split('.').str[0]

sub_base = raw_base[raw_base.variant_key.isin(target_vids) & raw_base.output_type.isin(SCORER_KEYS)].copy()
comb = pd.concat([
    sub_base[['variant_key', 'cell', 'output_type', 'ensg', 'gene_name', 'imputation_mode', 'raw_score']],
    raw_ab[['variant_key', 'cell', 'output_type', 'ensg', 'gene_name', 'imputation_mode', 'raw_score']],
], ignore_index=True)

DLPFC4 = ['microglia', 'astrocyte', 'glut_neuron', 'oligodendrocyte']

print('\n' + '=' * 110)
print('4-ARM CONTROLLED ABLATION: WHY DOES `glut_neuron` UNDERPERFORM ON CELL-TYPE ATTRIBUTION?')
print('=' * 110)

ablation_rows = []
for out_t in ['SC_GENE_EXPRESSION', 'SC_GENE_EXPRESSION_OBS', 'RNA_SEQ']:
    obs_only = out_t.endswith('_OBS')
    base_out = out_t[:-4] if obs_only else out_t
    df_o = comb[comb.output_type == base_out].copy()
    if obs_only:
        df_o = df_o[df_o.imputation_mode == 'observed']
    if df_o.empty:
        continue

    piv = df_o.assign(a=df_o.raw_score.abs()).groupby(['variant_key', 'ensg', 'cell']).a.max().unstack('cell')
    piv_signed = df_o.groupby(['variant_key', 'ensg', 'cell']).raw_score.mean().unstack('cell')
    piv['seaad_L23_L5_max'] = piv[['seaad_L23_IT', 'seaad_L5_IT']].max(axis=1, skipna=False)
    # Also test keeping fetal astrocyte vs replacing both with SEA-AD:
    arms = [
        ('Arm 0: Default DLPFC4 (fetal glut/astro + SEA-AD MG/OD, raw)',
         {'microglia': 'microglia', 'astrocyte': 'astrocyte',
          'glut_neuron': 'glut_neuron', 'oligodendrocyte': 'oligodendrocyte'}, False),
        ('Arm 1: Default DLPFC4 (empirical bg-quantile calibrated)',
         {'microglia': 'microglia', 'astrocyte': 'astrocyte',
          'glut_neuron': 'glut_neuron', 'oligodendrocyte': 'oligodendrocyte'}, True),
        ('Arm 2: Homogeneous SEA-AD DLPFC4 (L2/3 IT + cortical Ast + MG + OD, raw)',
         {'microglia': 'microglia', 'astrocyte': 'seaad_astrocyte',
          'glut_neuron': 'seaad_L23_IT', 'oligodendrocyte': 'oligodendrocyte'}, False),
        ('Arm 2b: Homogeneous SEA-AD DLPFC4 (L5 IT + cortical Ast + MG + OD, raw)',
         {'microglia': 'microglia', 'astrocyte': 'seaad_astrocyte',
          'glut_neuron': 'seaad_L5_IT', 'oligodendrocyte': 'oligodendrocyte'}, False),
        ('Arm 3: Homogeneous SEA-AD DLPFC4 (max[L2/3 IT, L5 IT], raw, matched null)',
         {'microglia': 'microglia', 'astrocyte': 'seaad_astrocyte',
          'glut_neuron': 'seaad_L23_L5_max', 'oligodendrocyte': 'oligodendrocyte'}, False),
        ('Arm 3b: Homogeneous SEA-AD DLPFC4 (max[L2/3 IT, L5 IT], bg-quantile calibrated)',
         {'microglia': 'microglia', 'astrocyte': 'seaad_astrocyte',
          'glut_neuron': 'seaad_L23_L5_max', 'oligodendrocyte': 'oligodendrocyte'}, True),
    ]

    print(f'\n--- Output: {out_t} ---')
    for arm_name, col_map, do_qcal in arms:
        cols_needed = list(col_map.values())
        if not set(cols_needed) <= set(piv.columns):
            continue
        sub_p = piv[cols_needed].dropna().copy()
        sub_p.columns = list(col_map.keys())

        # Background table for calibration & permutation null (1 designated gene per bg variant)
        bg_p = sub_p.loc[sub_p.index.get_level_values('variant_key').isin(bg_pick)]
        if bg_p.empty:
            continue
        if do_qcal:
            ref_arrs = {c: bg_p[c].to_numpy() for c in DLPFC4}
            cal_p = pd.DataFrame({c: [(ref_arrs[c] < v).mean() for v in sub_p[c].to_numpy()]
                                  for c in DLPFC4}, index=sub_p.index)
        else:
            cal_p = sub_p

        bg_cal = cal_p.loc[cal_p.index.get_level_values('variant_key').isin(bg_pick)]
        pick_bg = bg_cal.mean(axis=1).groupby(level='variant_key').idxmax()
        bv = bg_cal.loc[pick_bg.to_numpy()].reset_index(level='ensg', drop=True)
        bgr = bv.rank(axis=1, ascending=False).to_numpy()

        # Evaluate on the 60 cell_dominant_eqtl rows
        exp_list, rank_list = [], []
        for r in cd.itertuples():
            if (r.variant_id, r.ensg) not in cal_p.index:
                continue
            vec = cal_p.loc[(r.variant_id, r.ensg)].reindex(DLPFC4)
            rk = vec.rank(ascending=False)[r.expected_condition]
            exp_list.append(r.expected_condition)
            rank_list.append(rk)
        obs_rank = np.asarray(rank_list)
        top1 = float(np.mean(obs_rank == 1))
        rng = np.random.default_rng(0)
        cidx = {c: i for i, c in enumerate(DLPFC4)}
        comp = np.array([cidx[c] for c in exp_list])
        null_top = np.array([(bgr[rng.integers(0, len(bgr), len(comp)), rng.permutation(comp)] == 1).mean()
                             for _ in range(N_PERM)])
        perm_p = float((1 + (null_top >= top1).sum()) / (1 + N_PERM))

        per_cell = {}
        bg_cell = {}
        for c in DLPFC4:
            m = [rk == 1 for ec, rk in zip(exp_list, obs_rank) if ec == c]
            per_cell[c] = (int(sum(m)), len(m), float(np.mean(m)) if m else np.nan)
            bg_cell[c] = float((bgr[:, cidx[c]] == 1).mean())

        ext_hits, ext_n, ext_rate = per_cell['glut_neuron']
        ext_p_unif = binomtest(ext_hits, ext_n, 0.25, alternative='greater').pvalue if ext_n else np.nan
        bg_hits = int(round(bg_cell['glut_neuron'] * len(bgr)))
        ext_p_bg = fisher_exact([[ext_hits, ext_n - ext_hits], [bg_hits, len(bgr) - bg_hits]],
                                alternative='greater').pvalue if ext_n else np.nan
        print(f'  {arm_name}')
        print(f'    Overall 4-DLPFC top-1 = {top1:.3f} vs null {null_top.mean():.3f} (perm p={perm_p:.3g}) | '
              + ' | '.join(f'{c}: {per_cell[c][0]}/{per_cell[c][1]} ({per_cell[c][2]:.2f}, bg {bg_cell[c]:.2f})'
                           for c in DLPFC4)
              + f'  [glut p_unif={ext_p_unif:.3g}, p_vs_bg={ext_p_bg:.3g}]')
        for c in DLPFC4 + ['ALL']:
            if c == 'ALL':
                ablation_rows.append(dict(output=out_t, arm=arm_name, cell='ALL', n=len(obs_rank),
                                          top1=top1, null_top1=float(null_top.mean()), perm_p=perm_p))
            else:
                ablation_rows.append(dict(output=out_t, arm=arm_name, cell=c, n=per_cell[c][1],
                                          top1=per_cell[c][2], null_top1=bg_cell[c], perm_p=np.nan))

    # Also check direction (sign) on the 15 Ext eQTLs across fetal glut_neuron vs SEA-AD L2/3 IT & L5 IT!
    ext_cd = cd[cd.expected_condition == 'glut_neuron']
    print(f'  [Direction check on 15 adult Ext eQTLs ({out_t})]:')
    for cname in ['glut_neuron', 'seaad_L23_IT', 'seaad_L5_IT', 'astrocyte', 'seaad_astrocyte']:
        if cname not in piv_signed.columns:
            continue
        oks, mags = [], []
        for r in ext_cd.itertuples():
            if (r.variant_id, r.ensg) in piv_signed.index:
                val = piv_signed.loc[(r.variant_id, r.ensg), cname]
                if pd.notna(val) and val != 0:
                    oks.append(int(np.sign(val) == r.expected_sign))
                    mags.append(abs(float(val)))
        if oks:
            bp = binomtest(sum(oks), len(oks), 0.5, alternative='greater').pvalue
            print(f'    {cname:18s}: sign {sum(oks):2d}/{len(oks):<2d} ({np.mean(oks):.3f}, binom p={bp:.3g}), '
                  f'median |LFC|={np.median(mags):.5f}')

# Also check genomic architecture differences across the 4 cell types in cell_dominant_eqtl & adpd_gwas_eqtl!
print('\n' + '=' * 110)
print('GENOMIC ARCHITECTURE DIAGNOSTIC ACROSS THE 4 CELL TYPES (TSS distance, |beta|, Z-score)')
print('=' * 110)
for pname, g in assoc.groupby('panel'):
    print(f'\nPanel: {pname}')
    tab = g.groupby('expected_condition').agg(
        n=('ensg', 'count'),
        med_tss_kb=('tss_distance', lambda s: np.median(s) / 1000.0),
        frac_distal_gt25kb=('tss_distance', lambda s: np.mean(s > 25_000)),
        med_abs_beta=('beta_alt', lambda s: np.median(np.abs(s))),
        med_random_z=('Random_Z', 'median'),
    )
    print(tab.round(3).to_string())

(ROOT / 'results').mkdir(exist_ok=True)
pd.DataFrame(ablation_rows).round(4).to_csv(ROOT / 'results' / 'glut_neuron_ablation.csv', index=False)
print('\nwrote results/glut_neuron_ablation.csv')
