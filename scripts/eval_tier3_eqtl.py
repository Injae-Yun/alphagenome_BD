"""Tier 3: Adult human brain cell-type cis-eQTL benchmark (SingleBrain meta-analysis, n=983).

Evaluates AlphaGenome 2 (5 brain cell conditions + hepatocyte negative control) and AG1/Atlas
across two pre-specified adult DLPFC noncoding SNV eQTL panels (`scripts/build_tier3_eqtl.py`):
  1. `cell_dominant_eqtl` (n=60: 15 per cell x 4 DLPFC cell types — microglia, glut_neuron,
     astrocyte, oligodendrocyte) on ubiquitously expressed protein-coding genes (`qval < 1e-6`,
     100% cross-cohort sign concordance, Random_Z >= 2x other cells, >50 kb from any other
     cell's significant top SNP). Directly tests whether adult brain eQTL labels rescue
     `glut_neuron` and establish `astrocyte`/`oligodendrocyte` cell specificity and direction.
  2. `adpd_gwas_eqtl` (113 variant-gene-cell rows across 90 AD/PD 14-GWAS SuSiE-inf credible-set
     noncoding SNVs overlapping SingleBrain top cis-eQTLs at `qval < 0.05`), stratified by
     GWAS fine-mapping PIP (`PIP >= 0.5`, `0.1 <= PIP < 0.5`, `PIP < 0.1`) to separate causal
     variants from LD-tagged lead SNPs.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.ag2 import BRAIN, CONDITIONS, load_cache
from agbd.annotate import load_tss
from agbd.client import ROOT

EXPR = ['SC_GENE_EXPRESSION', 'RNA_SEQ']
AG1_COLS = ['avi_quantile', 'rna_seq_maxq_all', 'cage_maxq_all',
            'dnase_maxq_all', 'dnase_maxq_brain', 'atac_maxq_all']
N_PERM = 2000

assoc = pd.read_csv(ROOT / 'data' / 'tier3_eqtl_associations.csv')
raw = load_cache(ROOT / 'data' / 'cache' / 'ag2', extra_cols=('gene_id',))
raw['cell'] = raw.condition.map(CONDITIONS)
raw['ensg'] = raw['gene_id'].astype(str).str.split('.').str[0]

full_counts = raw.groupby('variant_key').cell.nunique()
full_vids = set(full_counts[full_counts >= len(BRAIN) + 1].index)

scored_assoc = assoc[assoc.variant_id.isin(full_vids)].copy()
missing_vids = sorted(set(assoc.variant_id) - full_vids)
print(f'Tier 3 associations: {len(scored_assoc)}/{len(assoc)} fully scored across 6 conditions '
      f'({scored_assoc.variant_id.nunique()}/{assoc.variant_id.nunique()} unique variants; '
      f'{len(missing_vids)} pending)')
if scored_assoc.empty:
    sys.exit('no fully scored Tier 3 variants yet')

# Background: fully scored cached AD/PD variants not in Tier 3 and not in Tier 1 positive controls
pc_vids = set()
pc_path = ROOT / 'data' / 'positive_controls.csv'
if pc_path.exists():
    pc_vids = set(pd.read_csv(pc_path).variant_id)
bg_ids = full_vids - set(assoc.variant_id) - pc_vids
bg = raw[raw.variant_key.isin(bg_ids)].copy()
t3_raw = raw[raw.variant_key.isin(scored_assoc.variant_id)].copy()
print(f'Background (non-Tier3, non-poscon cached AD/PD variants with 6 conditions): {len(bg_ids)} variants')
print('Scored rows by panel x expected_condition:')
print(scored_assoc.groupby(['panel', 'expected_condition']).size().unstack(fill_value=0).to_string())

pd.set_option('display.width', 240)
pd.set_option('display.max_rows', 200)


def pctile_of(values, ref):
    ref = np.asarray(ref)
    return np.array([(ref < v).mean() for v in values])


def fmt_binom(label, ok_series, extra=''):
    s = pd.Series(ok_series).dropna()
    n = len(s)
    if not n:
        return None
    k = int(s.sum())
    p = binomtest(k, n, 0.5, alternative='greater').pvalue
    print(f'  {label:64s}: {k:3d}/{n:<3d} ({k / n:.3f})  p={p:.3g}{extra}')
    return dict(stratum=label, n_match=k, n=n, accuracy=k / n, binom_p=p)


# ======================================================================================
# S1. Effect size percentile against cached AD/PD background (AG2 vs AG1/Atlas)
# ======================================================================================
print('\n' + '=' * 110)
print('S1. Effect size: percentile of max |score| within the non-eQTL AD/PD background')
print('=' * 110)
bg_max = bg.assign(a=bg.raw_score.abs()).groupby(['variant_key', 'cell', 'output_type']).a.max()
t3_max = t3_raw.assign(a=t3_raw.raw_score.abs()).groupby(['variant_key', 'cell', 'output_type']).a.max()

s1_rows = []
for panel_name, sub_a in scored_assoc.groupby('panel'):
    # deduplicate per (variant_id, expected_condition) for variant-level effect size
    vc = sub_a[['variant_id', 'expected_condition', 'pip']].drop_duplicates(['variant_id', 'expected_condition'])
    print(f'\nPanel: {panel_name} (n={len(vc)} variant-cell pairs, {vc.variant_id.nunique()} unique variants)')
    for out in ['SC_ATAC'] + EXPR:
        pcts, liv_pcts = [], []
        liv_ref = bg_max.xs(('hepatocyte', out), level=('cell', 'output_type')).to_numpy()
        for r in vc.itertuples():
            key = (r.variant_id, r.expected_condition, out)
            if key in t3_max.index:
                val = t3_max.loc[key]
                ref = bg_max.xs((r.expected_condition, out), level=('cell', 'output_type')).to_numpy()
                pcts.append(float((ref < val).mean()))
            lkey = (r.variant_id, 'hepatocyte', out)
            if lkey in t3_max.index:
                liv_pcts.append(float((liv_ref < t3_max.loc[lkey]).mean()))
        pcts = np.asarray(pcts)
        liv_pcts = np.asarray(liv_pcts)
        if len(pcts) >= 6:
            w = wilcoxon(pcts - 0.5, alternative='greater').pvalue
            liv_auroc = float(np.mean(liv_pcts)) if len(liv_pcts) else np.nan
            print(f'  AG2 {out:20s} in expected cell (n={len(pcts):3d}): '
                  f'AUROC(=mean pctile)={np.mean(pcts):.3f}, median={np.median(pcts):.3f}, '
                  f'>90th={np.mean(pcts > 0.9):.3f}, Wilcoxon p={w:.3g} | hepatocyte AUROC={liv_auroc:.3f}')
            s1_rows.append(dict(panel=panel_name, model='AG2', score=out, n=len(pcts),
                                auroc=float(np.mean(pcts)), hepatocyte_auroc=liv_auroc,
                                median_pctile=np.median(pcts), frac_gt90=np.mean(pcts > 0.9), wilcoxon_p=w))

# AG1 / Atlas comparison on the exact same unique variants per panel
atlas_t3_path = ROOT / 'data' / 'results' / 'atlas_features_tier3.csv'
atlas_bg_paths = [ROOT / 'data' / 'results' / 'atlas_features.csv',
                  ROOT / 'data' / 'results' / 'atlas_features_stage2.csv']
if atlas_t3_path.exists() and any(p.exists() for p in atlas_bg_paths):
    a_t3 = pd.read_csv(atlas_t3_path, index_col=0)
    a_bg = pd.concat([pd.read_csv(p, index_col=0) for p in atlas_bg_paths if p.exists()])
    a_bg = a_bg[~a_bg.index.duplicated()]
    all_t3_akeys = set(assoc.chrom + ':' + assoc.pos.astype(str) + ':' + assoc.ref + '>' + assoc.alt)
    a_bg = a_bg[~a_bg.index.isin(all_t3_akeys)]
    print(f'\nS1b. AG1/Atlas on the same variants (background: {len(a_bg)} non-Tier3 credible-set variants)')
    for panel_name, sub_a in scored_assoc.groupby('panel'):
        uv = sub_a.drop_duplicates('variant_id').copy()
        uv['akey'] = uv.chrom + ':' + uv.pos.astype(str) + ':' + uv.ref + '>' + uv.alt
        uv = uv.join(a_t3, on='akey')
        print(f'  Panel: {panel_name} (n={len(uv)} unique variants)')
        for col in AG1_COLS:
            if col not in uv.columns:
                continue
            vals = uv[col].dropna().to_numpy()
            ref = a_bg[col].dropna().to_numpy()
            if len(vals) >= 6:
                pcts = pctile_of(vals, ref)
                w = wilcoxon(pcts - 0.5, alternative='greater').pvalue
                print(f'    AG1 {col:20s} (n={len(pcts):3d}): '
                      f'AUROC(=mean pctile)={np.mean(pcts):.3f}, median={np.median(pcts):.3f}, '
                      f'>90th={np.mean(pcts > 0.9):.3f}, Wilcoxon p={w:.3g}')
                s1_rows.append(dict(panel=panel_name, model='AG1', score=col, n=len(pcts),
                                    auroc=float(np.mean(pcts)), hepatocyte_auroc=np.nan,
                                    median_pctile=np.median(pcts), frac_gt90=np.mean(pcts > 0.9), wilcoxon_p=w))

# ======================================================================================
# S2. Target gene rank (vs TSS distance) & Alt-vs-Ref effect direction (sign concordance)
# ======================================================================================
print('\n' + '=' * 110)
print('S2. Target gene rank & Alt-vs-Ref effect direction (SingleBrain eQTL beta sign)')
print('=' * 110)

expr = t3_raw[t3_raw.output_type.isin(EXPR)].copy()
gene = (expr.assign(a=expr.raw_score.abs())
            .groupby(['variant_key', 'cell', 'output_type', 'ensg', 'gene_name'])
            .agg(signed=('raw_score', 'mean'), max_abs=('a', 'max')).reset_index())
gene['rank'] = gene.groupby(['variant_key', 'cell', 'output_type']).max_abs.rank(ascending=False)
gene['n_genes'] = gene.groupby(['variant_key', 'cell', 'output_type']).max_abs.transform('size')
gene['gene_pctile'] = 1 - (gene['rank'] - 0.5) / gene.n_genes

# Also observed-only SC_GENE_EXPRESSION signed score
expr_obs = t3_raw[(t3_raw.output_type == 'SC_GENE_EXPRESSION') & (t3_raw.imputation_mode == 'observed')].copy()
gene_obs = (expr_obs.groupby(['variant_key', 'cell', 'ensg']).raw_score.mean().rename('scexpr_obs_signed'))

# Local scATAC sign at the variant per cell
atac = t3_raw[t3_raw.output_type == 'SC_ATAC'].copy()
atac['a'] = atac.raw_score.abs()
atac_sign = (atac.sort_values('a', ascending=False)
                 .drop_duplicates(['variant_key', 'cell'])
                 .set_index(['variant_key', 'cell']).raw_score)

# Distance rank within the exact scored gene window (keyed by ensg)
gtf_tss = pd.read_feather(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather')
g_only = gtf_tss[gtf_tss['Feature'] == 'gene'].copy()
g_only['ensg'] = g_only['gene_id'].astype(str).str.split('.').str[0]
g_only['tss_pt'] = np.where(g_only['Strand'] == '+', g_only['Start'], g_only['End'])
ensg_tss = g_only.drop_duplicates('ensg').set_index('ensg')['tss_pt'].to_dict()
v_pos = scored_assoc.drop_duplicates('variant_id').set_index('variant_id')['pos'].to_dict()

dist_rank_map = {}
for (vid, out_t), g_win in gene[gene.cell == 'microglia'].groupby(['variant_key', 'output_type']):
    p0 = v_pos.get(vid)
    if p0 is None:
        continue
    ensgs = g_win.ensg.unique()
    d_ser = pd.Series({e: abs(ensg_tss[e] - p0) if e in ensg_tss else np.inf for e in ensgs})
    r_ser = d_ser.rank(method='min')
    for e in ensgs:
        dist_rank_map[(vid, out_t, e)] = r_ser[e]

# Merge target gene scores in the expected brain cell AND in hepatocyte
tg = scored_assoc.merge(
    gene.rename(columns={'variant_key': 'variant_id', 'gene_name': 'ag2_gene_name'}),
    left_on=['variant_id', 'expected_condition', 'ensg'],
    right_on=['variant_id', 'cell', 'ensg'],
    how='inner',
)
tg_liv = scored_assoc[['variant_id', 'ensg', 'expected_condition', 'panel']].drop_duplicates().merge(
    gene[gene.cell == 'hepatocyte'][['variant_key', 'output_type', 'ensg', 'signed']]
        .rename(columns={'variant_key': 'variant_id', 'signed': 'hepatocyte_signed'}),
    on=['variant_id', 'ensg'],
    how='left',
)
tg = tg.merge(tg_liv[['variant_id', 'ensg', 'expected_condition', 'output_type', 'hepatocyte_signed']],
              on=['variant_id', 'ensg', 'expected_condition', 'output_type'], how='left')
tg['atac_signed'] = [atac_sign.get((v, c), np.nan) for v, c in zip(tg.variant_id, tg.expected_condition)]
tg['scexpr_obs_signed'] = [gene_obs.get((v, c, e), np.nan)
                           for v, c, e in zip(tg.variant_id, tg.expected_condition, tg.ensg)]
tg['dist_rank'] = [dist_rank_map.get((v, o, e), np.nan) for v, o, e in zip(tg.variant_id, tg.output_type, tg.ensg)]
tg['sign_ok'] = np.where(tg.signed != 0, np.sign(tg.signed) == tg.expected_sign, False)
tg['atac_sign_ok'] = np.where(tg.atac_signed.notna() & (tg.atac_signed != 0),
                              np.sign(tg.atac_signed) == tg.expected_sign, np.nan)
tg['liv_sign_ok'] = np.where(tg.hepatocyte_signed.notna() & (tg.hepatocyte_signed != 0),
                             np.sign(tg.hepatocyte_signed) == tg.expected_sign, np.nan)

unmatched = set(zip(scored_assoc.variant_id, scored_assoc.ensg)) - set(zip(tg.variant_id, tg.ensg))
if unmatched:
    print(f'Note: {len(unmatched)} (variant, ensg) pairs outside AG2 1Mb scored gene mask (excluded from S2/S3 expr)')

s2_summary = []
for out in EXPR:
    sub = tg[tg.output_type == out].copy()
    print(f'\n--- Output: {out} (total matched associations n={len(sub)}) ---')
    for panel_name, g in sub.groupby('panel'):
        print(f'\n  [{panel_name}] (n={len(g)}):')
        if len(g) >= 5:
            w = wilcoxon(g.gene_pctile - 0.5, alternative='greater').pvalue
            better = int((g['rank'] < g.dist_rank).sum())
            worse = int((g['rank'] > g.dist_rank).sum())
            nearest = int((g.dist_rank == 1).sum())
            print(f'    Gene rank median pctile={g.gene_pctile.median():.3f} (Wilcoxon p={w:.3g}); '
                  f'vs TSS distance: better {better}/{len(g)}, worse {worse}, nearest=target in {nearest}/{len(g)}')
        rho = spearmanr(g.signed, g.beta_alt, nan_policy='omit')
        med_b = g.signed.abs().median()
        med_l = g.hepatocyte_signed.abs().median()
        ratio = med_b / med_l if med_l and med_l > 0 else np.nan
        # Paired McNemar (brain vs hepatocyte sign on the exact same rows) & paired Wilcoxon (|LFC|)
        gp = g.dropna(subset=['sign_ok', 'liv_sign_ok'])
        b_ok = gp.sign_ok.astype(bool).to_numpy()
        l_ok = gp.liv_sign_ok.astype(bool).to_numpy()
        b_only, l_only = int((b_ok & ~l_ok).sum()), int((~b_ok & l_ok).sum())
        mc_all = binomtest(b_only, b_only + l_only, 0.5, alternative='greater').pvalue if (b_only + l_only) else 1.0
        w_amp = wilcoxon(gp.signed.abs() - gp.hepatocyte_signed.abs(), alternative='greater').pvalue if len(gp) >= 6 else np.nan

        r0 = fmt_binom(f'{panel_name}: ALL expression sign', g.sign_ok,
                       f'  | Spearman r={rho.statistic:.3f} (p={rho.pvalue:.3g})')
        if r0:
            s2_summary.append(dict(output=out, panel=panel_name, **r0, spearman_r=rho.statistic,
                                   med_abs_brain=med_b, med_abs_liver=med_l,
                                   paired_mcnemar_vs_liver_p=mc_all, paired_wilcoxon_amp_p=w_amp))
        fmt_binom(f'{panel_name}: local chromatin (SC_ATAC) sign', g.atac_sign_ok)
        fmt_binom(f'{panel_name}: hepatocyte control raw sign', g.liv_sign_ok,
                  f'  | paired McNemar p={mc_all:.3g} [brain_only={b_only}, liv_only={l_only}]; '
                  f'median |signed| brain={med_b:.4f} vs liver={med_l:.4f} ({ratio:.2f}x, Wilcoxon p={w_amp:.3g})')

        # Per cell type breakdown
        for c, gc in g.groupby('expected_condition'):
            rc = fmt_binom(f'  cell={c}', gc.sign_ok)
            if rc:
                s2_summary.append(dict(output=out, panel=panel_name, **rc))

        # TSS distance & predicted effect magnitude breakdown (with direct Fisher & paired McNemar tests)
        g_prox = g[g.tss_distance <= 25_000]
        g_dist = g[g.tss_distance > 25_000]
        f_prox_dist = np.nan
        if len(g_prox) and len(g_dist):
            kp, kd = int(g_prox.sign_ok.sum()), int(g_dist.sign_ok.sum())
            f_prox_dist = fisher_exact([[kp, len(g_prox) - kp], [kd, len(g_dist) - kd]], alternative='greater').pvalue
        gpp = g_prox.dropna(subset=['sign_ok', 'liv_sign_ok'])
        mc_prox = np.nan
        if len(gpp):
            bp_o = int((gpp.sign_ok.astype(bool) & ~gpp.liv_sign_ok.astype(bool)).sum())
            lp_o = int((~gpp.sign_ok.astype(bool) & gpp.liv_sign_ok.astype(bool)).sum())
            mc_prox = binomtest(bp_o, bp_o + lp_o, 0.5, alternative='greater').pvalue if (bp_o + lp_o) else 1.0
        r_prox = fmt_binom(f'  proximal (TSS <= 25 kb)', g_prox.sign_ok,
                           f'  | vs distal Fisher p={f_prox_dist:.3g}; vs liver McNemar p={mc_prox:.3g}')
        r_dist = fmt_binom(f'  distal   (TSS >  25 kb)', g_dist.sign_ok)
        hi_pred = g[g.signed.abs() >= g.signed.abs().median()]
        lo_pred = g[g.signed.abs() < g.signed.abs().median()]
        r_hi = fmt_binom(f'  top-50% |predicted LFC| (>= {g.signed.abs().median():.4f})', hi_pred.sign_ok)
        r_lo = fmt_binom(f'  bottom-50% |predicted LFC|', lo_pred.sign_ok)
        for rx in (r_prox, r_dist, r_hi, r_lo):
            if rx:
                s2_summary.append(dict(output=out, panel=panel_name, **rx))

        # GWAS PIP stratification & locus-deduplicated (1-per-study_locus_id) check for adpd_gwas_eqtl
        if panel_name == 'adpd_gwas_eqtl':
            g_dedup = g.sort_values(['pip', 'Random_Z'], ascending=[False, False]).drop_duplicates('study_locus_id')
            g_dist_dedup = (g[g.min_dist_other4_top_bp > 25_000]
                            .sort_values(['pip', 'Random_Z'], ascending=[False, False])
                            .drop_duplicates('study_locus_id'))
            for label, sub_g in [
                ('  Locus-deduplicated ALL (1 per study_locus_id)', g_dedup.sign_ok),
                ('  Locus-deduplicated local chromatin (SC_ATAC)', g_dedup.atac_sign_ok),
                ('  Locus-deduplicated distinct-locus (>25 kb)', g_dist_dedup.sign_ok),
                ('  GWAS fine-mapped PIP >= 0.50 (causal-enriched)', g[g.pip >= 0.50].sign_ok),
                ('  GWAS fine-mapped PIP >= 0.10', g[g.pip >= 0.10].sign_ok),
                ('  GWAS fine-mapped PIP <  0.10 (LD-tagged)', g[g.pip < 0.10].sign_ok),
                ('  Distinct locus (>25 kb, all rows)', g[g.min_dist_other4_top_bp > 25_000].sign_ok),
            ]:
                rp = fmt_binom(label, sub_g)
                if rp:
                    s2_summary.append(dict(output=out, panel=panel_name, **rp))

# ======================================================================================
# S3. Adult Brain Cell-Type Specificity (rank among the 5 brain conditions)
# ======================================================================================
print('\n' + '=' * 110)
print('S3. Cell specificity: rank of the SingleBrain cell type among the 5 AG2 brain conditions')
print('=' * 110)

# Build per-(variant, ensg, cell) max |score| tables across the 5 brain conditions
expr_all5 = t3_raw[t3_raw.cell.isin(BRAIN) & t3_raw.output_type.isin(EXPR)].copy()
g5_all = (expr_all5.assign(a=expr_all5.raw_score.abs())
                   .groupby(['variant_key', 'ensg', 'output_type', 'cell']).a.max().unstack('cell'))
g5_obs = (expr_all5[expr_all5.imputation_mode == 'observed']
                   .assign(a=lambda x: x.raw_score.abs())
                   .groupby(['variant_key', 'ensg', 'output_type', 'cell']).a.max().unstack('cell'))
a5_all = (t3_raw[t3_raw.cell.isin(BRAIN) & (t3_raw.output_type == 'SC_ATAC')]
                .assign(a=lambda x: x.raw_score.abs())
                .groupby(['variant_key', 'cell']).a.max().unstack('cell'))
a5_obs = (t3_raw[t3_raw.cell.isin(BRAIN) & (t3_raw.output_type == 'SC_ATAC') & (t3_raw.imputation_mode == 'observed')]
                .assign(a=lambda x: x.raw_score.abs())
                .groupby(['variant_key', 'cell']).a.max().unstack('cell'))

# Background 5-cell rankings for permutation null
bg5 = bg[bg.cell.isin(BRAIN)].copy()
bg_ranks = {}
for out_label, base_out, obs_only in [
    ('SC_ATAC', 'SC_ATAC', False),
    ('SC_ATAC_OBS', 'SC_ATAC', True),
    ('SC_GENE_EXPRESSION', 'SC_GENE_EXPRESSION', False),
    ('SC_GENE_EXPRESSION_OBS', 'SC_GENE_EXPRESSION', True),
    ('RNA_SEQ', 'RNA_SEQ', False),
]:
    bsub = bg5[bg5.imputation_mode == 'observed'] if obs_only else bg5
    if base_out == 'SC_ATAC':
        bv = bsub[bsub.output_type == base_out].assign(a=lambda x: x.raw_score.abs()).groupby(['variant_key', 'cell']).a.max().unstack('cell')
    else:
        bgg = bsub[bsub.output_type == base_out].assign(a=lambda x: x.raw_score.abs()).groupby(['variant_key', 'ensg', 'cell']).a.max().unstack('cell')
        bgg = bgg.reindex(columns=BRAIN).dropna()
        pick = bgg.mean(axis=1).groupby(level='variant_key').idxmax()
        bv = bgg.loc[pick.to_numpy()].reset_index(level='ensg', drop=True)
    bv = bv.reindex(columns=BRAIN).dropna()
    bg_ranks[out_label] = bv.rank(axis=1, ascending=False).to_numpy()

s3_sets = [
    ('cell_dominant_eqtl (balanced 4-cell panel, ubiq protein-coding)',
     scored_assoc[scored_assoc.panel == 'cell_dominant_eqtl']),
    ('adpd_gwas_eqtl: distinct-locus (>25 kb from other cells top SNP)',
     scored_assoc[(scored_assoc.panel == 'adpd_gwas_eqtl') & (scored_assoc.min_dist_other4_top_bp > 25_000)]),
    ('adpd_gwas_eqtl: distinct-locus & PIP >= 0.10',
     scored_assoc[(scored_assoc.panel == 'adpd_gwas_eqtl') & (scored_assoc.min_dist_other4_top_bp > 25_000) & (scored_assoc.pip >= 0.10)]),
    ('adpd_gwas_eqtl: shared/proximal locus (<=25 kb, negative specificity contrast)',
     scored_assoc[(scored_assoc.panel == 'adpd_gwas_eqtl') & (scored_assoc.min_dist_other4_top_bp <= 25_000)]),
]

s3_summary = []
cols_idx = {c: i for i, c in enumerate(BRAIN)}

for set_label, sub_a in s3_sets:
    if sub_a.empty:
        continue
    print(f'\n>>> S3 Cohort: {set_label} (rows={len(sub_a)})')
    rng = np.random.default_rng(0)
    for out_label, base_out, obs_only in [
        ('SC_ATAC', 'SC_ATAC', False),
        ('SC_ATAC_OBS', 'SC_ATAC', True),
        ('SC_GENE_EXPRESSION', 'SC_GENE_EXPRESSION', False),
        ('SC_GENE_EXPRESSION_OBS', 'SC_GENE_EXPRESSION', True),
        ('RNA_SEQ', 'RNA_SEQ', False),
    ]:
        mat_rows = []
        exp_cells = []
        meta_rows = []
        for r in sub_a.itertuples():
            if base_out == 'SC_ATAC':
                tbl = a5_obs if obs_only else a5_all
                if r.variant_id not in tbl.index:
                    continue
                vec = tbl.loc[r.variant_id].reindex(BRAIN)
            else:
                tbl = g5_obs if obs_only else g5_all
                key = (r.variant_id, r.ensg, base_out)
                if key not in tbl.index:
                    continue
                vec = tbl.loc[key].reindex(BRAIN)
            if vec.isna().any():
                continue
            mat_rows.append(vec.to_numpy(float))
            exp_cells.append(r.expected_condition)
            meta_rows.append(r)
        if len(mat_rows) < 4:
            continue
        vdf = pd.DataFrame(mat_rows, columns=BRAIN)
        ranks = vdf.rank(axis=1, ascending=False)
        obs_rank = np.array([ranks.iloc[i][c] for i, c in enumerate(exp_cells)])
        top = float(np.mean(obs_rank == 1))

        bgr = bg_ranks[out_label]
        comp = np.array([cols_idx[c] for c in exp_cells])
        null_top = np.array([(bgr[rng.integers(0, len(bgr), len(comp)), rng.permutation(comp)] == 1).mean()
                             for _ in range(N_PERM)])
        perm_p = float((1 + (null_top >= top).sum()) / (1 + N_PERM))
        print(f'  {out_label:24s}: n={len(vdf):3d}, top-1={top:.3f} vs null={null_top.mean():.3f} '
              f'(perm p={perm_p:.3g}), mean rank={obs_rank.mean():.2f}/5')
        s3_summary.append(dict(cohort=set_label, output=out_label, cell='ALL', n=len(vdf),
                               top1=top, null_top1=float(null_top.mean()), perm_p=perm_p,
                               mean_rank=float(obs_rank.mean())))

        by_cell = (pd.DataFrame({'expected': exp_cells, 'top1': obs_rank == 1})
                     .groupby('expected').top1.agg(['size', 'mean']))
        by_cell['bg_top1'] = [(bgr[:, cols_idx[c]] == 1).mean() for c in by_cell.index]
        for c_name, cr in by_cell.iterrows():
            print(f'      {c_name:16s}: {int(round(cr["size"] * cr["mean"])):2d}/{int(cr["size"]):<2d} '
                  f'({cr["mean"]:.3f}) vs bg {cr["bg_top1"]:.3f}')
            s3_summary.append(dict(cohort=set_label, output=out_label, cell=c_name,
                                   n=int(cr['size']), top1=float(cr['mean']),
                                   null_top1=float(cr['bg_top1']), perm_p=np.nan, mean_rank=np.nan))

# ======================================================================================
# S3b. Same-gene control: does expected cell win even under non-eQTL neighbor variants?
# ======================================================================================
print('\n' + '=' * 110)
print('S3b. Same-gene control: expected cell ranked first for the SAME target gene under non-eQTL background variants')
print('=' * 110)
all5_cache = (raw[raw.variant_key.isin(full_vids) & raw.cell.isin(BRAIN) & (raw.output_type == 'SC_GENE_EXPRESSION')]
              .assign(a=lambda x: x.raw_score.abs())
              .groupby(['variant_key', 'ensg', 'cell']).a.max().unstack('cell').dropna())
rng_sg = np.random.default_rng(1)
for label_sg, sub_sg in [
    ('cell_dominant_eqtl', scored_assoc[scored_assoc.panel == 'cell_dominant_eqtl']),
    ('adpd_gwas_eqtl (distinct-locus >25 kb)',
     scored_assoc[(scored_assoc.panel == 'adpd_gwas_eqtl') & (scored_assoc.min_dist_other4_top_bp > 25_000)]),
]:
    ded = sub_sg.drop_duplicates(['variant_id', 'ensg'])
    rows_sg = []
    for r in ded.itertuples():
        if (r.variant_id, r.ensg) not in all5_cache.index:
            continue
        obs_top = bool(all5_cache.loc[(r.variant_id, r.ensg)].idxmax() == r.expected_condition)
        others = all5_cache.xs(r.ensg, level='ensg')
        others = others[others.index.isin(bg_ids)]
        if len(others):
            rows_sg.append(dict(gene=r.gene_name, expected=r.expected_condition, obs_top=obs_top,
                                n_bg=len(others), bg_top1=float((others.idxmax(axis=1) == r.expected_condition).mean())))
    sg_df = pd.DataFrame(rows_sg)
    if sg_df.empty:
        print(f'  {label_sg}: 0 genes have non-eQTL neighbor variants in cache')
        continue
    obs_hits = int(sg_df.obs_top.sum())
    sim_hits = (rng_sg.random((N_PERM, len(sg_df))) < sg_df.bg_top1.to_numpy()).sum(axis=1)
    p_sg = float((1 + (sim_hits >= obs_hits).sum()) / (1 + N_PERM))
    print(f'  {label_sg}: {len(sg_df)}/{len(ded)} pairs have non-eQTL neighbor variants (median {int(sg_df.n_bg.median())} each) -> '
          f'expected cell first {obs_hits}/{len(sg_df)} ({obs_hits / len(sg_df):.3f}) vs same-gene bg {sg_df.bg_top1.mean():.3f} (perm p={p_sg:.3g})')

(ROOT / 'results').mkdir(exist_ok=True)
pd.DataFrame(s1_rows).round(4).to_csv(ROOT / 'results' / 'tier3_eqtl_effect_size.csv', index=False)
pd.DataFrame(s2_summary).round(4).to_csv(ROOT / 'results' / 'tier3_eqtl_direction.csv', index=False)
pd.DataFrame(s3_summary).round(4).to_csv(ROOT / 'results' / 'tier3_eqtl_cell_specificity.csv', index=False)
tg.round(5).to_csv(ROOT / 'results' / 'tier3_eqtl_scored_details.csv', index=False)
print('\nwrote results/tier3_eqtl_effect_size.csv, tier3_eqtl_direction.csv, '
      'tier3_eqtl_cell_specificity.csv, tier3_eqtl_scored_details.csv')
