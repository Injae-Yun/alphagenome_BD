"""Build Tier 3 adult human brain cell-type cis-eQTL benchmark tables from SingleBrain
(Jang, Won & Raj, Nature Genetics 2026; Zenodo 14908182, n=983 samples across 4 cohorts:
Fujita, Mathys, Gabitto, Bryois).

Two pre-specified, non-overlapping noncoding SNV panels:
  1. `adpd_gwas_eqtl` (disease-anchored):
     Every noncoding SNV in the 14-GWAS AD/PD SuSiE-inf credible sets (`data/credible_sets_ext.csv`)
     that is also a SingleBrain top cis-eQTL (`qval < 0.05`) in at least one of the four matched
     adult DLPFC cell types (`MG` -> microglia, `Ast` -> astrocyte, `Ext` -> glut_neuron,
     `OD` -> oligodendrocyte). Captures both high-PIP fine-mapped causal eQTLs and low-PIP
     LD-tagged credible-set variants so causal enrichment (PIP stratification) can be tested.

  2. `cell_dominant_eqtl` (balanced 4-cell specificity & sign panel, 15 per cell x 4 = 60):
     Top 15 noncoding SNVs per cell type (`MG`, `Ext`, `Ast`, `OD`) ranked strictly by SingleBrain
     `Random_Z`, restricted to protein-coding genes expressed/tested in ALL FOUR DLPFC cell types
     (ruling out trivial baseline expression bias in S3), requiring:
       - `qval < 1e-6` in the focal cell type,
       - >= 3 independent cohorts tested with 100% beta sign concordance across cohorts,
       - `Random_Z >= 2.0 * max(other 3 DLPFC cells' Random_Z)`,
       - no other DLPFC cell type (`MG`, `Ast`, `Ext`, `OD`) has a significant (`qval < 0.05`)
         top SNP for the same gene within 50 kb,
       - outside all GENCODE v46 CDS intervals and +-2 bp splice sites,
       - 1 variant per gene, excluding variants already in `adpd_gwas_eqtl`.

Outputs:
  - `data/tier3_eqtl_associations.csv`: variant x gene x cell associations with aligned hg38
    ref/alt and `expected_sign` (+1 if hg38 alt increases expression, -1 if it decreases).
  - `data/tier3_ag2_variants.csv`: deduplicated variant scoring table for `run_ag2_queue.py`
    and `atlas_scores.py`.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT
from agbd.refbase import reference_bases

SB_RECORD = '14908182'
CELL_MAP = {
    'MG': 'microglia',
    'Ast': 'astrocyte',
    'Ext': 'glut_neuron',
    'OD': 'oligodendrocyte',
}
ALL_SB_CELLS = ['MG', 'Ast', 'Ext', 'OD', 'IN', 'OPC', 'End']
CELLS_4 = list(CELL_MAP.keys())
CODING_RE = 'missense|stop_gained|stop_lost|frameshift|splice_acceptor|splice_donor|start_lost|synonymous'
N_PER_CELL = 15

sb_dir = ROOT / 'data' / 'raw' / 'singlebrain'
sb_dir.mkdir(parents=True, exist_ok=True)

for c in ALL_SB_CELLS:
    path = sb_dir / f'{c}_eqtl_top_assoc.tsv.gz'
    if not path.exists() or path.stat().st_size < 100_000:
        url = f'https://zenodo.org/api/records/{SB_RECORD}/files/{path.name}/content'
        print(f'downloading {path.name} ...', flush=True)
        subprocess.check_call(['curl.exe', '-sL', '-o', str(path), url])

print('loading GENCODE v46 gene & exon/CDS annotations...', flush=True)
gtf = pd.read_feather(ROOT / 'data' / 'raw' / 'gencode.v46.annotation.gtf.gz.feather')
genes = gtf[gtf['Feature'] == 'gene'].copy()
genes['ensg'] = genes['gene_id'].astype(str).str.split('.').str[0]
gmap = (genes.drop_duplicates('ensg')
             .set_index('ensg')[['gene_name', 'gene_type', 'Chromosome', 'Start', 'End', 'Strand']])
tss_pos = np.where(gmap['Strand'] == '+', gmap['Start'], gmap['End'])
gmap['tss'] = tss_pos

# Build fast per-chromosome interval lookup for CDS + +-2bp exon splice boundaries
cds_df = gtf[gtf['Feature'] == 'CDS'][['Chromosome', 'Start', 'End']].drop_duplicates()
exon_df = gtf[gtf['Feature'] == 'exon'][['Chromosome', 'Start', 'End']].drop_duplicates()
cds_by_chr = {c: (g['Start'].to_numpy(int), g['End'].to_numpy(int)) for c, g in cds_df.groupby('Chromosome')}
sp_by_chr = {c: (g['Start'].to_numpy(int), g['End'].to_numpy(int)) for c, g in exon_df.groupby('Chromosome')}


def is_coding_or_splice(chrom, pos):
    p = int(pos)
    if chrom in cds_by_chr:
        s, e = cds_by_chr[chrom]
        if np.any((s <= p) & (p <= e)):
            return True
    if chrom in sp_by_chr:
        s, e = sp_by_chr[chrom]
        if np.any(((s - 2 <= p) & (p <= s - 1)) | ((e + 1 <= p) & (p <= e + 2))):
            return True
    return False


print('loading SingleBrain top cis-eQTL tables...', flush=True)
sb = {}
for c in ALL_SB_CELLS:
    df = pd.read_csv(sb_dir / f'{c}_eqtl_top_assoc.tsv.gz', sep='\t')
    df['ensg'] = df['feature'].astype(str).str.split('.').str[0]
    df['chrom'] = df['chr'].astype(str)
    df['pos'] = df['pos'].astype(int)
    df['ref_sb'] = df['ref'].astype(str).str.upper()
    df['alt_sb'] = df['alt'].astype(str).str.upper()
    df['allele_sb'] = df['Allele'].astype(str).str.upper()
    df['cell_sb'] = c
    # Only autosomal/chrX SNVs in GENCODE v46
    df = df[(df.ref_sb.str.len() == 1) & (df.alt_sb.str.len() == 1) & df.ensg.isin(gmap.index)].copy()
    df['vid_raw'] = df.chrom.str.replace('chr', '', regex=False) + '_' + df.pos.astype(str) + '_' + df.ref_sb + '_' + df.alt_sb
    df['vid_flip'] = df.chrom.str.replace('chr', '', regex=False) + '_' + df.pos.astype(str) + '_' + df.alt_sb + '_' + df.ref_sb
    # Cohort replication count & sign concordance
    bcols = ['beta_tissue_0', 'beta_tissue_1', 'beta_tissue_2', 'beta_tissue_3']
    bmat = df[bcols].to_numpy(float)
    nz = (bmat != 0) & np.isfinite(bmat)
    df['n_cohorts'] = nz.sum(axis=1)
    fbeta = df['fixed_beta'].to_numpy(float)[:, None]
    df['cohorts_concordant'] = np.all(~nz | (np.sign(bmat) == np.sign(fbeta)), axis=1) & (df['fixed_beta'] != 0)
    sb[c] = df

q_mat = pd.DataFrame({c: sb[c].drop_duplicates('ensg').set_index('ensg')['qval'] for c in ALL_SB_CELLS})
z_mat = pd.DataFrame({c: sb[c].drop_duplicates('ensg').set_index('ensg')['Random_Z'] for c in ALL_SB_CELLS})
p_mat = pd.DataFrame({c: sb[c].drop_duplicates('ensg').set_index('ensg')['pos'] for c in ALL_SB_CELLS})


def add_cell_specificity_metrics(df):
    min_d4, max_other_z4, min_other_q4 = [], [], []
    for r in df.itertuples():
        others = [oc for oc in CELLS_4 if oc != r.cell_sb]
        oq = q_mat.loc[r.ensg, others] if r.ensg in q_mat.index else pd.Series(dtype=float)
        oz = z_mat.loc[r.ensg, others] if r.ensg in z_mat.index else pd.Series(dtype=float)
        op = p_mat.loc[r.ensg, others] if r.ensg in p_mat.index else pd.Series(dtype=float)
        min_other_q4.append(float(oq.min(skipna=True)) if oq.notna().any() else np.nan)
        max_other_z4.append(float(oz.max(skipna=True)) if oz.notna().any() else 0.0)
        dists = [abs(int(op[oc]) - int(r.pos)) for oc in others
                 if pd.notna(oq.get(oc)) and oq[oc] < 0.05 and pd.notna(op.get(oc))]
        min_d4.append(min(dists) if dists else np.inf)
    df = df.copy()
    df['min_other4_qval'] = min_other_q4
    df['max_other4_z'] = max_other_z4
    df['z_ratio_vs_other4'] = df['Random_Z'] / np.maximum(df['max_other4_z'], 1e-6)
    df['min_dist_other4_top_bp'] = min_d4
    return df


# --- 1. Cohort A: AD/PD 14-GWAS credible sets ∩ SingleBrain top eQTL (qval < 0.05) --------
cs = pd.read_csv(ROOT / 'data' / 'credible_sets_ext.csv')
cs_best = (cs.sort_values('pip', ascending=False)
             .drop_duplicates(['variant_id', 'disease'])
             [['variant_id', 'rsid', 'disease', 'study_locus_id', 'pip', 'consequence']])
# If a variant appears in both AD and PD (rare), keep highest-PIP row per variant_id
cs_var = cs_best.sort_values('pip', ascending=False).drop_duplicates('variant_id')
cs_vids = set(cs_var['variant_id'])

sb4_sig = pd.concat([sb[c][sb[c].qval < 0.05] for c in CELLS_4], ignore_index=True)
ov = sb4_sig[sb4_sig.vid_raw.isin(cs_vids) | sb4_sig.vid_flip.isin(cs_vids)].copy()
ov['cs_vid'] = np.where(ov.vid_raw.isin(cs_vids), ov.vid_raw, ov.vid_flip)
ov = ov.merge(cs_var, left_on='cs_vid', right_on='variant_id', suffixes=('_sb', '_cs'))
ov = ov[~ov['consequence'].astype(str).str.contains(CODING_RE, na=False)].copy()
ov = ov[~pd.Series([is_coding_or_splice(c, p) for c, p in zip(ov.chrom, ov.pos)], index=ov.index)].copy()
ov = add_cell_specificity_metrics(ov)
ov['panel'] = 'adpd_gwas_eqtl'
print(f'Cohort A (adpd_gwas_eqtl): {len(ov)} associations across {ov.cs_vid.nunique()} noncoding SNVs')

# --- 2. Cohort B: Balanced cell-dominant top eQTLs on ubiquitously expressed protein-coding genes
used_pos = set(zip(ov.chrom, ov.pos))
used_ensg = set()
ubiq_pc = (set(q_mat[q_mat[CELLS_4].notna().all(axis=1)].index)
           & set(gmap[gmap.gene_type == 'protein_coding'].index))

b_parts = []
for c in CELLS_4:
    cand = sb[c][sb[c].ensg.isin(ubiq_pc) & (sb[c].qval < 1e-6)
                 & (sb[c].n_cohorts >= 3) & sb[c].cohorts_concordant].copy()
    cand = add_cell_specificity_metrics(cand)
    cand = cand[(cand.min_dist_other4_top_bp > 50_000) & (cand.z_ratio_vs_other4 >= 2.0)].copy()
    cand = cand.sort_values('Random_Z', ascending=False)
    picked = []
    for r in cand.itertuples():
        if (r.chrom, r.pos) in used_pos or r.ensg in used_ensg:
            continue
        if is_coding_or_splice(r.chrom, r.pos):
            continue
        picked.append(r.Index)
        used_pos.add((r.chrom, r.pos))
        used_ensg.add(r.ensg)
        if len(picked) >= N_PER_CELL:
            break
    sub = cand.loc[picked].copy()
    sub['rsid'] = sub['variant_id']
    sub['disease'] = 'SingleBrain'
    sub['study_locus_id'] = 'sb_' + sub['cell_sb'] + '_' + sub['ensg']
    sub['pip'] = np.nan
    sub['consequence'] = 'noncoding_snv'
    sub['panel'] = 'cell_dominant_eqtl'
    b_parts.append(sub)
    print(f'Cohort B ({c} -> {CELL_MAP[c]}): picked {len(sub)} variants '
          f'(median Random_Z={sub.Random_Z.median():.1f}, median qval={sub.qval.median():.2e})')

comb = pd.concat([ov] + b_parts, ignore_index=True)

# --- 3. Verify hg38 reference allele via Ensembl REST and compute exact expected_sign -----
ref_cache = ROOT / 'data' / 'raw' / 'singlebrain' / 'hg38_ref_bases.csv'
uniq_loci = comb[['chrom', 'pos']].drop_duplicates().reset_index(drop=True)
bases = reference_bases(uniq_loci.chrom, uniq_loci.pos, ref_cache)
base_map = dict(zip(zip(uniq_loci.chrom, uniq_loci.pos), bases))
comb['hg38_ref'] = [base_map[(c, p)] for c, p in zip(comb.chrom, comb.pos)]

match_ref = comb.hg38_ref == comb.ref_sb
match_alt = comb.hg38_ref == comb.alt_sb
bad_ref = ~match_ref & ~match_alt
if bad_ref.any():
    print(f'WARNING: dropping {int(bad_ref.sum())} rows whose alleles do not match hg38 reference')
    comb = comb[~bad_ref].copy()

comb['ref'] = np.where(comb.hg38_ref == comb.ref_sb, comb.ref_sb, comb.alt_sb)
comb['alt'] = np.where(comb.hg38_ref == comb.ref_sb, comb.alt_sb, comb.ref_sb)
# In SingleBrain, `fixed_beta` is the effect of `allele_sb` (`Allele`).
# Verify `allele_sb` is one of {ref, alt} and set beta_alt = effect of hg38 `alt` vs `ref`:
bad_eff = (comb.allele_sb != comb.ref) & (comb.allele_sb != comb.alt)
if bad_eff.any():
    print(f'WARNING: dropping {int(bad_eff.sum())} rows where effect Allele is neither ref nor alt')
    comb = comb[~bad_eff].copy()

comb['beta_alt'] = np.where(comb.allele_sb == comb.alt, comb.fixed_beta, -comb.fixed_beta)
comb['expected_sign'] = np.sign(comb.beta_alt).astype(int)
comb['expected_condition'] = comb.cell_sb.map(CELL_MAP)
comb['variant_id_ag2'] = (comb.chrom.str.replace('chr', '', regex=False) + '_'
                          + comb.pos.astype(str) + '_' + comb.ref + '_' + comb.alt)
comb = comb.join(gmap[['gene_name', 'gene_type', 'tss']], on='ensg')
comb['tss_distance'] = np.abs(comb.pos - comb.tss).astype(int)
# Number of cells (out of 4) where THIS exact variant is the significant (q<0.05) top SNP for THIS gene
n_same = (comb.groupby(['ensg', 'variant_id_ag2'])['cell_sb'].transform('nunique'))
comb['n_cells_same_top_var'] = n_same
comb['ubiq_expressed_4cells'] = comb.ensg.isin(q_mat[q_mat[CELLS_4].notna().all(axis=1)].index)

assoc_cols = [
    'panel', 'variant_id_ag2', 'rsid', 'chrom', 'pos', 'ref', 'alt',
    'ensg', 'gene_name', 'gene_type', 'tss_distance',
    'cell_sb', 'expected_condition', 'beta_alt', 'expected_sign',
    'fixed_beta', 'fixed_sd', 'fixed_z', 'Random_Z', 'qval',
    'n_cohorts', 'cohorts_concordant',
    'min_other4_qval', 'max_other4_z', 'z_ratio_vs_other4', 'min_dist_other4_top_bp',
    'n_cells_same_top_var', 'ubiq_expressed_4cells',
    'disease', 'study_locus_id', 'pip', 'consequence',
]
assoc = comb[assoc_cols].rename(columns={'variant_id_ag2': 'variant_id'})
assoc_path = ROOT / 'data' / 'tier3_eqtl_associations.csv'
assoc.to_csv(assoc_path, index=False)

# Deduplicated variant table for run_ag2_queue.py and atlas_scores.py
vtab = (assoc.sort_values(['panel', 'Random_Z'], ascending=[True, False])
             .drop_duplicates('variant_id')
             [['variant_id', 'rsid', 'chrom', 'pos', 'ref', 'alt', 'panel', 'disease',
               'expected_condition', 'gene_name', 'study_locus_id', 'pip']]
             .copy())
vtab['pip'] = vtab['pip'].fillna(1.0)
vtab['study_locus_id'] = 'tier3_' + vtab['variant_id']  # 1 variant per group so queue finishes 6 conds together
vtab_path = ROOT / 'data' / 'tier3_ag2_variants.csv'
vtab.to_csv(vtab_path, index=False)

# Check how many are already in AG2 cache
cache = ROOT / 'data' / 'cache' / 'ag2'
parqs = list(cache.glob('*.parquet'))
cnt = {}
for p in parqs:
    k = p.stem.split('__')[0]
    cnt[k] = cnt.get(k, 0) + 1
cached_6 = sum(1 for v in vtab.variant_id if cnt.get(v, 0) >= 6)
pending_jobs = sum(max(0, 6 - cnt.get(v, 0)) for v in vtab.variant_id)

print(f'\nwrote {assoc_path} ({len(assoc)} variant-gene-cell rows)')
print(f'wrote {vtab_path} ({len(vtab)} unique variants; {cached_6} already have 6 conditions cached, '
      f'{pending_jobs} AG2 condition-jobs pending)')
print('\nBreakdown by panel and cell:')
print(assoc.groupby(['panel', 'expected_condition']).agg(
    rows=('ensg', 'count'),
    uniq_vars=('variant_id', 'nunique'),
    cohorts_concordant=('cohorts_concordant', 'sum'),
    distinct_locus_25kb=('min_dist_other4_top_bp', lambda s: (s > 25_000).sum()),
))
