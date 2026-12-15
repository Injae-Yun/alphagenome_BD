"""Variant annotations used as confounder controls."""
import numpy as np
import pandas as pd

CODING = {'missense_variant', 'synonymous_variant', 'stop_gained', 'stop_lost', 'start_lost',
          'frameshift_variant', 'inframe_insertion', 'inframe_deletion',
          'splice_donor_variant', 'splice_acceptor_variant'}


def load_tss(gtf_feather):
    g = pd.read_feather(gtf_feather, columns=['Chromosome', 'Start', 'End', 'Strand', 'Feature', 'gene_type', 'gene_name'])
    g = g[(g.Feature == 'gene') & (g.gene_type == 'protein_coding')]
    tss = np.where(g.Strand == '+', g.Start, g.End)
    return pd.DataFrame({'chrom': g.Chromosome.values, 'tss': tss, 'tss_gene': g.gene_name.values})


def nearest_tss(df, tss):
    """Add tss_distance (bp, absolute) and tss_gene for each row of df (chrom, pos)."""
    out = []
    for chrom, g in df.groupby('chrom'):
        t = tss[tss.chrom == chrom].sort_values('tss')
        pos = t.tss.values
        i = np.clip(np.searchsorted(pos, g.pos.values), 1, len(pos) - 1)
        left, right = pos[i - 1], pos[i]
        pick = np.where(np.abs(g.pos.values - left) <= np.abs(right - g.pos.values), i - 1, i)
        out.append(pd.DataFrame({'tss_distance': np.abs(g.pos.values - pos[pick]),
                                 'tss_gene': t.tss_gene.values[pick]}, index=g.index))
    return df.join(pd.concat(out))
