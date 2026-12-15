"""hg38 reference bases from Ensembl REST, batched, retried and cached on disk.

Used to verify MPRA allele conventions: library tables often list allele1/allele2
rather than ref/alt, and AlphaGenome rejects a variant whose ref base is wrong.
"""
import json
import time
import urllib.error
import urllib.request

import pandas as pd

URL = 'https://rest.ensembl.org/sequence/region/human'


def reference_bases(chroms, positions, cache_path, batch=25, retries=4, pause=0.3):
    """Return a list of hg38 reference bases ('N' if unavailable) for 1-based positions."""
    have = pd.read_csv(cache_path, index_col=0).base.to_dict() if cache_path.exists() else {}
    keys = [f'{c}:{p}' for c, p in zip(chroms, positions)]
    need = sorted({k for k in keys if k not in have})
    for i in range(0, len(need), batch):
        chunk = need[i:i + batch]
        regions = [f"{k.split(':')[0].replace('chr', '')}:{k.split(':')[1]}..{k.split(':')[1]}:1" for k in chunk]
        req = urllib.request.Request(URL, json.dumps({'regions': regions}).encode(),
                                     {'Content-Type': 'application/json', 'Accept': 'application/json'})
        for attempt in range(retries):
            try:
                res = json.load(urllib.request.urlopen(req, timeout=120))
                for k, r in zip(chunk, res):
                    have[k] = r['seq'].upper()
                break
            except (urllib.error.HTTPError, urllib.error.URLError) as e:
                time.sleep(3 * (attempt + 1))
        else:
            for k in chunk:
                have.setdefault(k, 'N')
        if (i // batch) % 20 == 0:
            pd.Series(have, name='base').to_csv(cache_path)
            print(f'  reference bases: {min(i + batch, len(need))}/{len(need)} fetched', flush=True)
        time.sleep(pause)
    pd.Series(have, name='base').to_csv(cache_path)
    return [have.get(k, 'N') for k in keys]


def align_alleles(df, cache_path, ref='ref', alt='alt', flip_cols=()):
    """Make df[ref] the hg38 reference base. Swaps ref/alt (negating flip_cols) where alt is
    the reference; drops rows where neither allele matches. Returns (df, summary dict)."""
    base = reference_bases(df.chrom, df.pos, cache_path)
    df = df.assign(hg38_ref=base)
    swap = df.hg38_ref == df[alt]
    bad = ~swap & (df.hg38_ref != df[ref])
    df.loc[swap, [ref, alt]] = df.loc[swap, [alt, ref]].to_numpy()
    for c in flip_cols:
        df.loc[swap, c] = -df.loc[swap, c]
    summary = dict(as_given=int((~swap & ~bad).sum()), swapped=int(swap.sum()), dropped=int(bad.sum()))
    return df[~bad], summary
