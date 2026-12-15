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
VARIATION_URL = 'https://rest.ensembl.org/variation/homo_sapiens'


def _post(url, payload, retries=4):
    req = urllib.request.Request(url, json.dumps(payload).encode(),
                                 {'Content-Type': 'application/json', 'Accept': 'application/json'})
    for attempt in range(retries):
        try:
            return json.load(urllib.request.urlopen(req, timeout=120))
        except (urllib.error.HTTPError, urllib.error.URLError):
            time.sleep(3 * (attempt + 1))
    return None


def rsid_coordinates(rsids, batch=25):
    """Look up hg38 position and alleles for rsIDs (Ensembl variation POST).

    Returns a DataFrame indexed by rsid with chrom, pos, ref, alt_options, allele_string
    and a `note` column. `ref` is the hg38 reference base (first allele in Ensembl's
    allele_string) and `alt_options` lists the remaining alleles: many of these loci are
    multi-allelic in dbSNP while the literature studies one specific substitution, so the
    caller picks `alt` using the reported risk allele. Non-SNVs get NaN and a note.
    """
    rows = {}
    rsids = list(dict.fromkeys(rsids))
    for i in range(0, len(rsids), batch):
        chunk = rsids[i:i + batch]
        res = _post(VARIATION_URL, {'ids': chunk}) or {}
        for rs in chunk:
            v = res.get(rs)
            if not v:
                rows[rs] = dict(note='not found in Ensembl')
                continue
            maps = [m for m in v.get('mappings', []) if len(str(m.get('seq_region_name', ''))) <= 2]
            if not maps:
                rows[rs] = dict(note='no primary-assembly mapping', allele_string=v.get('mappings', [{}])[0].get('allele_string'))
                continue
            m = maps[0]
            alleles = str(m.get('allele_string', '')).split('/')
            row = dict(chrom='chr' + str(m['seq_region_name']), pos=m['start'],
                       allele_string=m.get('allele_string'), maf=v.get('MAF'),
                       consequence=v.get('most_severe_consequence'))
            if len(alleles) >= 2 and all(len(a) == 1 for a in alleles) and m['start'] == m['end']:
                row.update(ref=alleles[0], alt_options=','.join(alleles[1:]),
                           note='ok' if len(alleles) == 2 else f'multi-allelic ({m.get("allele_string")})')
            else:
                row['note'] = f'not an SNV ({m.get("allele_string")})'
            rows[rs] = row
        time.sleep(0.3)
    out = pd.DataFrame.from_dict(rows, orient='index')
    out.index.name = 'rsid'
    return out.reindex(columns=['chrom', 'pos', 'ref', 'alt_options', 'allele_string', 'maf',
                                'consequence', 'note'])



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
