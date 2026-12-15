"""Download SuSiE-inf credible sets for AD/PD GWAS from Open Targets Platform."""
import json
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
API = 'https://api.platform.opentargets.org/api/v4/graphql'
STUDIES = {
    'AD': 'GCST90027158',  # Bellenguez 2022
    'PD': 'GCST009325',    # Nalls 2019
}
QUERY = """
query($sid: String!, $idx: Int!) {
  study(studyId: $sid) {
    credibleSets(page: {index: $idx, size: 5}) {
      count
      rows {
        studyLocusId finemappingMethod beta pValueMantissa pValueExponent
        variant { id rsIds }
        l2GPredictions(page: {index: 0, size: 1}) { rows { score target { approvedSymbol } } }
      }
    }
  }
}"""
LOCUS_QUERY = """
query($id: String!, $idx: Int!) {
  credibleSet(studyLocusId: $id) {
    locus(page: {index: $idx, size: 500}) {
      count
      rows {
        posteriorProbability is95CredibleSet is99CredibleSet beta
        variant { id rsIds chromosome position referenceAllele alternateAllele mostSevereConsequence { label } }
      }
    }
  }
}"""


def gql(query, variables):
    req = urllib.request.Request(API, json.dumps({'query': query, 'variables': variables}).encode(),
                                 {'Content-Type': 'application/json'})
    with urllib.request.urlopen(req, timeout=120) as r:
        out = json.load(r)
    if 'errors' in out:
        sys.exit(out['errors'])
    return out['data']


def fetch_locus(study_locus_id):
    rows, idx, n = [], 0, None
    while n is None or idx * 500 < n:
        locus = gql(LOCUS_QUERY, {'id': study_locus_id, 'idx': idx})['credibleSet']['locus']
        n = locus['count']
        rows += locus['rows']
        idx += 1
    return rows


rows = []
for disease, sid in STUDIES.items():
    idx, n = 0, None
    while n is None or idx * 5 < n:
        cs = gql(QUERY, {'sid': sid, 'idx': idx})['study']['credibleSets']
        n = cs['count']
        for s in cs['rows']:
            l2g = s['l2GPredictions']['rows']
            for v in fetch_locus(s['studyLocusId']):
                var = v['variant']
                rows.append(dict(
                    disease=disease, study_id=sid, study_locus_id=s['studyLocusId'],
                    lead_variant=s['variant']['id'], lead_rsid=(s['variant']['rsIds'] or [None])[0],
                    lead_p=f"{s['pValueMantissa']}e{s['pValueExponent']}",
                    l2g_gene=l2g[0]['target']['approvedSymbol'] if l2g else None,
                    l2g_score=l2g[0]['score'] if l2g else None,
                    variant_id=var['id'], rsid=(var['rsIds'] or [None])[0],
                    chrom='chr' + var['chromosome'], pos=var['position'],
                    ref=var['referenceAllele'], alt=var['alternateAllele'],
                    consequence=(var.get('mostSevereConsequence') or {}).get('label'),
                    pip=v['posteriorProbability'], beta=v['beta'],
                    cs95=v['is95CredibleSet'], cs99=v['is99CredibleSet'],
                    method=s['finemappingMethod'],
                ))
        idx += 1
    print(f'{disease}: {n} credible sets', flush=True)

df = pd.DataFrame(rows)
out = ROOT / 'data' / 'credible_sets.csv'
df.to_csv(out, index=False)
print(df.groupby('disease').agg(variants=('variant_id', 'size'), loci=('study_locus_id', 'nunique'),
                                pip_gt_0_5=('pip', lambda p: (p > 0.5).sum())))
