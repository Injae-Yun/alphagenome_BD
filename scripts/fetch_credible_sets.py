"""Download SuSiE-inf credible sets for AD/PD GWAS from Open Targets Platform."""
import json
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
API = 'https://api.platform.opentargets.org/api/v4/graphql'
# Original pilot used Bellenguez 2022 (AD) + Nalls 2019 (PD) only -> data/credible_sets.csv.
# The extended list (all with summary statistics, i.e. SuSiE-inf fine-mapping) -> data/credible_sets_ext.csv.
PILOT = {'AD': ['GCST90027158'], 'PD': ['GCST009325']}
EXTENDED = {
    'AD': ['GCST90027158',   # Bellenguez 2022
           'GCST90704646',   # EADB 2026, AD + proxy
           'GCST90704648',   # EADB 2026, clinical AD
           'GCST90012877',   # Schwartzentruber 2021
           'GCST007320',     # Jansen 2019
           'GCST90565439',   # Nicolas 2025
           'GCST90449055',   # Koskeridis 2024 (MTAG)
           'FINNGEN_R12_G6_ALZHEIMER'],
    'PD': ['GCST009325',     # Nalls 2019
           'GCST009324',     # Nalls 2019 (23andMe-excluded)
           'GCST90275127',   # Kim 2024 multi-ancestry
           'GCST90479727',   # Verma 2024 (MVP)
           'GCST90480008',   # Verma 2024 (MVP meta)
           'GCST90473307'],  # UKB WGS 2025
}
EXT = len(sys.argv) > 1 and sys.argv[1] == '--extended'
STUDIES = EXTENDED if EXT else PILOT
OUT = ROOT / 'data' / ('credible_sets_ext.csv' if EXT else 'credible_sets.csv')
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
for disease, sids in STUDIES.items():
  for sid in sids:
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
    print(f'{disease} {sid}: {n} credible sets', flush=True)

df = pd.DataFrame(rows)
out = OUT
df.to_csv(out, index=False)
print(df.groupby('disease').agg(variants=('variant_id', 'size'), loci=('study_locus_id', 'nunique'),
                                pip_gt_0_5=('pip', lambda p: (p > 0.5).sum())))
