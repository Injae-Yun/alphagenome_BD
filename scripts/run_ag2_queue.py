"""Paced, resumable AG2 variant scoring queue.

Each (variant, condition) job is one API call. Results are cached per job under
data/cache/ag2/, so the queue can be stopped and restarted at any time.

Pacing (to avoid bursty traffic):
  - random wait of --min-wait..--max-wait seconds between calls
  - at most --hourly-cap calls per rolling hour and --daily-cap per rolling day
  - exponential backoff on errors; stops after --max-errors consecutive failures
"""
import argparse
import collections
import concurrent.futures
import logging
import random
import sys
import threading
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT, create_model
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

CONDITIONS = {
    'UBERON:0009834_CL:0000129': 'DLPFC microglia',
    'UBERON:0009834_CL:0000127': 'DLPFC astrocyte',
    'UBERON:0009834_CL:0000679': 'DLPFC glutamatergic neuron',
    'UBERON:0009834_CL:0000128': 'DLPFC oligodendrocyte',
    'UBERON:0001891_CL:0000700': 'midbrain dopaminergic neuron',
    'CL:0000182': 'hepatocyte (negative control)',
}
SCORER_KEYS = ('SC_GENE_EXPRESSION', 'RNA_SEQ', 'SC_ATAC')
CACHE = ROOT / 'data' / 'cache' / 'ag2'

p = argparse.ArgumentParser()
p.add_argument('--variants', default=str(ROOT / 'data' / 'ag2_pilot_variants.csv'))
p.add_argument('--min-wait', type=float, default=3)
p.add_argument('--max-wait', type=float, default=8)
p.add_argument('--hourly-cap', type=int, default=400)
p.add_argument('--daily-cap', type=int, default=3000)
p.add_argument('--max-calls', type=int, default=None, help='stop after this many calls (for testing)')
p.add_argument('--max-errors', type=int, default=5)
p.add_argument('--workers', type=int, default=1, help='concurrent worker threads inside one process')
p.add_argument('--conditions', default=None,
               help='comma-separated substrings of condition names to run, e.g. "microglia,hepatocyte" (default: all)')
args = p.parse_args()
if args.conditions:
    want = [w.strip().lower() for w in args.conditions.split(',')]
    CONDITIONS = {k: v for k, v in CONDITIONS.items() if any(w in v.lower() for w in want)}

CACHE.mkdir(parents=True, exist_ok=True)
log_path = ROOT / 'data' / 'cache' / 'ag2_queue.log'
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s',
                    handlers=[logging.FileHandler(log_path, encoding='utf-8'), logging.StreamHandler()])
log = logging.getLogger()


def job_path(variant_id, cond):
    return CACHE / f"{variant_id}__{cond.replace(':', '-')}.parquet"


variants = pd.read_csv(args.variants)
# Finish one credible set (all variants x conditions) before moving to the next, so
# partial results are already evaluable; sets are visited in a fixed random order.
set_order = list(variants.study_locus_id.unique())
random.Random(0).shuffle(set_order)
rank = {k: i for i, k in enumerate(set_order)}
variants = variants.assign(_o=variants.study_locus_id.map(rank)).sort_values(['_o', 'pip'], ascending=[True, False])
jobs = [(r, c) for r in variants.itertuples() for c in CONDITIONS if not job_path(r.variant_id, c).exists()]
log.info(f'{len(jobs)} jobs pending ({len(variants)} variants x {len(CONDITIONS)} conditions)')

model = create_model()
scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in SCORER_KEYS]
# Timestamps of recent calls, seeded from cache file times so caps survive restarts.
calls = collections.deque(sorted(t for t in (f.stat().st_mtime for f in CACHE.glob('*.parquet'))
                                 if time.time() - t < 86400))
log.info(f'{len(calls)} calls already made in the last 24h (workers={args.workers})')
lock = threading.Lock()
state = {'done': 0, 'errors': 0, 'stop': False}
todo = jobs[:args.max_calls] if args.max_calls is not None else jobs


def run_one(item):
    r, cond = item
    while True:
        with lock:
            if state['stop']:
                return
            now = time.time()
            while calls and now - calls[0] > 86400:
                calls.popleft()
            in_hour = [t for t in calls if now - t < 3600]
            if len(calls) >= args.daily_cap:
                wait = 86400 - (now - calls[0]) + 1
            elif len(in_hour) >= args.hourly_cap:
                wait = 3600 - (now - in_hour[0]) + 1
            else:
                calls.append(now)
                wait = 0
        if wait <= 0:
            break
        log.info(f'cap reached; sleeping {wait / 60:.1f} min')
        time.sleep(wait)

    if job_path(r.variant_id, cond).exists():
        return
    variant = genome.Variant(chromosome=r.chrom, position=int(r.pos),
                             reference_bases=r.ref, alternate_bases=r.alt)
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    while True:
        with lock:
            if state['stop']:
                return
        try:
            scores = model.score_variant(interval=interval, variant=variant,
                                         variant_scorers=scorers, condition=cond)
            df = variant_scorers.tidy_scores([scores])
            df['variant_key'], df['condition'] = r.variant_id, cond
            tmp = job_path(r.variant_id, cond).with_suffix(f'.{threading.get_ident()}.tmp')
            df.astype({c: str for c in df.columns if df[c].dtype == object}).to_parquet(tmp)
            tmp.replace(job_path(r.variant_id, cond))  # atomic: a killed run never leaves a partial file
            with lock:
                state['done'] += 1
                state['errors'] = 0
                d_now = state['done']
            if d_now <= 10 or d_now % 25 == 0 or d_now == len(todo):
                log.info(f'[{d_now}/{len(todo)}] {r.variant_id} / {CONDITIONS[cond]} ok')
            break
        except Exception as e:  # noqa: BLE001 - log and back off on any API failure
            with lock:
                state['errors'] += 1
                err_now = state['errors']
                if err_now >= args.max_errors:
                    state['stop'] = True
            backoff = min(30 * 2 ** (err_now - 1), 900)
            log.warning(f'{r.variant_id} / {cond} failed ({type(e).__name__}: {str(e)[:200]}); '
                        f'backoff {backoff:.0f}s [{err_now}/{args.max_errors}]')
            if err_now >= args.max_errors:
                log.error('too many consecutive errors; stopping')
                return
            time.sleep(backoff)
    time.sleep(random.uniform(args.min_wait, args.max_wait))


if args.workers <= 1:
    for item in todo:
        if state['stop']:
            break
        run_one(item)
else:
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        list(ex.map(run_one, todo))

log.info(f"finished: {state['done']} calls this run")
