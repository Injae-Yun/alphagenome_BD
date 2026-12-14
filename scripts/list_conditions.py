"""Dump AG2 reference conditions to data/conditions.csv."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT, create_model

model = create_model()
conds = model.supported_conditions()
print(type(conds))
out = ROOT / 'data' / 'conditions.csv'
out.parent.mkdir(exist_ok=True)
if hasattr(conds, 'to_csv'):
    conds.to_csv(out, index=False)
    print(conds.shape, list(conds.columns))
else:
    print(repr(conds)[:2000])
