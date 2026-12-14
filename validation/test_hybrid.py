"""Regression checks for opt-in selection and safe fallback."""
from fractions import Fraction as F
from pathlib import Path
import json,runpy
from unittest.mock import patch
root=Path(__file__).resolve().parents[1]
solve=runpy.run_path(str(root/'plan.py'))['solve']
verify=runpy.run_path(str(root/'check.py'))['verify']
w=json.loads((root/'examples/balanced16.json').read_text())
base=solve(w)
alt=solve(w,optimize=True)
assert verify(w,alt) and alt['method']=='rounded'
assert F(alt['rate'])>F(base['rate'])==F(9,10)
with patch('runpy.run_path',side_effect=ImportError('test')):
    z=solve(w,optimize=True)
    assert z.pop('optimization').startswith('fallback: ImportError')
    assert z==base
    assert solve([[0,1],[1,0]],optimize=True)['optimization']=='already full'
w=[[v*10**18 for v in row] for row in w]
z=solve(w,optimize=True)
assert z['optimization'].startswith('fallback: OverflowError') and verify(w,z)
print('PASS improved certificate, missing solver, full service and large integer fallback')
