"""Matched three-body a^3 coefficient, CDR Born normalization, open-angle dz.

evaluate(z,digits=18) returns a seven-component mp.mpf array. The first six
columns multiply CF^3, CF^2 CA, CF CA^2, CF^2 f, CF CA f, CF f^2 (f=TF nf).
The last multiplies kappa. The Catani remainder and both three-body singlets
are already included. Do not add v20vv or a second three-body subtraction.
"""
from functools import lru_cache
import gzip
from hashlib import sha256
from importlib.util import module_from_spec,spec_from_file_location
import json
from pathlib import Path
import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT/'results'/'v20hard_gpl.json.gz'
COLORS = ('FFF','FFA','FAA','FFf','FAf','Fff','S')

def _private(name):
    """An independent set of function globals and caches, without sys.modules changes."""
    path = Path(__file__).with_name(name+'.py')
    spec = spec_from_file_location('_v20hard_'+name,path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

@lru_cache(1)
def archive():
    with gzip.open(TABLE,'rt',encoding='utf-8') as f:
        data = json.load(f)
    expected = {('operator',0,c) for c in COLORS[:6]}
    expected |= {('qqg'+p,0,c) for p in ('012','021','102','120','201','210')
                 for c in 'SABCDEF'} | {('ggg',0,'ggg')}
    if len(data['rows'])!=len(expected) or {tuple(row[:3]) for row in data['rows']}!=expected:
        raise ValueError('incomplete or duplicated matched three-body blocks')
    src = ROOT/'results'/'v20virt.json'
    if src.is_file() and sha256(src.read_bytes()).hexdigest()!=data['sha256'][src.name]:
        raise ValueError('v20virt.json changed, rebuild with python src/v20hard_build.py')
    return data

# The GPL interpreter has a module-local archive provider. Bind a private copy
# exclusively to the matched table. Importing v20vv before/after this is safe.
_engine = _private('v20vv')
_engine.archive = archive
assert _engine.COLORS==COLORS

def enclose(z,digits=18,details=False):
    """Arb balls with absolute radius below 10^-digits, for decimal str(z)."""
    r = _engine.enclose(z,digits=digits,details=True)
    out = r['total'][-1]
    if not details:
        return out
    return dict(total=out,operator=r['operator'][-1,:6],catani=r['remainder'][:6],
                qqg=r['qqg'],ggg=r['ggg'],workdigits=r['workdigits'],order=r['order'])

def evaluate(z,digits=18):
    """Seven mp.mpf midpoints in COLORS order. Use enclose for error bounds."""
    r = enclose(z,digits,details=True)
    with mp.workdps(r['workdigits']):
        return np.array([mp.mpf(v.mid()) for v in r['total']],dtype=object)

if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('z')
    parser.add_argument('--digits',type=int,default=18)
    args = parser.parse_args()
    result = enclose(args.z,args.digits,True)
    for c,x in zip(COLORS,result['total']):
        print(c,x.str(result['workdigits']))
