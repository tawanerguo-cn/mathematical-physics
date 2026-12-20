"""Regression of exported rational functions and fixed-letter binary128 values."""
import json,sys
from decimal import Decimal as D
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from amplitude_exact_checks import load
from amplitude_qqg import stripped
from amplitude_gpl import stripped as ggg
def test_archive():
    data=load()
    assert len(data['coefficients'])==4961
    assert sum(len(row) for d in data['channels'].values() for p in d['permutations'].values() for row in p)==12002
    for (a,b,c,d),n,re,im in data['coefficients']:
        assert min(a,b,c,d)>=0 and n>0 and (re or im)
def test_quad():
    data=json.loads((ROOT/'results'/'amplitude_quad.json').read_text())['points']
    assert len(data)==9 and all(len(Dict)==8 for Dict in data.values())
    assert max(D(x['abs_gap_to_stable']) for row in data.values() for x in row.values())<D('3e-14')
    assert max(abs(D(x['imag'])) for row in data.values() for x in row.values())<D('2e-22')
    (z,answer),=json.loads((ROOT/'results'/'amplitude_quad_extra.json').read_text()).items()
    for c,vals in answer.items():
        ref=ggg(z,digits=20) if c=='ggg' else stripped(z,channel=c)
        assert abs(D(str(ref))-D(vals['real']))<D('1e-13')
if __name__=='__main__':
    test_archive()
    test_quad()
    print('OK: nine binary128 angles, exact archive, independent evaluation of the extra z=0.37 point.')
