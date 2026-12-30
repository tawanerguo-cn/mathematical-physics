"""Check the exact 2+3-particle contacts and zeroth z(1-z) moments."""
from pathlib import Path
from decimal import Decimal as D
import sys,csv,json
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from amplitude_sum import build

def test_sum():
    assert build()==json.loads((ROOT/'results'/'amplitude_sum.json').read_text())
    exact=json.loads((ROOT/'results'/'amplitude_qqg_contact.json').read_text())
    delta=s.sympify(exact['self']['expression'])
    target=-s.Rational(364387,155520)-473*s.pi**2/5184+s.pi**4/360+67*s.zeta(3)/240-s.pi**2*s.zeta(3)/6+25*s.zeta(5)/6
    assert s.expand(delta-target)==0
    assert abs(D(exact['zz']['difference_to_dalitz42']))<D('1e-15')
def test_antenna():
    data=json.loads((ROOT/'results'/'amplitude_qqg_ns_weight.json').read_text())
    with (ROOT/'results'/'reference_vv_moments.csv').open() as f:
        row=next(r for r in csv.DictReader(f) if (r['precision'],r['n'],r['end'],r['tail'],r['y0'],r['k'])==('r8','24','8','4','0','0'))
    for ch in 'ABCDEF':
        assert abs(D(data[ch]['decimal'])-D(row[ch])/2)<D('5e-8')
    assert abs(D(data['colored_3_5'])-D(row['VV_NS_SU3_nf5'])/2)<D('3e-7')
if __name__=='__main__':
    test_sum()
    test_antenna()
    print('OK: inclusive identities, two- and three-particle contacts, six z(1-z) moments vs EERAD3.')
