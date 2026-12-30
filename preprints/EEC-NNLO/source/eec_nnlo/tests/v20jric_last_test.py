"""Check the accepted extras and protect them from earlier diagnostic tables."""
import json
from decimal import Decimal
import sympy as s
from v20input import results
def read(name):
    return json.loads((results/('v20jric_'+name+'.json')).read_text(encoding='utf8'))
def series(name):
    t=read(name)
    return {j:s.sympify(t[str(j)]) for j in range(-6,2)}
def test_p():
    d=read('p_check')
    assert {k:len(t)for k,t in d.items()}==dict(gauss=12,d_axis=6,euler=6)
    assert all(Decimal(t[-1])<Decimal('5e-73')for L in d.values()for t in L)
    v=read('p_verify')
    assert read('finaledge')=={'infty':['0']*8,'zero':['0']*8}
    assert [(q['axis'],q['outputs'],q['after'])for q in v]==[
      ('X',56,98015),('Y',112,17536),('h',256,6048),('c',520,917)]
    u=series('last_det0')
    assert u[-6]==u[-5]==0 and u[-4]==-s.S.Half
    assert not s.expand(u[-3]-s.Rational(29807,2880)+s.pi**2/4)
    assert all(not x.free_symbols for j,x in u.items()if j<1)
    z=s.Symbol('G01111M')
    assert u[1].free_symbols=={z} and u[1].coeff(z)==404
    assert abs(Decimal(read('last_det0_numeric')['numbers'][-1])-Decimal('1044.30882788543147506984'))<Decimal('3e-21')
def test_direct():
    v=series('dx_v')
    assert v==series('dxrev_v')
    x=series('last_det1')
    assert x[-6]==x[-5]==0 and x[-4]==-s.Rational(37,60)
    assert all(not b.free_symbols for b in x.values())
    dx=[series('dx_'+tag)for tag in '0vrz']
    assert all(not s.expand(sum(d[j]for d in dx)-x[j])for j in x)
    diff=read('dx_cross')['delta_direct_minus_angular']
    assert all(not any(map(s.sympify,diff[k]))for k in '0rz')
    assert s.sympify(diff['v'][1])==-s.Rational(213,4096)
    a,b,r=map(series,['dxcheck_0','dxcheck_r','rpole_cut1'])
    assert all(not s.expand(a[j]+b[j]-r[j])for j in x)
def test_cancelled_i2():
    for ids,tag,alt in [(('0','z0'),0,0),(('r',),1,0),(('v',),2,0),
                        (('z',),3,0),(('p0',),0,1),(('pr',),1,1)]:
        data=[series('i2'+i)for i in ids]
        for rev in (0,1):
            ref=json.loads((results/f'v20jpent_xr{tag}_{alt}_{rev}.json').read_text(encoding='utf8'))
            assert all(not s.expand(sum(u[j]for u in data)-s.sympify(ref[str(j)]))for j in range(-6,2))
if __name__=='__main__':
    test_p();test_direct();test_cancelled_i2()
    print('FAA det0, det1, FFF-2 FAA and 96 cut-2 coefficients: exact checks passed')
