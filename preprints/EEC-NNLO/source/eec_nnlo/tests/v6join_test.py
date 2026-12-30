import numpy as np,json,math,sys
from v6join import *
from v6fixed import data,stat
tables=inputs()
for n,f in [(2,1),(3,5),(5,4),(7,6)]:
    charges=[2,-1,-1,2,-1,2][:f]
    for e in np.eye(7):
        np.testing.assert_allclose(e@weights(n,f,charges),contract(e,n,f,charges),rtol=1e-12,atol=3e-14)
for series in ['EEC_NNLO_v6','v6cuts']:
    rows=get(series)
    assert len(rows)==(10 if series=='EEC_NNLO_v6' else 40)
    for r in rows:
        o=keys(r['obs'])
        row=evaluate(obs=o,cut=float(r['AB_cut']),dc=float(r['D5_cut']),tables=tables)
        assert r['C_point']=='INCOMPLETE'
        assert all(math.isclose(float(r[k]),row[k],rel_tol=1e-12,abs_tol=1e-10) for k in ('probe','SE_cov','FFF','FFA','FAA','FAf'))
        assert 0<row['SE_cov']<=row['SE_linear']
        assert math.isclose(row['probe'],sum(v for k,v in row.items() if k.startswith('weighted_')),rel_tol=1e-12)
        if 'AB_next_minus_now' in r:
            b=tables[0][1e-7,o]
            np.testing.assert_allclose(float(r['AB_next_minus_now']),24*float(b['delta_A'])+8/3*float(b['delta_B']),rtol=1e-10)
for k in ('free','c4','c5','c6','mix6'):
    X=data(k)
    np.testing.assert_allclose(X[:,:9]+X[:,9:18],X[:,18:27],atol=1e-8)
    np.testing.assert_allclose(X[:,18:27]+X[:,27:36],X[:,36:45],atol=1e-8)
    m,e=stat(X)
    assert max(abs(m[45:54]/e[45:54]))<3
for r in get('v6fixed'):
    assert abs(float(r['free_error']))<2*float(r['free_se'])
    assert r['C_point']=='INCOMPLETE'
    np.testing.assert_allclose(float(r['D_cut1e5']),sum(float(r[k]) for k in ('D3','D4','c5_point')))
green=get('v6green')
assert len(green)==20 and max(abs(float(t['pull'])) for t in green)<3.
a=json.loads((R/'v6accuracy.json').read_text())
assert all(a[t]['peak']<1e-9 and a[t]['nextra']==2 for t in ['split','split5'])
import eec
try:eec.C(.5)
except NotImplementedError:pass
else:raise AssertionError('A finite-width diagnostic was used as the full C')
print('v6: color rotation, four cuts, two null identities, exact free density, regulated D Green comparison, and missing-data guard passed')

import v6mis
v=json.loads((R/'v6mis_check.json').read_text())
assert max(abs((np.array(v['means'])-[1/144,0,0])/v['se']))<2
p=json.loads((R/'v6peak.json').read_text())
assert len(p)==3
for t in p:
    assert 1e-6 < min(y[0] for e in t['events'] for y in v6mis.mapped(e['s'])) < 2e-6
    assert abs(t['point']-t['hscan'][-1][3])<.001*abs(t['point'])
print('D5 low-cut derivative replay and 12 mapped sampling channels verified')
