from v14weld import *
import v14shift as sh,v14spin as spin,v14radial as radial,v14fraction as frac
def get(key):return json.loads((root/f'results/v14{key}.json').read_text())
assert get('quad')['terms']==246427
assert get('spin')['identity']==spin.symbolic()
for k in ['triple','spin','mixed']:
    rows=get(k)['rows']
    assert len(rows)==(21 if k=='mixed' else 12)
    small=[np.atleast_1d(x['scaled']) for x in rows if x.get('S',x.get('t'))==1e-8]
    assert np.max(small)<2.3e-6
for x in get('mixed')['rows']:
    assert np.allclose(frac.predict(frac.R('.39'),frac.R(str(x['u'])),frac.R(str(x['w']))),x['projection'],rtol=1e-12,atol=1e-9)
assert max(x['error'] for x in get('strip')['rows'])<1e-12
assert frac.run(120)['error']<4e-9
assert get('fraction')['rows'][-1]['error']<3e-10
assert {k:list(map(str,x))for k,x in algebra().items()}==get('weld')['exact']
mp.dps=40
assert len(pts('v14weld'))==len(pts('v14shift'))==9
for z,w in pts('v14weld').items():
    assert w['v10_mixed']<1e-11 and w['v10_independent']<1e-11
    T0=pts('v13cs')[z]['T0']
    assert np.allclose(np.array(w['internal'])[:,1]/T0,[0,1.5,11/12,-2/3,1/3])
    a=pts('v14shift')[z]
    assert max(a['gauss_high'],a['gauss_low'])<1e-11 and a['order_change']<3e-10
    assert np.allclose(sh.matrix()@sh.direct(z,88),a['shift'],rtol=1e-10,atol=1e-10)
assert np.allclose(angle(.5)['internal'],pts('v14weld')[.5]['internal'],atol=1e-12)
for a in radial.run():assert a['gauss']<1e-12 and a['cauchy_error']<1e-29
print('v14 triple, mixed, fraction finite part, nested projection and radial conversion passed')
import v14direction as dr,v14base as base
assert max(dr.markcheck(g,1,3,2) for g in [0,1])<1e-11
for a in get('direction')['edges']:
    x,y=a['a'],a['b']
    v,w=base.evaluate(x,y,120,48)
    assert max(abs(np.array(a['mean'])-v-w))<1e-9 and a['check']<5e-10
    assert abs(v[0]-dr.Lclosed(x,y))<1e-12
for t in (.1,1.,3.):
    assert max(abs(dr.phi(t,2.,2.,100)-dr.moments(t,2.,2.)))<1e-11
assert max(r['check'] for r in get('base')['rows'])<3e-11
print('mixed angular subtraction, Mellin finite part, incomplete Beta series and compact cap passed')
