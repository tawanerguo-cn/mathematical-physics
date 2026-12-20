"""Regression on all four inserted-log tests and independent matrix identities."""
import json
from v8ell import run,root,arb,Q,ctx,acb
from v8period import load
ctx.prec=512
def read(name):
    return json.loads((root/f'results/v8ell{name}.json').read_text())
old=read('')
new=run(True)
for group in ['actual','basis']:
    for c,row in old[group]['values'].items():
        A=arb(new[group]['values'][c]['ball'])
        assert A.overlaps(arb(row['ball'])) and A.rel_accuracy_bits()>100
        assert abs(A-arb(row['direct']))/(1+abs(A))<arb('1e-40')
        if group=='actual':assert len(row['interior'])==6
gm=read('gm96')
assert len(gm['M'])==10 and len(gm['checks'])==7
for z,data in gm['checks'].items():
    assert arb(data['max_scaled_difference'])<arb('1e-36')
for i,a in enumerate(gm['checks']['3/5']['log_periods']):
    assert arb(a).overlaps(arb(new['basis']['values']['t'+str(i)]['ball']))
B,A=load()
for point in read('check')['exact']:
    t,v=map(Q,[point['t'],point['v']])
    assert {c:p(v,0,t)/B(v,0,t) for c,p in A.items()}=={c:Q(a) for c,a in point['values'].items()}
print('Inserted-log finite parts, sourced periods, 18 rational RR values checked')
from v8ellbeta import beta_grid
import numpy as np
for a,b in ((.5,0),(.5,.45),(1.2,1.2),(.5,.03j)):
    x,w=beta_grid(24,a,b)
    m=1.
    for i in range(24):
        assert abs(m-w@x**i)<1.e-12
        m*=(a+i)/(a+b+i)
eps=read('eps')['tests']; ref=eps[-1]
for c,q in ref['total'].items():
    r=ref['weight_and_azimuth'][c]
    assert q==ref['trace'][c]+r
    assert abs(q-eps[-2]['total'][c])/(1+abs(q))<6e-8
    assert abs(r-read('jac')['weight_and_azimuth'][c])/(1+abs(r))<5e-9
    assert abs(r-read('beta')[-1]['derivative'][c])/(1+abs(r))<1.2e-7
assert max(read('tensor')['tests'][-1]['scaled_error'].values())<2e-14
print('Analytically continued Beta moments, six epsilon slopes and independent tensor tests checked')
