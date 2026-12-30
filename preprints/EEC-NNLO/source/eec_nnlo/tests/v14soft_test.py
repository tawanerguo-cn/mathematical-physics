from v14soft import *
from v14softradial import run
a=json.loads((root/'results/v14soft.json').read_text())
assert a['colors']==list(cols) and len(a['fixed'])==15 and len(a['ordered'])==12
assert {sum(k.startswith('01') for k in d['support']) for d in a['fixed']}==set(range(4))
assert {sum(k.endswith('|1') for k in d['support']) for d in a['ordered']}==set(range(4))
for d in a['fixed']:
    geom=shape(directions[d['index']])
    t=R(str(d['t']));r=R(str(d['r']))
    pred=predict(geom,r,t)
    assert np.allclose(pred,d['predicted'],rtol=2e-12,atol=1e-10)
    assert flags_for(geom,r)==d['support']
    if t==R('1e-9'):assert max(d['scaled'])<6.5e-8 and d['residual_error']<1.05e-7
    # Exchange of the two soft labels rescales t and inverts the energy ratio.
    rev=(geom[0],geom[2],geom[1],geom[3])
    assert np.allclose(pred,predict(rev,1/r,t*r),rtol=2e-12,atol=1e-10)
geom=shape(directions[0])
co=iv@np.array([ordered(geom,*v) for v in samples])
assert np.allclose(co,a['ordered_coefficients_Y_M'],atol=1e-10)
for d in a['ordered']:
    t=R(str(d['t']));eta=R(str(d['eta']))
    assert flags_for(geom,t*eta,eta)==d['support']
    if t==R('1e-8'):assert d['scaled']<.00082
assert max(float(z['absolute_error']) for z in run()['rows'])<1e-17
print('wide-angle pair and ordered support, soft exchange, radial checks pass')
