"""Exact soft tensor, nested AP, endpoint coefficients, and independent ball archive."""
from v10single_pair import (verify,verify_branches,verify_ap,verify_boundaries,ap_integ,u_integ,
                           mp,np,integrate,root,json,contour,analytic)
from flint import arb,ctx
import os
mp.dps=44
ctx.prec=188
def read(name):
    return json.loads((root/'results'/('v10single'+name+'.json')).read_text())
pre=read('')
assert verify()==pre['raw']
assert verify_branches()==pre['branches']
aps=verify_ap()
verify_boundaries(aps)
data=read('_pair')['kernels']
balls=read('_ball')
if os.getenv('V10SINGLE_FULL'):
    from v10single_ball import coeffs
    actual=coeffs(164,aps)
    assert all(arb(a).overlaps(arb(b)) for k,row in actual.items() for a,b in zip(row,balls['residual'][k]))
calc=integrate(aps,28)
first=analytic(15,mp.mpf('0.012'))
for key,row in data.items():
    for a,b in zip(first[key]['u'],pre['kernels'][key]['u']):assert abs(a-mp.mpf(b))<mp.mpf('1e-17')
    for what,v in calc[key].items():
        assert np.allclose(v,row[what],atol=3e-9,rtol=1e-10)
    for a in ('ap','u_after_t'):
        v=contour(key,ap_integ if a=='ap' else u_integ,n=14)
        assert np.allclose(v,row[a],rtol=1e-11,atol=1e-11)
    for j,v in enumerate(balls['residual'][key]):
        assert arb(v).rad()<arb('1e-27')
        assert abs(float(arb(v).mid())-row['remainder'][3+j])<2e-12
print('ordered soft branches, tensor, nested AP, double differences and ball enclosures pass')
