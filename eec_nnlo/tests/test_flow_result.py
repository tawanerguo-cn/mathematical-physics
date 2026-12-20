from primary_result import ROOT,point,residual_required
from flow_real import local5,integrand
from flow_mirror import mirror
from flow_production import shape
import numpy as np
import json
from scipy.stats import qmc
D=ROOT/'results'
def read(k):return json.loads((D/(k+'.json')).read_text())
def run():
    v=qmc.Sobol(8,seed=326711).random_base2(16)[:1024]
    w=v.copy();w[:,6]=(w[:,6]+.5)%1
    for z in (.1,.5,.9):
        a,b=local5(v,0.,z)
        c,d=local5(w,0.,z)
        np.testing.assert_allclose(a,c,atol=1e-6,rtol=1e-9)
        np.testing.assert_allclose(b,d,atol=1e-6,rtol=1e-9)
        x,j=shape(v)
        y=x.copy();y[:,6]=(y[:,6]+.5)%1
        np.testing.assert_allclose(mirror(v,z,2,2),j[:,None]*(integrand(x,z,2)+integrand(y,z,2))/2,rtol=2e-8,atol=1e-5)
    main=read('flow_prod_main')
    assert len(main['rows'])==9
    for r in main['rows']:
        z=r['z'];t=point(z);s=residual_required(z)
        assert t['C_total'] is None and s['total'] is None
        assert np.isclose(t['mean'],s['subtotal']+r['cv6']['mean'])
        assert np.isclose(t['mc_se'],np.hypot(s['mc_se'],r['cv6']['se']))
        assert np.isclose(point(z,color=(3,5))['mean'],40*t['mean']/9)
    for row in read('flow_mirror')['rows']:
        z=row['z']
        assert np.isclose(point(z,mirror=True)['mean'],residual_required(z)['subtotal']+row['cv6']['mean'])
    try:point(.43)
    except NotImplementedError:pass
    else:raise AssertionError('point interpolation not authorized')
    layers=read('flow_layers')
    print('physical mass slices',layers['pull'])
    assert max(map(abs,layers['pull']))<3.5
    integ=read('flow_prod_integ')['rows'][0]['all']
    ref=np.genfromtxt(D/'EEC_CF2Tnf_moments.csv',names=True,delimiter=',')
    pull=(np.array(integ['mean'])[1::2]-ref['integrated_real_residual'])/np.hypot(np.array(integ['se'])[1::2],ref['mc_se'])
    print('integrated density vs local event moments',pull)
    assert np.max(abs(pull))<4
    print('direct density, spin, mass and combination tests passed')
if __name__=='__main__':run()
