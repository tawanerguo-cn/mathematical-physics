"""Archive integrity and algebra checks, independent of the quadrature heuristics."""
import math
from v20np5fa_kernels import load
import numpy as np
def test_summary():
    f=load('summary')
    for z in (.25,.5,.75):
        a=f[str(z)]
        w=np.array(a['replicas'])
        raw=[];base=np.array(a['deterministic'])
        for tag,n,start,count in a['blocks']:
            raw.extend(load('bulk_%s_%s_%d_%d'%(tag,z,n,i))['total']for i in range(start,start+count))
        assert np.allclose(np.array(raw)+base,w,rtol=1e-13)
        for d,(mu,err)in a['scale_tests'].items():
            m=w@np.array([int(d)**j/math.factorial(j)for j in (4,3,2,1,0)])
            assert abs(m.mean()-mu)<1e-8 and abs(m.std(ddof=1)/len(m)**.5-err)<1e-8
        assert abs(a['H5']-((a['LC_H5']-a['FFF_3g']-2*a['FFA_3g'])/4+a['exchange_baseline'][2]))<1e-9
        assert abs(a['total']-a['H5']-a['H4']-a['H3'])<1e-9
        assert np.max(abs(np.array(a['exchange_covariance'])@[1,2,4]))<1e-11
        assert np.max(abs(base[:2]))<1e-7 and abs(base[2])<1e-4
def test_moments():
    for z in (.25,.5,.75):
        f=load('closed_'+str(z))
        assert np.max(abs(np.array(f['delta']))/(1+abs(np.array(f['total']))))<1e-11
    v=load('joint1d')
    assert abs(float(v['total'])-load('joint_0.5')['J14'])<2e-8
    q=load('joint14_0.5_40_40')
    assert abs(q['series'][0]-load('joint_0.5')['joint14_leading'])<1e-6
if __name__=='__main__':test_summary();test_moments()
