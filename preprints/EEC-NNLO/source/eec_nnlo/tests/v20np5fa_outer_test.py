"""Independent Jacobian and correlated-replica checks for the outer angles."""
import math
import numpy as np
from v20np5fa_kernels import load
from v20np5fa_tune import factor

def test_change_of_variables():
    g=load('transport_edgeraw_0.99_24')['groups'][2]
    assert g['params']==[2.,.8,.5,.25,.5]
    u=np.linspace(.001,.999,97)
    for j,c in enumerate(g['params']):
        if j<4:
            x=c*u/(1+(c-1)*u)
            jac=c/(1+(c-1)*u)**2
        else:
            x=1/(1+((1-u)/u)**c)
            jac=c*x*(1-x)/(u*(1-u))
        assert np.max(abs(factor(j,2,c,x)*jac-1))<1e-12

def test_outer():
    ext=load('outer')
    check=load('checks')
    cov=ext['covariance']
    Z=list(map(str,cov['angles']))
    assert Z==['0.9','0.99']
    assert cov['LC_seeds']==list(range(81610,81618))
    co=np.array([18**i/math.factorial(i)for i in (4,3,2,1,0)])
    LC=[]
    T=np.kron(np.eye(2),np.array([[1,2,4]]))
    for name in ('H5','exchange'):
        C=np.array(cov[name])
        assert np.allclose(C,C.T,rtol=1e-12)
        assert np.linalg.eigvalsh(C).min()>-1e-7
        assert np.allclose(T@C@T.T,0 if name=='exchange'else cov['LC'],atol=1e-6,rtol=1e-10)
    assert np.allclose(T@np.array(check['outer_after_exchange']['H5_covariance'])@T.T,cov['LC'],
                       atol=1e-6,rtol=1e-10)
    for z in Z:
        row=ext[z]
        s=check['points'][z]
        samples=[]
        for i in cov['LC_seeds']:
            b=load('bulk_outermain_%s_16_%d'%(z,i))
            assert b['mode']==[15569,15571,15571]
            if z=='0.99':
                assert b['maps']==[[1]*5,[1]*5,[2,.8,.5,.25,.5]]
            else:
                assert b['maps'] is None
            samples.append(b['total'])
        vals=(np.array(samples)+row['deterministic'])@co
        LC.append(vals)
        assert abs(vals.mean()-row['LC_H5'])<1e-7
        assert abs(vals.std(ddof=1)/math.sqrt(8)-row['LC_se'])<1e-8
        assert abs(row['H5_FFF']+2*row['H5_FFA']+4*row['H5']-row['LC_H5'])<1e-6
        assert abs(np.sum(s['energy_covariance_of_shifted'])-row['LC_se']**2)<1e-4
        assert abs(s['after_exchange']['FAA_total']-s['after_exchange']['shift']-row['total'])<1e-6
        assert abs(s['double_energy']['replacement_LC'][0]-row['LC_H5']-
                   4*s['double_energy']['replacement_FAA_delta'])<1e-6
    assert np.allclose(np.cov(LC)/8,cov['LC'],rtol=1e-11)

if __name__=='__main__':test_change_of_variables();test_outer()
