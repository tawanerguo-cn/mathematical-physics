from primary_beta import *
from primary_result import polynomial,residual_required
from primary_local import integrand as local_integrand
from scipy.stats import qmc
def run():
    x=np.arange(9)/8
    weights=np.vstack([np.ones(9),x,x*(8*x-1)/7])/9
    v=qmc.Sobol(8,seed=6679).random_base2(8)
    a=real(v)
    ref=local_integrand(v)
    combo=np.column_stack([a[:,:9]@weights.T,a[:,9:]@weights.T])
    np.testing.assert_allclose(combo,ref,atol=1e-5,rtol=5e-7)
    print('max event discrepancy',np.max(abs(combo-ref)))
    r=np.genfromtxt(ROOT/'results/EEC_CF2Tnf_probes.csv',delimiter=',',names=True)
    for k in range(9):
        c=[0]*9
        for j in range(k,9):c[j]=9*math.comb(8,k)*math.comb(8-k,j-k)*(-1)**(j-k)
        t=polynomial(c)
        np.testing.assert_allclose([t['mean'],t['mc_se']],[r[k]['CF2Tnf_probe'],r[k]['mc_se']],rtol=1e-10)
    assert abs(polynomial([1],color=(3,5))['mean']-40/9*polynomial([1])['mean'])<1e-10
    assert residual_required(.5)['total'] is None
    assert max(abs(r['pull6']))<1.5 and max(abs(r['pull7']))<3
    print('all smooth projections and missing-angle guard passed')
if __name__=='__main__':run()
