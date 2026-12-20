"""Analytic hard polynomial, exact endpoint, angle inverse and C projections."""
from v20angpairmatch import *
from v20angpairgpl_eval import K,pair_pole,triple
from v20angpairroot import checks
from v20angpairq import inputs
def scaled(a,b):
    return np.max(abs(a-b)/(1+abs(b)))
def test_pair():
    expected=read("v20angpair_check")
    assert max(max(q['scaled'])for q in expected)<1.e-6
    angle=checks()
    assert max(q['scaled_error']for q in angle)<1.e-11
    assert max(q['energy_error']for q in angle)<1.e-10
    v=inputs(5,407);e=v[:,:5].T+.1
    c=np.cos(np.pi*v[:,5]);u=0*c
    for p in [1,0,3]:
        axis=raw(p,e,u,c)
        limit=(raw(p,e,u+1.e-12,c)+raw(p,e,u+1.e-12,-c))/2
        assert scaled(limit,axis)<2.e-8
        assert scaled(raw(p,e,u,c,speed=True),axis)<1.e-9
    for z in ('C','0.50'):
        ref=read('v20angtri_assemble')['points'][z]
        exact=read('v20angpairgpl_check')[z]
        assert scaled(np.array(ref['triple']),triple(z))<1.e-8
        assert scaled(np.array(ref['pair_pole_by_difference']),pair_pole(z))<1.e-9
        assert scaled(np.array(exact['K']),K(z))<1.e-12
        assert scaled(np.array(ref['known_residual_shift']),np.array(exact['sum']))<1.e-8
    assert scaled(weighted_block('C',4),weighted_block(.5,4,2))<1.e-8
    tested=summarize()['SU3_nf5']
    assert abs(tested['pair_pole']['mean']-tested['pole_reference'])<tested['pair_pole']['sample_sd']
    assert tested['H5_minus_B']['sample_sd']<tested['pair_finite']['sample_sd']
    print('pair face, K, endpoint and post-measurement checks passed')
if __name__=='__main__':test_pair()
