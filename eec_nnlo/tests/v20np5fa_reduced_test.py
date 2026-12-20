"""Projection, cap, and low-dimensional assembly invariants for ordered LC."""
import math
from mpmath import mp
import numpy as np
from v20np5fa_kernels import load
from v20np5fa_compact import collect
from v20np5fa_charted import values
from v20np5fa_halfline import moment

def test_archives():
    f=load('raycheck')
    assert f['N5_high_energy_power']==[4,2,2,2,4]
    assert len(f['checks'])==40 and f['max_relative']<1e-11
    assert set(q['nodes']for q in f['checks'])<=set(range(9,13))
    g=load('hardcheck')
    assert sum(len(t['rows'])for t in g['profiles'])==39
    assert max(t['max_scaled_difference']for t in g['profiles'])<1e-11
    assert load('singlecheck')['routes']==sum(v['counts']for v in collect())==110
    assert len(collect())==12
    for key in ('period','period_arc','period_separate'):
        d=load(key)
        assert abs(d['difference'])<5e-12
        v=d['terms'][-1]
        point=lambda x:float(x.split()[0][1:])
        assert abs(sum((-1)**int(i).bit_count()*point(k)for i,k in v['faces'].items())-point(v['K15']))<1e-13
        assert abs(sum((-1)**int(i).bit_count()*k for i,k in d['Gauss80'].items())-point(v['K15']))<5e-12
    assert load('logshape')['max_discrepancy']<1e-20
    assert max(abs(p['error'])for p in load('xray')['checks'])<1e-26

def test_soft():
    h=load('charted')['rows'][-1]
    f=load('tricap_2')['levels'][-1]
    assert abs(h['pole_difference'])<1e-10
    assert abs(h['triple_soft']-f['q'][0])<3e-9
    assert abs(f['g'][0]-2*f['q'][0])<1e-9
    assert abs(f['g'][1]-f['g'][0])<1e-9 and abs(f['q'][1]-f['q'][0])<1e-9
    with mp.workdps(48):
        for p,q in [(mp.mpf('.43'),mp.mpf('1.1')),(mp.mpf('.79'),mp.mpf('.42'))]:
            c=(mp.log(q)-mp.log(p))/2
            I,U,M,J,R=moment(p,q,-c)
            u=values(np.array([float(p)]),np.array([float(mp.log(q))]),False,True)[0][0]
            target=(mp.log1p(p)-mp.zeta(2)*p/(1+p)**2)*I-mp.log(q)*U
            assert abs(u-float(target))<1e-12

def test_pair_moments():
    with mp.workdps(60):
        for t in map(mp.mpf,('.002','.2','1.8','17','150')):
            y=1+2*t
            a=mp.atan(1/mp.sqrt(y))/mp.sqrt(y)
            b=1-y*a;c=mp.mpf(1)/3-y*b
            for k in (0,1):
                def fun(x):
                    g=x*(1-x)
                    u=4*(1-g)**2 if k else 2*x*(1+x**2)
                    return u*t/(1+t-2*g)
                v=mp.quad(fun,[0,1])
                w=t*(9*a+6*b+c if k else 5*a+3*b)/2
                assert abs(v-w)<mp.mpf('1e-48')
        h=load('endpoint')['points']
        assert max(d['max_relative']['154']for d in h.values())<2e-6
        assert all(d['max_relative']['154']<d['max_relative']['48']for d in h.values())

def test_sums():
    d=load('finish')['points'];g=load('reduced')['points']
    for k,v in d.items():
        r=g[k]
        assert abs(r['pole_residual'])<.001
        assert abs(r['subtotal']+v['pairs'][-1]['total']+v['triple']['total']-v['all_except_15'])<1e-8
        assert abs(v['all_except_15']+v['K15_new_samples']-v['LC_new_check'])<1e-8
        assert abs(v['K15_new_samples']-r['mean_masks'][0])<1e-8
        assert abs(v['K15_new_SE']**2-r['covariance_of_mean'][0][0])<1e-8
    p=load('partial_0.5_20_18')
    assert abs(p['before_endpoint_replacement']-d['0.5']['all_except_15'])<1e-8
    q=load('partial_0.375_16_12_22_24')
    assert max(abs(v)for v in q['poles'])<.002
    assert abs(sum((q['before_endpoint_replacement'],q['endpoint_correction']))-q['all_except_raw15'])<1e-9

if __name__=='__main__':
    for fn in (test_archives,test_soft,test_pair_moments,test_sums):fn();print(fn.__name__,'ok')
