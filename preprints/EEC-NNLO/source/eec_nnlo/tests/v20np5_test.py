"""Local algebra, independent detector inversions and precision stress checks."""
import argparse
import numpy as np
from v20np5 import read,unit,half_faa
from v20np5_run import summary,TRAIN,TEST,ALTERNATE
from v20np5_check import local_cases,pressure,moment_cases,run

def test_rearrangement():
    assert max(max(v['by_removed'])for v in local_cases())<2.e-11
    d=pressure()
    assert max(d[-1]['axis'])<2.e-7
    assert max(d[-1]['soft'])<2.e-6
    assert np.max(np.abs(np.subtract(d[-1]['daughter_residual'],d[-2]['daughter_residual'])))<2.e-5
    assert max(v['error']for v in moment_cases())<1.e-8

def test_bookkeeping():
    assert not (set(TRAIN)&set(TEST) or set(TEST)&set(ALTERNATE) or set(TRAIN)&set(ALTERNATE))
    for tag in ['pilot','test','alternate']:
        v=read('v20np5_'+tag)
        s=summary(v['replicas'],'rows')
        for k in ('rows','controlled','H5_minus_B'):
            assert np.allclose(v['full'][k]['mean'],s[k]['mean'],rtol=1.e-12)
        assert max(v['peak_change'] for v in v['replicas'])<1.e-5
    a=half_faa();b=half_faa('alternate')
    assert abs(a['pair']-b['pair'])<3*np.hypot(a['stderr'],b['stderr'])
    # This is a known genuine large FFF sample. Do not clip it.
    d=read('v20np5_check')['outlier']
    assert d['normalised_error']<1.e-7
    a=unit(.5,[d['node']],orient=1,wide=True)[0].sum(0)
    assert abs(a[0,1]+16*a[0,0])/2**d['n']>500

def test_local_bulk():
    from v20np5_bulk import event,cweight
    d=read('v20np5_check')
    assert d['conditional']['error']<2.e-7
    for j,row in enumerate(d['bulk']):
        x=row['point']
        assert max(row['C_roundtrip'])<1.e-11
        a=event(j,x,z=-1,orientation=0,ext=1)[0]
        assert np.max(abs(a-cweight(j,x)[0]))<1.e-10
        seq=row['axes']
        for field in ('max_u','max_t'):
            assert seq[2][field]<.1*seq[0][field]
        assert max(map(abs,seq[-1]['all_quad']))<1.e-6
        if j:
            assert abs(seq[-1]['detector12_quad'][2])<1.e-8

def test_orbit_guard():
    from v20np5_bulk import event,quality
    rows=read('v20np5_guard')['cases']
    assert max(a['delta']for a in rows)<1.e-8
    a=next(r for r in rows if r['chart']==1 and r['row'][5]==1.e-7)
    v=event(1,a['row'],which=4,ext=3)[0]
    assert abs(v[4,2]-a['all'][2])<1.e-11
    assert 0<quality()['promoted']<quality()['orbits']

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    if parser.parse_args().full:run()
    test_rearrangement();test_bookkeeping();test_local_bulk();test_orbit_guard()
    print('Pair and fixed-angle bulk checks passed',half_faa())
