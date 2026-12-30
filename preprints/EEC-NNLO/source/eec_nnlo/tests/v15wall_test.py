from v15wall import *
from v14wall_sector import scaled
import v15wall_moment as m
from mpmath import mp
def check():
    data=json.loads((root/'results/v15wall.json').read_text())
    for z,t in data['points'].items():
        assert t['v14hi']<1e-12 and t['scaled_change']<1.5e-11
        assert max(t['v14sector'])<1e-9
        if z in ['0.01','0.5','0.9']:
            assert scaled(analytic(float(z),t['orders'][0]),np.array(t['high']))<1e-11
    assert len(data['points'])==9
    # Recurrence against independently expanded beta moments
    mp.dps=45
    for key in set(k for chart in charts for k in chart):
        p,r,s=key
        for k in (0,2,9):
            f=lambda u:mp.gamma(max(1,p)+r*u)*mp.gamma(1+s*u)/mp.gamma(1+p+(r+s)*u)/(r if p==0 else 1)
            def g(u):
                v=f(u)
                for j in range(k):v*= (p+r*u+j)/(1+p+(r+s)*u+j)
                return v
            expected=np.array(mp.taylor(g,0,4),float)
            assert scaled(weights(12,key)@nodes(12)**k,expected)<2e-12
    # Exact covering of positive orthant. Integer column sums give normalized volume.
    from fractions import Fraction
    from collections import defaultdict
    from math import prod
    sums=defaultdict(Fraction)
    for E,h,r,V in m.charts():
        w=abs(round(np.linalg.det(V)))
        assert w==1
        sums[tuple(E.ravel()),h,r]+=Fraction(w,int(prod(V.sum(axis=0))))
    assert len(sums)==12 and all(v==1 for v in sums.values())
    row=json.loads((root/'results/v15wall_moment.json').read_text())
    v=np.array(row['n26'])
    from v15wall_exact import run
    assert scaled(np.array(run(),float),v[:,:2])<1e-13
    assert abs(v[0,0]-7/9)<1e-12 and abs(v[0,0]+v[1,0]-(8*pi*pi/3-22))<1e-12
    assert abs(v[1,0]-3*v[2,1])<1e-12
    assert row['change']<2e-11 and row['v14'][-1]['scaled']<1.1e-4
    assert scaled(m.evaluate(12),v)<1e-5
    print('v15wall analytic finite series, Jacobi moments, exact cone cover and 2z(1-z) passed')
if __name__=='__main__':check()
