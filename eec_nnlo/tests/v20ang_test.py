"""Check all the integrated poles, local trace/flow checks, and a deterministic partial sum."""
from v20ang import read,root,s
from v20angseries import sample,halton,window
import numpy as np
import sys
def main():
    a=read('v20angdirect')
    b=read('v20ang')['series']
    for j in range(4):
        for x,y,w in zip(a['hard'][j],b['hard'][j],b['flags'][j]):
            assert s.expand(s.sympify(x)-s.sympify(y)-s.sympify(w))==0
    for key in ('pair','disjoint','q','g'):
        assert all(not s.sympify(v)for row in a[key][:2]for v in row)
    face=read('v20angface')
    assert len(face)==12
    assert max(max(t['scaled'])for t in face if t['t']==.001)<9e-6
    pts=read('v20angpoints')['points']
    assert len(pts)==10 and 'C' in pts
    for key,t in pts.items():
        assert t['flags_scaled']<2e-9 and t['nlo_change']<2e-9
        assert t['nlo_grid']<.0002 and t['finite_change']<.002
        p=np.asarray(t['pole_nlo'])
        flags=np.asarray(read('v19extend')['points'][key]['values'],float)
        assert np.max(abs(p[:,0]-flags[:,0])/(1+abs(p[:,0])))<2.e-9
        assert np.max(abs(p[:,1]-flags[:,1]-t['less_flags_pole_nlo'])/(1+abs(p[:,1])))<2.e-8
    f=read('v20angverify')
    assert f['images']==70 and f['angular_scaled']<1.e-9 and max(f['C_scaled'])<1.e-7
    d=read('v20angbulk')
    assert abs(d['volume_mean']-1/144)<4*d['volume_se'] and d['volume_se']<5.e-5
    if '--full' in sys.argv:
        from v20angseries import block
        from v20angverify import run
        run()
        for z in ['C','0.50']:
            t=block(z,6)
            ref=np.asarray(read('v20angseries')['points'][z]['6'])
            assert np.max(abs(t-ref)/(1+abs(ref)))<3.e-5
    print('angular hard-polynomial pole differences 20/20 zero, trace, flow and grid diagnostics passed')
if __name__=='__main__':main()
