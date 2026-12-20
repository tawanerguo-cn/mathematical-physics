"""Quick independent consistency tests; the full loops are optional (--binary)."""
import json, sys
from pathlib import Path
import numpy as np
from mpmath import mp
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'src'))
import v20virt_grid as v
import v20virt_check as k
import v20virt_ct as c

def load(name):return json.loads((root/'results'/name).read_text(encoding='utf-8'))

def test_poles():
    import sympy as s
    t=load('v20virt.json')['terms']
    sy={x:s.Symbol(x) for x in ('F','N','f','H','A','B','Z2','Z3','Z4','hF','hA','hF1','hF2','hA1','hA2')}
    for r in range(5):
        for j in range(6):
            row={key:s.sympify(t[key][r][j],locals=sy) for key in ('soft','collinear','overlap','rv3','rr3','vv','sum_no_catani')}
            assert s.expand(row['rv3']-row['soft']-row['collinear']+row['overlap'])==0
            assert s.expand(row['rv3']+row['rr3']+row['vv']-row['sum_no_catani'])==0
            if r<4:assert row['sum_no_catani']==0
            else:assert not row['sum_no_catani'].has(*[sy[x]for x in ('hF1','hF2','hA1','hA2')])

def test_chart():
    mp.dps=40
    t=np.array([.27,.29,.44]);x=.31
    np.testing.assert_allclose(v.col(*t,x,-2),np.array(k.col(list(map(mp.mpf,t)),mp.mpf(x),mp.e**-2),dtype=float),rtol=2e-13)
    for i in range(6):
        a=np.array([.6]);r=np.array([.58]);phi=np.array([.42]);sm=np.array([3e-6])
        def g(x,y,mode):return v.angular_data(.58,i,x,y,r,phi,mode)
        ev,u=g(a,a,'hard')
        np.testing.assert_allclose(ev.sum(),1.,atol=5e-15)
        if i<5:
            s0,A=g(sm,a,'soft')
            ssl,w=g(sm,a,'hard')
            assert max(abs(v.Rlog(ssl)-s0-4*np.log(sm)))<1e-8
        if i in (0,1,4,5):
            y0,B=g(a,sm,'col')
            scl,u=g(a,sm,'hard')
            assert max(abs(v.Rlog(scl)-y0-2*np.log(sm)))<1e-5
            if i<5:
                o0,C=g(sm,sm,'corner')
                ss,w=g(sm,sm,'hard')
                assert max(abs(v.Rlog(ss)-o0-6*np.log(sm)))<1e-5
                s0,A=g(sm,sm,'soft')
                y0,B=g(sm,sm,'col')
                m=np.log(sm)
                assert np.max(abs(A(m)-C(m,m))/(1+abs(C(m,m))))<2e-5
                assert np.max(abs(B(m)-C(m,m))/(1+abs(C(m,m))))<2e-5

def test_grid():
    d=load('v20virt_check.json')
    assert len(d)==24 and max(abs(q) for row in d if row['scale']==9 for q in row['delta'])<2.2e-6
    for nm in ('4_2','5_3','6_4'):
        d=load('v20virt_0.5_'+nm+'.json')
        S,C=v.ct(.5)
        np.testing.assert_allclose(S,d['soft'],atol=2e-9,rtol=2e-8)
        np.testing.assert_allclose(C,d['collinear'],atol=2e-9,rtol=2e-8)
        np.testing.assert_allclose(np.sum(d['raw'],axis=0)-S-C,d['result'],atol=2e-9,rtol=2e-8)
    for row in load('v20virt_fff.json'):
        np.testing.assert_allclose(sum(row['cells'])-row['ct'],row['four'],atol=1e-9)
        if row['n']==24:assert abs(row['four']-row['target'])<.008
    np.testing.assert_allclose(v.soft_universal(),np.array(c.soft_constants(32),dtype=float),rtol=2e-11)
    h=np.array([.24,.61,.08]);a=np.array([.18,.13,.87]);b=1-a-h
    x=c.closed(h,a,b)
    assert np.max(abs(x-v.col_ct(h,a,b,60))/(1+abs(x)))<1e-7

def test_binary():
    from v20virt_fff import build
    kernel=build()
    for i in [0,2,4,5]:
        a=np.array([.3,.4,.8])
        ev,u=v.angular_data(.58,i,a,a,a,a,'hard')
        exact=v.run(ev,True);fast=v.run(ev)
        np.testing.assert_allclose(fast,exact,rtol=1e-8)
        np.testing.assert_allclose(kernel(ev),exact[...,5],rtol=2e-12)

def test_analytic():
    import v20virt_gpl as g
    import v20virt_c as m
    from flint import arb,ctx
    with ctx.workdps(45):
        geo=g.enclose('.5',17)
        chk=load('v20virt_gpl.json')['checks'][1]
        for x,y in zip(geo.flat,chk['soft']+chk['collinear']):assert x.overlaps(arb(y))
        h=load('v20virt_moment.json')['moments']['C']['sum']
        assert arb(h[5]).contains((4*arb.pi()**2-33)*520/81)
    for mode in (False,True,'pair'):
        r=1.e-5
        n=np.array([[.38,.43,r,r,.24],[.38,.43,r,r,.74]])
        _,A,B,C,lh,la,lb,lc=m.unit(n,lambda s:0*s,True,mode)
        np.testing.assert_allclose(A,C,atol=.3,rtol=.05)
        np.testing.assert_allclose(B,C,atol=.3,rtol=.05)
        assert np.max(abs(lh-lc))<.04
        assert np.max(abs(la-lc))<.04
        assert np.max(abs(lb-lc))<.04
    for nm in ['8','8_scaled','8_pair','10','10_scaled']:
        row=load('v20virt_c_'+nm+'.json')
        np.testing.assert_allclose(np.array(row['rows'])@m.W,row['SU3nf5']['rows'])
        np.testing.assert_allclose(m.debit(),row['debit'])
    assert max(abs(x['quad']-x['extended'])for x in load('v20virt_c_peak.json'))<1e-7

if __name__=='__main__':
    test_poles()
    test_chart()
    test_grid()
    test_analytic()
    if '--binary' in sys.argv:test_binary()
    print('OK v20virt')
