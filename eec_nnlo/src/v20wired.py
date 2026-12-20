"""Exact check of a genuine RV angular master and its full beta-series tail.
Origin is (RV 0, Mellin cone 42, source term 0, face term 0).
"""
from v20a3 import *
from flint import fmpq_poly as Poly
from math import comb
import sympy as s
def source():
    j,k,h,B=next(stream3('RV',0))
    assert (j,k,h)==(42,0,0)
    assert B.color==2 and B.a==(4,6,0,4,2) and B.slope[2]==-2
    assert B.mass==(1,1,1,8,2) and B.power==(1,3,-1,7,4)
    assert B.factor[0]==B.factor[1]==0 and B.factor[2]==-240
    assert all(p=={(0,)*5:Q(1)}for p in B.numer)
    K={(0,0,0,0,0):1,(1,0,0,0,0):2,(2,0,0,0,0):1,
       (0,0,0,0,2):1,(1,0,0,0,2):1,(0,0,2,0,0):1,(0,0,0,1,0):1}
    assert B.P[3]==K and B.P[4]=={(0,)*5:1,(0,2,0,0,0):1}
    return B

def direct():
    from sympy.integrals.rationaltools import ratint
    a=s.Symbol('a',positive=True)
    def J(c):
        return (s.Rational(1,4)/(1+c)**4-s.Rational(1,5)/(1+c)**5)/c**2
    f=-s.Rational(160,48*2*6)*(a-1)**3/a*(J(a*a)-J(a*a+a))
    q=ratint(f,a,real=True)
    assert s.cancel(s.diff(q,a)-f)==0
    return s.expand(q.subs(a,2)-q.subs(a,1))

def layers(N):
    x=Poly([0,1]);a=1+x
    def J(B):
        prev=B;last=B-1
        H=[(prev**(j+1)-last**(j+1))/(j+1)for j in range(4)]
        v,w=prev**4,last**4
        M=[B**3,-3*B**2,3*B,Poly([-1])]
        for n in range(N+1):
            v*=B;w*=last
            H=H[1:]+[(v-w)/(n+5)]
            yield sum(t*y for t,y in zip(M,H))
    core=8-a*a
    F=J(core);G=J(core-a)
    y=Q(0);d=Q(0)
    for n,(p,q) in enumerate(zip(F,G)):
        M,r=divmod(p-q,a)
        assert not r
        z=(M*x**3).integral()(1)
        t=z*Q(-160*comb(n+6,6),96*(n+1)*8**(n+7))
        y+=t;d=(d+t)/2
        yield y-d

def bound(N):
    n=N+1
    r=Q(7,8)
    q=r*Q(n+11,n+1)
    if q>=1:return arb('+inf')
    return arb(Q(160,4*6*4*2*16*8**7)*comb(n+10,10)*r**n/(1-q))
def run(N=800):
    import time
    tm=time.time()
    ctx.cap=20;ctx.dps=85
    B=source()
    Z=direct()
    z=arb(str(s.N(Z,77)))
    print('direct',s.N(Z,30),flush=True)
    checks={}
    for k,q in enumerate(layers(N)):
        if k in (0,1,2,3):
            assert jet_e1(B,k).contains(arb(q)) or jet_e1(B,k).overlaps(arb(q))
        if k in (0,1,2,3,10,100,200,400,600,N):
            v=arb(q);b=bound(k)
            assert abs(v-z)<b or not b.is_finite()
            print(k,v.str(16),b.str(4),round(time.time()-tm,2),flush=True)
            checks[k]={'value':v.str(60),'tail':b.str(8),'difference':abs(v-z).str(8)}
    assert bound(N)<arb('1e-23')
    label='[epsilon] contribution to K3q;3, FAA. One Mellin sector and one differentiated term only. Not a physical color.'
    out=dict(scope=label,origin=['RV',0,42,0,0],exact=str(Z),decimal=str(s.N(Z,70)),partial_sums=checks)
    (results/'v20wired.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
