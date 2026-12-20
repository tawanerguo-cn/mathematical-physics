"""Exact D-dimensional transverse spectral projection of SL, SR and T1,T2,T3,
both primary emitters and all interferences. Bare CDR, PP only, covariant cut.
"""
import cdrq5 as q
from phase_mom3 import ROOT,F,lru_cache
from flint import fmpq_mpoly_ctx
from collections import defaultdict
from math import prod
import sympy as sy,json
D=sy.Symbol('D');h=sy.Symbol('h')
C=fmpq_mpoly_ctx.get(('a','b','c','u','v','d'))
a,b,c,u,v,d=C.gens()
s=[a,b,c];x=[a+b,a+c,b+c];dif=[u,v,d]
zero=C.constant(0)
# edge order ab, ac, bc; for vertices i,j the index is i+j-1
G=[[x[i]*x[j]-2*sum(s)*s[i+j-1] if i!=j else x[i]**2 for j in range(3)] for i in range(3)]
@lru_cache(None)
def wick(ex):
    if sum(ex)==0:return C.constant(1)
    if sum(ex)%2:return zero
    i=next(i for i in range(3) if ex[i]);r=list(ex);r[i]-=1
    w=zero
    for j in range(3):
        if r[j]:
            t=r.copy();t[j]-=1
            w+=G[i][j]*r[j]*wick(tuple(t))
    return w
def moment(n):
    return prod(h+i for i in range(n)) if n>=0 else 1/prod(h-i for i in range(1,1-n))
def spec(side=1,k=1):
    # L rest, mass 1, hard probes k*(1,n), k*(1,side*n).
    y=2*k*k*(1-side)
    args=[C.constant(y)]+[k*(m-t) for m,t in zip(x,dif)]+[k*(m-side*t) for m,t in zip(x,dif)]+s
    P=defaultdict(lambda:zero)
    for den,p,l,w in q.blocks():
        if den.count(28)!=2:continue
        assert all(i in (12,20,24,28,29,30) for i in den)
        r=tuple(den.count(i) for i in [12,20,24])
        assert sum(r)==2
        for m,t in w.compose(*args).terms():
            n=sum(m[3:])
            if n%2:continue
            P[l,r,p,n]+=t*a**m[0]*b**m[1]*c**m[2]*wick(m[3:])
    out=[0,0]
    for (l,r,p,n),w in P.items():
        norm=prod(D-1+i for i in range(0,n,2))
        for m,t in w.terms():
            ix=tuple(int(e-i) for e,i in zip(m[:3],r))
            v=prod(moment(i) for i in ix)
            deg=sum(ix)
            v*=sy.S.One/prod(3*h+i for i in range(deg)) if deg>=0 else prod(3*h-i for i in range(1,1-deg))
            out[l]+=sy.Rational(int(t.p),int(t.q))*D**int(p)*v/norm
    # restore 1/4 in cdrq5.weights, divide by primary spin sum times (1+2k)^2
    S=1+4*k+y
    HW=8*(D-2)*((D-3)*(4*k*k-y)+y*(S+1))
    return [sy.factor((v/(4*HW)).subs(D,2*h+2)) for v in out]
def derive():
    u=spec()
    print('FFf, FAf',u,flush=True)
    for side,k in [(-1,1),(1,2),(-1,3)]:
        v=spec(side,k)
        assert u==v,(u,v)
    data=dict(scope='Unsubtracted CDR PP, 55 S and T pairs, all emitters, covariant gluon sum. dPi5 measure, H spin sum has no Born division.',variable='h=1-eps',ratios=list(map(str,u)),tests=['parallel k=1,2','antiparallel k=1,3'])
    (ROOT/'results/cdr_decay5.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':derive()
