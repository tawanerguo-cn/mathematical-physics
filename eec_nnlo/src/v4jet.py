"""PP projected pure-adjoint self-cut. Both sides couple to one off-shell gluon.
Use the full CDR covariance and the c cbar g ghost cut. Includes contact vertex.
"""
from cdr_decay5 import *
import cdrg5 as g
from collections import Counter
def select():
    data=defaultdict(g.zero)
    hist=Counter()
    for tag,wt,den,p,W in g.packed():
        if den.count(28)!=2:continue
        assert den.count(29)+den.count(30)==2
        assert all(i in [12,20,24,28,29,30] for i in den)
        hist[tag,len(den)]+=1
        for i,w in enumerate(wt):
            if w:data[tag,i,den,p]+=w*W
    return {k:v for k,v in data.items() if v},hist
def spec_g(rows,side=1,k=1):
    y=2*k*k*(1-side)
    args=[C.constant(y)]+[k*(m-t) for m,t in zip(x,dif)]+[k*(m-side*t) for m,t in zip(x,dif)]+s
    P=defaultdict(lambda:zero)
    for (tag,l,den,p),w in rows.items():
        r=tuple(den.count(i) for i in [12,20,24])
        for m,t in w.compose(*args).terms():
            n=sum(m[3:])
            if n%2:continue
            P[tag,l,len(den),r,p,n]+=t*a**m[0]*b**m[1]*c**m[2]*wick(m[3:])
    out=defaultdict(lambda:sy.S.Zero)
    for (tag,l,ds,r,p,n),w in P.items():
        norm=prod(D-1+i for i in range(0,n,2))
        for m,t in w.terms():
            ix=tuple(int(e-i) for e,i in zip(m[:3],r))
            v=prod(moment(i) for i in ix)
            deg=sum(ix)
            v*=sy.S.One/prod(3*h+i for i in range(deg)) if deg>=0 else prod(3*h-i for i in range(1,1-deg))
            out[tag,l,ds]+=sy.Rational(int(t.p),int(t.q))*D**int(p)*v/norm
    S=1+4*k+y
    HW=8*(D-2)*((D-3)*(4*k*k-y)+y*(S+1))
    # For PP the 6 permutations are identical after integration.
    # Restore 32 and divide by g.NORM = 3072.
    return {i:sy.factor((v*6*32/(g.NORM*HW)).subs(D,2*h+2)) for i,v in out.items()}
def derive():
    rows,hist=select()
    print(len(rows),hist,flush=True)
    U=spec_g(rows)
    print(U,flush=True)
    for side,k in [(-1,1),(1,2),(-1,3)]:
        T=spec_g(rows,side,k)
        assert T==U,(T,U)
    for i in range(2):
        assert sy.factor(sum(v for j,v in U.items() if j[1]==i))==0
    R=sy.factor(sum(U.values()))
    print(R,flush=True)
    d=dict(scope='Bare CDR PP. Both sides have m345. Includes ghosts and 4g contact. FAA only after integration.',
           variable='h=1-eps',ratio=str(R),counts={str(k):v for k,v in hist.items()},parts={str(k):str(v) for k,v in U.items()},
           tests=['parallel 1,2','antiparallel 1,3'])
    (ROOT/'results/v4jet.json').write_text(json.dumps(d,indent=1)+'\n')
if __name__=='__main__':derive()
