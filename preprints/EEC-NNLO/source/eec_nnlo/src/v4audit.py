"""Geometric and exact block checks for the direct Laurent construction."""
from v4moments import *
from v4series import scalar_series
from math import comb
from itertools import islice
def unit(p,R,t):
    return prod(t[i]**R[i][p] for i in range(len(R)))
def evaldirect(R,w,t,h=5):
    ep=1-h
    s=[unit(j,R,t) for j in range(len(t))]
    return determinant(R)*prod(F(p(*s))**(a+ep*b) for p,a,b in w)
def evaluate(cube,t,h=5):
    ep=1-h
    d,A,B,tab=cube
    f=d*prod(x**(a+ep*b) for x,a,b in zip(t,A,B))
    for p,a,b in tab:
        u=sum(v*prod(y**k for y,k in zip(t,e)) for e,v in p.items())
        f*=u**(a+ep*b)
    return f
def audit(R,w):
    C=transform(R,w)
    t=[F(j+1,j+3) for j in range(len(R))]
    # Use rational evaluation, including negative powers in the original coordinates.
    ep=-4;s=[unit(j,R,t) for j in range(len(t))]
    def at(p):return sum(F(c)*prod(a**int(b) for a,b in zip(s,e)) for e,c in p.terms())
    assert evaluate(C,t)==determinant(R)*prod(at(p)**(a+ep*b) for p,a,b in w)
    return C
def complete():
    # One actual bare direct-bubble numerator, one measurement, but all
    # three external charts, both simplex charts and all cones.
    T=next(terms('RVq','Fff'))
    res=[]
    for d,w in T.systems(2,pair=(0,1)):
        a=F(0);hist=Counter()
        for i,R in enumerate(fan(d,w)):
            if i%137==0:c=audit(R,w)
            else:c=transform(R,w)
            a+=F(c[0],prod(sum(map(abs,x)) for x in R))
            hist[sum(x<=0 for x in c[1])]+=1
        assert a==2**d
        print('bubble',i+1,a,hist,flush=True)
        res.append(dict(cones=i+1,boundary_hist=hist,log_volume=str(a)))
    return dict(term=str(T),charts=res)
def paths():
    out={}
    for j,src in enumerate(sources):
        t=next(terms(src))
        d,w=next(t.systems(2))
        u=0;v=[]
        # Start with a ray where the last triangular coordinate vanishes.
        # A deterministic singular orthant is used also for RR, where 1/Gamma(h-1) vanishes.
        for R in islice(fan(d,w),15):
            C=audit(R,w)
            if u==0:
                vals=[{i:str(x) for i,x in P.items()} for l,P in coeffs(C,1,2)]
                v.append(dict(A=C[1],B=C[2],det=C[0],core=vals))
            u+=1
        print(src,u,flush=True)
        out[src]=dict(term=str(t),n=u,blocks=v)
    return out
def repeat():
    # Test the multivariate recurrence at a rational epsilon in a
    # convergent 2-variable cube and at a double-pole corner.
    R=((1,0),(0,1))
    a,b=ctxd(2).gens()
    w=[(a,0,-1),(b,0,-2),(1+a+b,-1,1),(2+a*b,-2,-1)]
    C=transform(R,w)
    for j,(_,row) in enumerate(coeffs(C,1,10)):
        assert row[-2]==sum(F(1,54)*(i+1)*F(2,3)**(j-i)*F(1,3)**i for i in range(j+1))
    return True
if __name__=='__main__':
    assert repeat()
    data=dict(one_term=complete(),all_sources=paths(),recurrence=True)
    (ROOT/'results/v4audit.json').write_text(json.dumps(data,indent=1)+'\n')
