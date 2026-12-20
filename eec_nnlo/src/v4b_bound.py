"""Power certificate for each gg polynomial monomial and separated spin term."""
from itertools import combinations
from v4b_codegen import regular
from v4b_tree import ROOT
import json

def plus(*V):return tuple(map(sum,zip(*V)))
def mul(m,x):return tuple(m*v for v in x)
def bound(reg=None,pole=None):
    # Exponents H=1-m, r, U=X^2, V=Y^2, (r+U), (r+UV).
    # Case outer 6 uses U=1 in this bound, with an extra harmless factor X.
    polys=[set(tuple(map(int,h)) for q in P for h,c in q.terms()) for P in (regular() if reg is None else reg)]
    cases={}
    for theta,swap in [(i,j) for i in (0,1) for j in (0,1)]:
        # theta=1 outer, theta=0 inner
        i=(1-theta)*(1-swap)
        j=(1-theta)*swap
        pair=[(2,1,0,0,0,0),(1,0,1,i,0,0),(1,0,0,0,0,0),
              (1,1,1,j,0,0),(1,1,0,0,0,0),(0,0,1,theta,0,0)]
        triple=[(0,0,0,0,1-theta,theta),(0,0,0,0,0,0),(1,0,0,0,0,0),(1,0,0,0,1-i,i)]
        # X correlator squared for each choice of q qbar pair
        spin=[(4,2,2,v,0,0) for v in (theta,i,j,j,i,theta)]
        pairs=list(combinations(range(4),2))
        w=(5,2,2,1,0,0)
        def index(l,p):return pairs.index(tuple(sorted((l,p))))
        mins=[99]*6;count=0
        def check(v):
            nonlocal mins,count
            h,a,b,c,p,q=v
            exp=(h,a,b,c,a+b+p+q,a+c+q)
            mins=list(map(min,mins,exp))
            count+=1
            assert min(exp)>=0,(theta,swap,k,v,exp)
        for k,(l,r) in enumerate(pairs):
            u,v=sorted(set(range(4))-{l,r})
            a,b,c,d,e,f=(pair[t] for t in (k,index(l,u),index(l,v),index(r,u),index(r,v),index(u,v)))
            weight=plus(w,mul(-2,triple[l]),mul(-2,triple[r]))
            if pole is None:check(plus(weight,spin[k],mul(-2,f)))
            else:
                for P in pole:
                    for h in {tuple(map(int,p)) for q in P for p,c0 in q.terms()}:
                        check(plus(weight,spin[k],*(mul(x-y,z) for x,y,z in zip(h,[0,1,1,1,1,2],[a,b,c,d,e,f]))))
            for alpha,P in enumerate(polys):
                for h in P:
                    check(plus(weight,*(mul(x-y,z) for x,y,z in zip(h,[0,1,1,1,1,alpha if reg is None else 1],[a,b,c,d,e,f]))))
        cases[str((theta,swap))]=dict(minima=mins,count=count)
    return cases
if __name__=='__main__':
    checks=bound()
    print(checks)
    (ROOT/'results/v4b_bound.json').write_text(json.dumps(checks,indent=2)+'\n')
