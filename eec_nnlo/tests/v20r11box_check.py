"""Cross-check detector normalization, angular reorientation and box ground-state data."""
from v20r11box import ALL,BOX,base,raw,read,write,results,get,Pij,Pol
from v20rvjet_scalar import get as leading
from collections import defaultdict,Counter
from flint import fmpq as Q
from functools import lru_cache
from math import prod
def scalar_check():
    old={(c,k):sum(z*Pol([4,2])**i for i,z in enumerate(q.coeffs())) for c,n,k,q in leading()if n==BOX}
    new={(c,k):q for c,n,r,k,q in get(chains=[BOX])if not r}
    assert old==new
    return len(old)
class Energy:
    def __init__(self,E,P,b):
        assert sum(E)==sum(P)==1
        self.E,self.P,self.b=E,P,b
    @lru_cache(None)
    def eval(self,m,W,Z):
        return prod(q**p for q,p in zip(self.P,m))*prod(x**t/(1-x)**a for x,t,a in zip(self.E,W,Z))
    def direct(self,Y):
        # Independent F=1 moment. Keep d, nu symbolic, use both chain orientations.
        out=defaultdict(Q)
        E,P,b=self.E,self.P,self.b
        for c,N,r,(m,k,W,Z,d,nu,eta),q in Y:
            z=self.eval(m,W,Z)*q(b)
            for j,(a,h) in enumerate(Pij):
                A=sum(P[i]for i,pair in enumerate(Pij)if a in pair)/E[a]
                B=sum(P[i]for i,pair in enumerate(Pij)if h in pair)/E[h]
                pref=Q(1)if r else (2+3*b)*(A+B)-(6+8*b)
                out[c,d,nu,j]+=z*(E[a]*E[h])**2/P[j]*pref
        return out
    def packed(self):
        out=defaultdict(Q)
        for c in ALL:
            for flip in range(2):
                for j in range(3):
                    file=raw(c,flip,j,False)
                    if not file.exists():continue
                    for d,nu,(p,q,f,x,y,r,z,h),v in read(file):
                        assert not h
                        m,W,Z,t=(p,q,f),(x,y,r),(0,0,-z),j
                        if flip:
                            m=(q,p,f);W=(x,r,y);Z=(0,-z,0);t=(1,0,2)[j]
                        a,i=Pij[t]
                        out[c,d,tuple(nu),t]+=self.eval(m,W,Z)*Pol([Q(a)for a in v])(self.b)*self.E[a]*self.E[i]
        return out
def symmetric(f,X,Y):
    out=defaultdict(Q)
    for k,v in f(X).items():out[k]+=v
    for (c,d,nu,j),v in f(Y).items():out[c,d,nu[::-1],2-j]+=v
    return {k:v for k,v in out.items()if v}
def cross():
    old=scalar_check()
    src=list(get(chains=[BOX]))
    from v20rmv_scalar import measure
    counts=Counter()
    for det in range(3):
        T=defaultdict(Pol)
        for c,N,r,key,q in src:
            if r:T[c,key]+=q
            else:
                for h,v in measure(det,key,q):T[c,h]+=v
        for (c,(m,k,W,Z,*_)),q in T.items():
            if q:
                counts[det,tuple(i for i,h in enumerate(m)if i!=det and h<0),int(bool(k)),tuple(i for i,h in enumerate(Z)if h)]+=1
    print('geometries',len(counts),flush=True)
    out=[]
    for E,P,b in [((2,3,5),(3,2,6),Q(1,11)),((5,9,3),(4,2,3),Q(-2,17))]:
        x=tuple(Q(i,sum(E))for i in E);p=tuple(Q(i,sum(P))for i in P)
        X=Energy(x,p,b);Y=Energy(x[::-1],p[::-1],b)
        raw0=symmetric(lambda g:g.direct(src),X,Y)
        packed=symmetric(lambda g:g.packed(),X,Y)
        assert raw0==packed
        print('symmetrized',len(raw0),len(src),flush=True)
        out.append(dict(x=list(map(str,x)),p=list(map(str,p)),b=str(b),equalities=len(raw0)))
    write(results/'v20r11box_check.json',dict(lp_scalar_keys=old,raw=len(src),rational_checks=out,geometries=[[*k,v]for k,v in sorted(counts.items())]))
if __name__=='__main__':cross()


