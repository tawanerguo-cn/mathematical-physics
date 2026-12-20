"""Dimensionally regulated recoil integration for measured pair 01, R=234.
All masks and monomials refer to v20_RR.  Keep prior disconnected rows separate.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb,prod
from v20input import Q,Ctx,results,getlines,colors
from v18split import components

base=(153,163,598,620,624,629)
overlap=(597,619,623,628)
simple=(112,120,535,574,582)
triple=(151,160,161,165,596,614,618)
groups={'plain':base,'mixed5':simple,'mixed13':triple,'already_in_v18':overlap,'joint':(104,519,560)}
groups['two']=(110,116,531,555)
edges=list(combinations(range(5),2))
def read(ids):
    T={i:(tuple(e),T) for i,(e,T) in enumerate(getlines('RR')) if i in ids}
    assert len(T)==len(ids)
    for i,(e,_) in T.items():
        assert 28 in e and (i in overlap)==(len(components(e))==2)
    return T

def indices(e):
    k=next((i for i in (2,3,4) if (29^(1<<i)) in e),2)
    p=[0,1,k]+[i for i in (2,3,4) if i!=k]
    ix=tuple(edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges)
    return ix,tuple(e.count(1<<i|1<<j) for i,j in (edges[l] for l in ix)),int(29^(1<<k) in e)

# q is a transverse unit vector in 2h dimensions.  P=q.n0, Q=q.n1.
pr=Ctx.get(('w','s','u','v','Z','P','Q'))
w,s,u,v,Z,P,R=pr.gens()
def rays(t,p):
    L=((1-w*s)-((2-w)*s-1)*(1-2*t))/2-p
    return (w*t,L,1-w*t-L)
X=rays(u,P)+rays(v,R)
@lru_cache(None)
def wick(i,j):
    if not i+j:return pr.constant(1)
    if i:
        f=(i-1)*4*u*(1-u)*wick(i-2,j) if i>1 else 0
        if j:f+=j*(2*(u+v-2*u*v-Z))*wick(i-1,j-1)
        return f
    return (j-1)*4*v*(1-v)*wick(0,j-2)
@lru_cache(None)
def polar(n):
    # coefficient of each even azimuthal moment, with 1/(h)_l stripped.
    return [(l,comb(n,2*l)*prod(range(1,2*l,2))*2**l*
             (u*(1-u)*Z*(1-Z))**l*(u+Z-2*u*Z)**(n-2*l))
            for l in range(n//2+1)]
@lru_cache(None)
def tensor(m):
    """Integrate q and conditional v. Return a sparse sum of w,s,u,Z monomials,
    times (1-w)^i (1-s)^j and the indicated h-dependent Wick denominators.
    """
    a,b,c,d,e,f=m
    H=prod(t**l for t,l in zip(X,m))
    out=Counter()
    for (i,j,k,l,z,r,t),coef in H.terms():
        i,j,k,l,z,r,t=map(int,(i,j,k,l,z,r,t))
        if (r+t)%2:continue
        n=(r+t)//2
        for (ii,jj,kk,ll,zz,_,_),g in wick(r,t).terms():
            for L,F in polar(l+int(ll)):
                for (_,_,K,_,D,_,_),q in F.terms():
                    key=i+int(ii),j+int(jj)+n,k+int(kk)+int(K),z+int(zz)+int(D),n,L
                    out[key]+=coef*g*q/2**n
    return [(p,q) for p,q in out.items() if q]
@lru_cache(None)
def project(m,counts):
    # internal denominators 24,20,12 in relabelled order d0,d1,d2.
    g=m[0]-counts[0]
    d0,d1,d2=[m[l]-counts[l] for l in (9,8,7)]
    den=counts[1]
    assert not any(counts[2:7])
    D=defaultdict(lambda:Q(0))
    for (i,j,k,z,r,t),a in tensor(m[1:7]):
        ix=(g+z,sum(m[1:4])-den-z,sum(m[4:7])-z,d0+d1+d2+z,
            i+d1+d2-den,d0+r,k-den,j+d1,d2+r,t,r)
        D[ix]+=a
    return [(p,q) for p,q in D.items() if q]

def compile_rows(T):
    """key = g,A,B,m powers after projecting Z, exponents of (1-y),(1-x),
       triple flag, w,1-w,u,s,1-s powers, two angular orders and b power."""
    out=defaultdict(lambda:Q(0))
    for idx,(e,rows) in T.items():
        ix,counts,flag=indices(e)
        assert set(e)<={3,5,12,13,20,21,24,28,29,30}
        assert 5 not in e or not flag
        for c,f,p,a,d in rows:
            m=tuple(int(p[l])for l in ix)
            for (g,A,B,M,*T1),v in project(m,counts):
                key=(g,A,B,M-e.count(28),-e.count(29)-flag,-e.count(30),flag,*T1)
                out[idx,c,key,f]+=v*Q(a,d)
    return [(idx,c,key,f,v) for (idx,c,key,f),v in out.items() if v]

def coeffs(T,b):
    h=1+b
    @lru_cache(None)
    def mul(i,n):
        v=i*h
        return prod((v+j for j in range(n)),start=Q(1)) if n>=0 else 1/prod(v-j for j in range(1,1-n))
    @lru_cache(None)
    def avg(i,j,p,q):
        return mul(i,p)*mul(j,q)/mul(i+j,p+q)
    @lru_cache(None)
    def norm(i,j,k,p,q,t,r):
        return avg(1,1,p,q)*avg(2,1,i,j)*avg(1,1,k,0)/mul(1,t)/mul(1,r)
    out=defaultdict(lambda:defaultdict(int))
    for idx,c,key,f,v in T:
        g,a,d,m,cy,cx,flag,i,j,k,*tail=key
        r=v*b**f*norm(i,j,k,*tail)
        atom=(i,j,k) if flag else ()
        out[g,a,d,m,cy,cx,atom][idx,c]+=r
    return {k:{c:v for c,v in L.items()if v} for k,L in out.items() if any(L.values())}

if __name__=='__main__':
    from time import perf_counter
    allT=read(sum(groups.values(),()))
    for name,ids in groups.items():
        if name in ('joint','two'):continue
        time=perf_counter()
        table=compile_rows({i:allT[i] for i in ids})
        H=coeffs(table,Q(7,13))
        print(name,len(table),len(H),sorted(set(k[2] for k in H)),
              sorted(set(k[-1] for k in H)),round(perf_counter()-time,3),flush=True)
