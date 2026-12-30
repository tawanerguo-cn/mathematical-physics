"""Raw Euler geometry and convergent grouped binomial expansion of its moments.

Fix x1=1 for every row with a total mass. Use the common Newton fan of
positive polynomials for arbitrary multiplicities of the S denominators.
"""
import sys,time,json
from math import factorial,prod
from collections import defaultdict,Counter
from functools import lru_cache
import numpy as np
from flint import fmpz_mat,fmpq_mpoly_ctx,fmpq_poly as Poly,fmpq as Q
from v20rfthirteen import cases,results,emit,ang,degree,ring,plus,subset
from v20rfthirteen_children import children,ticket
from v20jetr import make
from v20fan import rays
from v20sector import Pull
from v20jetsch import gamma,tensors
from v20raycalc import pref
import sympy as sy

def coords(p):return (0,2,3,4)+tuple(j+7 for j in p)

@lru_cache(None)
def geometry(p,masks):
    a=coords(p)
    C=fmpq_mpoly_ctx.get(tuple(f't{j}'for j in a)+('b',))
    def project(P):
        M=C.from_dict({tuple(int(e[j]) for j in a)+(0,):c for e,c in P.terms()})
        assert len(M)==len(P)
        return M
    x=ring().gens()[:4]
    U,F,_=make((13,15),p)
    B=[project(t)for t in (U,F,sum(x),*(sum(x[j]for j in range(4)if i>>j&1)for i in masks))]
    assert all(c>0 for f in B for _,c in f.terms())
    V=rays(B)
    val=np.stack([(V@np.array([tuple(map(int,e[:-1]))for e,c in f.terms()]).T).min(1)for f in B],axis=1)
    lin=(4,1,1)+(0,)*(len(a)-3)
    slope=V@np.array(lin)+val[:,:3]@np.array([-3,2,-8])
    reg=val[:,0]-val[:,1]+2*val[:,2]-V[:,0]
    return V,val,slope,reg,B

def energy(key,X,D):
    I,p,J=key;a=len(I)-sum(D)
    e=list(X)+[0]*8
    for i,k in enumerate(D):
        l,r=ang[i];e[l]-=k;e[r]-=k
        if k<0:e[7+i]=-k-1
    e[0]+=4-a;e[1]+=4-a
    return tuple(e[j]+1 for j in coords(p))
def projected(P,a):
    # Unlike a homogeneous denominator, the derivatives of U,F can mix grades.
    vals=defaultdict(Q)
    for e,c in P.terms():vals[tuple(int(e[j])for j in a)]+=c
    return [(e,c)for e,c in vals.items()if c]
@lru_cache(None)
def tensors0(I,p,D):
    return tuple((u,f,projected(P,coords(p)),w)for u,f,P,w in tensors(I,p,D))
def audit_group(key,raw,mesh=False):
    I,p,J=key;M=tuple(sorted(set(J)))
    V,val,s,reg,P=geometry(p,M)
    W=np.flatnonzero(s==0)
    row=dict(I=I,p=p,J=J,count={c:len(Y)for c,Y in raw.items()},rays=len(V),slope0=len(W))
    if mesh:
        fan=Pull(V,P);row['cones']=len(fan)
    if not len(W):return row
    U=V[W];L=val[W];g=np.array([-J.count(k)for k in M],dtype=np.int64)
    @lru_cache(None)
    def bound(D):
        R=[]
        for u,f,T,_ in tensors0(I,p,D):
            if T:R.append(u*L[:,0]+f*L[:,1]+(U@np.array([r for r,_ in T]).T).min(1))
        return np.min(R,axis=0)+L[:,3:]@g
    checks={}
    for c,data in raw.items():
        X0={(X,D)for j,X,D,r,idx in data}
        A=np.min([U@np.array(energy(key,X,D))+bound(D)+L[:,2]*(-5+degree(I,J,X))for X,D in X0],axis=0)
        for t in range(len(W)):
            k=int(W[t])
            if int(A[t])<=0:checks.setdefault(k,dict(ray=V[k].tolist(),rho=int(reg[k]),low={} ))['low'][c]=int(A[t])
    if checks:row['resonance']=list(checks.values())
    return row
def audit_all():
    tab={}
    for i,(k,raw) in enumerate(cases()):
        tab[str(i)]=audit_group(k,raw,True)
    for tag in ('S','J','direct'):
        for _,k,raw in children(tag):tab[ticket(tag,k)]=audit_group(k,raw,True)
    report=dict(groups=len(tab),rays=sum(r['rays']for r in tab.values()),cones=sum(r['cones']for r in tab.values()),
                unshifted=[i for i,r in tab.items()if 'resonance'in r],rows=tab)
    print({k:v for k,v in report.items()if k!='rows'})
    emit(results/'v20rfthirteen_fan.json',report)

def nth(N):
    """Yield the same units at arbitrary angular index N, from the trace generator."""
    from v20rfour import generate
    from v20rfthirteen import MASKS
    for i,(I,J,A) in enumerate(generate(N,groups=MASKS)):
        ready=defaultdict(lambda:defaultdict(list))
        for c,m,x,d,j,k in A:
            p=subset(I,d)
            if p is not None:ready[p][c].append((m,tuple(x),tuple(d),Q(j,k),i))
        for p,G in sorted(ready.items()):yield (I,p,J),G

def grouped(key,data):
    I,p,J=key;M=tuple(sorted(set(J)))
    groups=defaultdict(lambda:defaultdict(Poly))
    for j,X,D,v,idx in data:
        a=len(I)-sum(D)
        E=energy(key,X,D)
        ga=gamma(a)if a>=1 else lower_gamma(a,len(E)+1)
        b=Poly([0]*j+[v/prod(factorial(-D[i]-1)for i in p)])*ga
        for u,f,T,w in tensors0(I,p,D):
            m=(u,f,-5+degree(I,J,X))+tuple(-J.count(j)for j in M)
            for h,r in T:groups[m][plus(E,h)]+=b*w*r
    return {m:{e:q for e,q in t.items()if q}for m,t in groups.items()}
def lower_gamma(a,N):
    from flint import fmpq_series as Rat
    t=Rat(gamma(1).coeffs(),prec=N+1)
    for k in range(0,a-1,-1):t/=Rat([k-2,-2],prec=N+1)
    return Poly(t.coeffs())

def kernel(B,m,lmax):
    # [tau^l] prod (1 - tau B_i)^(m_i + b alpha_i)
    # Coefficients are multivariate rational polynomials, including the last variable b.
    C=B[0].context()
    Q0=C.constant(1)
    slope=(-3,2,-8)+(0,)*(len(m)-3)
    z=[u+h*C.gens()[-1]for u,h in zip(m,slope)]
    out=[Q0]+[C.constant(0)for _ in range(lmax)]
    for i,t in enumerate(B):
        L=[Q0]
        for l in range(1,lmax+1):L.append(-L[-1]*(z[i]-l+1)*t/l)
        out=[sum((out[l-q]*L[q]for q in range(l+1)),C.constant(0))for l in range(lmax+1)]
    return out
def terms(key,data,lmax=0):
    """Yield the rational weight for each total binomial degree l and Laurent index.
    The gamma quotient and a common exponential are restored by partial().
    """
    from flint import fmpq_series as Rat
    I,p,J=key;M=tuple(sorted(set(J)))
    V,W,S,reg,P=geometry(p,M);d=V.shape[1]
    C=P[0].context()
    masses=[sum(q for _,q in U.terms())for U in P]
    @lru_cache(None)
    def denom(x,s):
        if x:return Rat([0,1],prec=d+2)/Rat([x,s],prec=d+2)
        if not s:raise ArithmeticError('zero shift requires retaining rho')
        return Rat([Q(1,s)],prec=d+2)
    out=[Rat([],prec=d+2)for _ in range(lmax+1)]
    G=grouped(key,data)
    for cone in Pull(V,P).cones():
        t=list(cone);R=V[t];val=W[t];s=S[t]
        det=abs(int(fmpz_mat(R.tolist()).det()))
        assert det
        B=[]
        for j,F in enumerate(P):
            y={tuple(map(int,R@np.array(list(map(int,e[:-1])))-val[:,j]))+(0,):w for e,w in F.terms()}
            T=C.from_dict(y)
            assert T[(0,)*(d+1)]>0
            B.append(1-T/masses[j])
        for m,A in G.items():
            if not A:continue
            base=val@np.array(m)
            coeff=det*prod(h**k for h,k in zip(masses,m))
            offsets=[(R@np.array(e)+base,Rat(a.coeffs(),prec=d+2)*coeff)for e,a in A.items()]
            for l,U in enumerate(kernel(B,m,lmax)):
                for y,z in U.terms():
                    k=int(y[-1])
                    if k>d+1:continue
                    fac=Rat([0]*k+[z],prec=d+2)
                    shift=np.array(list(map(int,y[:-1])))
                    for r,a in offsets:
                        w=fac*a
                        for x,u in zip(r+shift,s):
                            w*=denom(int(x),int(u))
                            if not w:break
                        out[l]+=w
    g=-3*sy.log(int(masses[0]))+2*sy.log(int(masses[1]))-8*sy.log(int(masses[2]))
    return out,g

def partial(key,data,lmax):
    d=len(coords(key[1]))
    T,g=terms(key,data,lmax)
    a=sum(T)
    F=pref(d+1)
    U=[sy.expand(sum(F[j]*g**(i-j)/factorial(i-j)for j in range(i+1)))for i in range(d+2)]
    return {j-d-1:sy.expand(sum(sy.Rational(str(a[i]))*U[j-i]for i in range(j+1)))for j in range(d+2)}
if __name__=='__main__':audit_all()

