"""Crossed masses (13,14,15^k) for the NNLO forward K3q;4.
The recoil-pair system of v20jettwin is unchanged on S=1. Integer
numerator homogeneity changes the rotational moments by C^(-k).
"""
from collections import defaultdict
from math import comb
from functools import lru_cache
from time import perf_counter
import json
from flint import fmpq_mpoly_ctx as Ctx, fmpq as Q
import sympy as s
from v20input import results
from v20jet4 import series
from v20jettwin_rational import Sphere, trim, cancel
from v20jettwin_fraction import Beam
from v20jettwin_reduce import Reduce
from v20jettwin_exact import periods, expgen, mult, transport as sphere_periods
from v20jettwin_106exact import transport as beam_periods

@lru_cache(None)
def inputs():
    return {idx:(I,J,T) for idx,(I,J,T) in enumerate(series())
            if idx in (105,106,108,109,110)}

def geo(X,D,k):
    a,g,j,h,l=D
    z=k-1-sum(D)
    m=(1+X[0]-z-a-g,1+X[1]-z-j-h,X[2]-a-j-l,X[3]-g-h-l)
    assert min(m)>=0 and m[2]+m[3]<=3
    return z,m

def raw(index,c):
    I,J,T=inputs()[index]
    assert I[:2]==[13,14] and J in ([],[13])
    k=I.count(15)
    ns=3+len(J)
    ring=Ctx.get(('x','r','q','p','d','U','V','b'))
    x,r,q,p,d,U,V,b=ring.gens()
    C=(1+x)*(q*x+r)
    G=4*q*(1-q)
    P=x*q*(x+r)
    R=r*(1+q*x)
    W=q*x*(1-r)
    Z=x*r*(1-q)
    E=P*U+R*V+W
    L=E-2*q*(x+r)*(1+x)*U
    M=E-2*(1+q*x)*(q*x+r)*V
    a=1-2*p
    h=1-2*d
    f=2*q-1
    mean=E*G-a*(L-f*M)-h*(M-f*L)
    var=(G-a**2-h**2+2*f*a*h)*(G*E**2-L**2-M**2+2*f*L*M)
    A=2*G*x*(q*x+r)*p
    B=2*G*r*(1+x)*d
    nbar=C*2*G-A-B-mean
    def nsolve(m):
        u,v,i,j=m
        H=ring.constant(0)
        if i>=2:H+=comb(i,2)*mean**(i-2)*nbar**j
        if j>=2:H+=comb(j,2)*mean**i*nbar**(j-2)
        if i*j:H-=i*j*mean**(i-1)*nbar**(j-1)
        return A**u*B**v*(mean**i*nbar**j*(1+2*b)+var*H)
    @lru_cache(None)
    def pre(D):
        u,v,i,j,l=D
        w=k-1-sum(D)
        assert min(u,v+1,i+1,j+1,l+2,u+v+1,i+j+1,w)>=0
        return U**u*(1-U)**(v+1)*V**(i+1)*(1-V)**(j+1)*P**(u+v+1)*R**(i+j+1)*W**(l+2)*Z**w
    terms=defaultdict(lambda:ring.constant(0))
    for color,j,X,D,t,g in T:
        if color!=c:continue
        z,m=geo(X,D,k)
        assert sum(m)==ns
        terms[m]+=pre(tuple(D))*Q(t,g)*b**j
    return sum((nsolve(m)*v for m,v in terms.items()),ring.constant(0))

def canon(index,c,cap):
    I,J,_=inputs()[index]
    k0=I.count(15)
    U=Beam(cap) if J else Sphere(cap)
    ns=3+len(J)
    b=U.b
    Ctx4=Ctx.get(('x','r','q','b'))
    x,r,q,s0=Ctx4.gens()
    C=(1+x)*(q*x+r)
    H=(x+r)*(1+q*x)
    def pol(v,k=0):
        return Ctx4.from_dict({(0,0,int(k),i):a for i,a in enumerate(v.coeffs()) if a})
    @lru_cache(None)
    def beam(p,d):
        out=defaultdict(lambda:Ctx4.constant(0))
        if J:
            for g,k,t,v in U.beam(p,d):
                out[g]+=pol(v,k)*(q*x+r)**t*r**(5-t)
        else:
            for k,g,v in U.gauss(7,p,d):
                out[g]+=pol(v,k)
        return out
    @lru_cache(None)
    def basis(p,d,i,j):
        out={}
        for g,w in beam(p,d).items():
            for l,k,t in U.avg(i,j):
                v=t/((1+2*b)*8**ns)
                out[g,l,k]=trim(w*pol(v),cap)
        return out
    groups=defaultdict(dict)
    z=raw(index,c)
    for (i,j,k,p,d,u,v,m),num in z.terms():groups[p,d,u,v][i,j,k,m]=num
    out=defaultdict(lambda:Ctx4.constant(0))
    for key,P in groups.items():
        V=Ctx4.from_dict(P)
        for h,v in basis(*key).items():out[h]+=V*v
    for g in range(4 if J else 2):
        for l in range(3):
            W={k:trim(v,cap)for (j,m,k),v in out.items()if j==g and m==l and v}
            if not W:continue
            h=max(W)
            poly=sum(v*C**k*H**(h-k)for k,v in W.items())
            if not poly:continue
            a=-(ns+1+k0)-int(l==2)
            t=-(1+h)+int(l!=0)
            P=[-2-int(l==1),a,a,t,t,-5 if J else 0,-2-int(l==1),0,0,-ns-3,-ns-int(l==1),0]
            if (P[6]+P[10])%2:poly=-poly
            for i,d in enumerate([x,1+x,q*x+r,x+r,1+q*x,r,r-1,r-q,None,q,q-1,q+1]):
                if d is not None:poly,P[i]=cancel(poly,P[i],d)
            P[9]+=P[2]+P[4]
            key=(c,0,3*g+l) if J else (c,g,l)
            yield key,P,[(tuple(map(int,m)),v)for m,v in poly.terms()]

def ladder(index,c=4,log=False):
    I,J,_=inputs()[index]
    cap=6+len(J)
    R=Reduce(cap,106 if J else 105)
    size=R.Y[-1][0].nrows()
    tic=perf_counter()
    rows=list(canon(index,c,cap))
    result=[]
    for m in range(3):
        if log:print(index,c,m,len(rows),sum(len(v[2])for v in rows),round(perf_counter()-tic,2),flush=True)
        H=R.process(m,rows)
        if m==1:H=R.project(H)
        if m<2:
            rows=R.pack_level(m+1,H)
        else:
            for (a,g,k),T in sorted(H.items()):
                assert g==0 and set(T)=={()}
                v=T[()]
                if R.nonzero(v):result.append([a,k//size,k%size,list(map(str,v.coeffs()))])
    R.rec.cache_clear()
    R.partial.cache_clear()
    return dict(cap=cap,rows=result)

@lru_cache(None)
def common(N,beam):
    G=periods(N)
    if beam:
        R=beam_periods(G,N)
        P=expgen(lambda j:-(-1)**j-(-2)**j,N)
    else:
        R=sphere_periods(G,N)
        P=expgen(lambda j:2*(-4)**j-(-1)**j-(-2)**j-(-8)**j,N)
    for a in ((1,2) if beam else (1,2,8)):P=mult(P,[(-a)**j for j in range(N+1)])
    return R,[8*t for t in P]

def answer(index,D):
    I,J,_=inputs()[index]
    N=D['cap']-1
    R,P=common(N,bool(J))
    T=defaultdict(lambda:[s.S.Zero]*(N+1))
    for c,k,l,poly in D['rows']:
        for i,p in enumerate(map(s.Rational,poly)):
            if p:
                for j in range(N+1-i):T[c][j+i]+=p*R[k][j][l]
    B={c:mult(P,v)for c,v in T.items()}
    powers=list(range(1-N,2))
    eps={c:[(-1)**(j%2)*w for j,w in zip(powers,v)] for c,v in B.items()}
    return dict(index=index,I=I,J=J,powers=powers,b=B,epsilon=eps,
                numbers={c:[str(s.N(w,30)) for w in v]for c,v in eps.items()})

def solve(index,c=4):
    start=perf_counter()
    name='v20endFAtwin_%s_%s'%(index,c)
    D=ladder(index,c,True)
    (results/f'{name}_rows.json').write_text(json.dumps(D,separators=(',',':'))+'\n',encoding='utf-8')
    print('reduced',index,c,round(perf_counter()-start,2),flush=True)
    A=answer(index,D)
    (results/f'{name}.json').write_text(json.dumps(A,indent=1,default=str)+'\n',encoding='utf-8')
    print('exact',index,c,A['epsilon'][c],round(perf_counter()-start,2),flush=True)
    return A
if __name__=='__main__':
    import sys
    for i in (map(int,sys.argv[1:]) if len(sys.argv)>1 else (108,110,109)):solve(i)
