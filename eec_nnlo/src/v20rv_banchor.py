"""Box Mellin moments and their two right-pole series."""
from v20rv_brec import factors,basis
from v20rv_fuchs import C,Mat,half,ctx,B
from flint import acb_poly as P
from v20rv_table import read,root,Q
from v18frobenius import series,binom
from collections import defaultdict
from functools import lru_cache
import gzip,json
from math import prod,comb
import time

@lru_cache(None)
def exact():
    with gzip.open(root/'results/v20rv_box.json.gz','rt',encoding='utf-8')as f:T=json.load(f)
    return T
def get(p,b):
    return P([P(a)(b).mid()for a in p])
@lru_cache(None)
def prepare():
    def convert(seq):
        n=max((i for i,j,t in seq),default=-1)
        m=max((j for i,j,t in seq),default=-1)
        out=[[0]*(m+1)for _ in range(n+1)]
        for i,j,t in seq:out[i][j]=Q(t)
        return out
    T=exact()
    num={(basis.index(tuple(z)),k,c):convert(p)for z,k,c,p in T['num']}
    den=convert(T['den'])
    def ep(f):return convert([(int(a),int(b),v)for (a,b),v in f.terms()])
    rec=[(ep(d),list(map(ep,row)))for d,row in factors()]
    return den,num,rec
def params(b):
    den,num,rec=prepare()
    return get(den,b),{k:get(p,b)for k,p in num.items()},[(get(d,b),[get(p,b)for p in row])for d,row in rec]

def primitive(X,Y,B0,E,N,twice=False):
    # integral weight u^(X-1) (1-u)^(Y-1) j_E^i, i=1 (and 2).
    j0=series(C(1),E,1+B0+E,N)*(1/(E+B0))
    p=series(C(1),E,1-B0,N)*(1/B0)
    q=B(E+B0,-B0)*binom(-E-B0,N)
    # j_E(1-t)=1/B0 * 2F1(1,E;1-B0;t) + t^B0 * coeff * (1-t)^(-B0-E)
    def integral(a,g):
        return half**a*sum(u*half**i/(a+i)for i,u in zip(range(N),g))
    left=binom(Y-1,N);right=binom(X-1,N)
    A=integral(X,left*j0)+integral(Y,right*p)+integral(Y+B0,right*q)
    if not twice:return A
    D=integral(X,left*j0*j0)+integral(Y,right*p*p)+2*integral(Y+B0,right*p*q)+integral(Y+2*B0,right*q*q)
    return A,D

def bases(b,s,N):
    D=5*b;K=-6-3*b;B0=b-1
    X=s+2;Y=2-b;alpha=D-s;beta=K+s
    if s==D:raise ValueError('use anchors for pole data')
    j=primitive(X,Y,B0,alpha,N)
    k,kk=primitive(X,Y,B0,beta,N,True)
    # polarized product from direct endpoint expansions
    def pqr(E):
        a=series(C(1),E,1+B0+E,N)*(1/(E+B0))
        p=series(C(1),E,1-B0,N)*(1/B0)
        q=B(E+B0,-B0)*binom(-E-B0,N)
        return a,p,q
    w,p,q=pqr(alpha);v,r,t=pqr(beta)
    def piece(a,g):
        return half**a*sum(u*half**i/(a+i)for i,u in zip(range(N),g))
    right=binom(X-1,N)
    jk=(piece(X,binom(Y-1,N)*w*v)+piece(Y,right*p*r)+piece(Y+B0,right*(q*r+p*t))+piece(Y+2*B0,right*q*t))
    c=s.gamma()*beta.gamma()*alpha.gamma()*(s+4).rgamma()
    return [u*c for u in (B(X,Y),j,k,jk,kk)]

def anchors(b,N):
    D=5*b;K=-6-3*b;B0=b-1
    X=D+2;Y=2-b
    k,kk=primitive(X,Y,B0,K+D,N,True)
    c=D.gamma()*(K+D).gamma()*(D+4).rgamma()
    yield D,[u*c for u in (B(X,Y),B(X,Y)/B0,k,k/B0,kk)]
    s=D+B0
    c=s.gamma()*(K+s).gamma()*(-B0).gamma()*(s+4).rgamma()
    j=primitive(s+2,Y+B0,B0,s+K,N)
    yield s,[u*c for u in (0,1/(s+2),0,j,0)]
def residues(b,rec,N):
    for t,start in anchors(b,N):
        v=[x.mid()for x in start]
        for n in range(N):
            s=t+n
            yield n,s,v
            v=[(sum(w(s)*a for w,a in zip(row,v))/den(s)).mid()for den,row in rec]
def poles(b):
    return [4*b+n for n in range(-9,16)]+[3*b+n for n in range(1,7)]+[3*b+C(n)/2 for n in [-1,1,3,5]]

if __name__=='__main__':
    ctx.prec=300
    b=C('.018')
    den,num,rec=params(b)
    print(den.degree(),max(p.degree() for p in num.values()))
    for j in range(5):
        sel=[p for (i,k,c),p in num.items()if i==j]
        m=max(p.degree()for p in sel)
        roots=[i for i,v in enumerate(poles(b))if any(float(abs(p(v)))>1e-18 for p in sel)]
        print(j,m,roots,flush=True)
    s=C('.5','.3')
    x=bases(b,s,140);y=bases(b,s+1,140)
    print('rec',[(sum(p(s)*v for p,v in zip(row,x))/d(s)/t-1).str(10)for (d,row),t in zip(rec,y)])

