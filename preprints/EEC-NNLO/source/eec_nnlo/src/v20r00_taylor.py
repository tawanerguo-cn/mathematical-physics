"""Normalized Taylor coefficients before logarithmic integration."""
from v20r00_angle import R,b,Q,shift,base,average,fact
from v20r00_chart import groups,flip,setup,Counter,defaultdict,lru_cache,combinations,prod
from v20kernel import family,colors,results,Poly
from v20rvjet_rat import poch
from math import factorial
from operator import add
import time

masks=(3,5,9,6,10,12,7,11,13,14)
def plus(u,v):return tuple(map(add,u,v))
def addto(D,k,z):
    if z:D[k]=D[k]+z if k in D else z

def raw(N,E,limit=0,ids=None,show=False):
    """Merge exchange- and reversal-related rows, preserving the weight."""
    tab=defaultdict(Poly)
    for g,rev,s,l in groups()[N,E]:
        if ids is not None and g not in ids:continue
        f=family('RV',g)
        if limit < -f.e.count(3):continue
        idx=[masks.index(flip(m,s))for m in masks[:6]]
        cnt=[-f.e.count(flip(m,s))for m in masks]
        n=0
        for c,j,S,V,d,w in f.terms():
            if S[0]+cnt[0]>limit:continue
            n+=1
            P=cnt.copy()
            for k,a in zip(idx,S):P[k]+=a
            if rev:V=V[::-1]
            u=len(N)-2-(d-sum(V))//2
            tab[c,tuple(P),V,u]+=Poly([0]*j+[w])
        if show:print('group',g,n,len(tab),time.monotonic(),flush=True)
    return {k:v for k,v in tab.items()if v}

@lru_cache(2000)
def external(P,n,d):
    if not P:return {(0,)*8:1}if not n+d else {}
    m,i=P[-1];out={}
    for a in range(n+1):
        for h in range(d+1):
            v=fact(m,i,0,a,h)
            if not v:continue
            for e,w in external(P[:-1],n-a,d-h).items():
                for p,x in v.items():
                    assert x.v.degree()==0 and x.u.degree()==0
                    addto(out,plus(e,p),w*x.u[0]/x.v[0])
    return {k:v for k,v in out.items()if v}

@lru_cache(1000)
def loop(N,j,n,d):
    """[z^n delta^d] (F-F0)^j, including alpha monomials."""
    if not j:return {(0,)*(8+len(N)):1}if not n+d else {}
    if n+d<j or d>j:return {}
    out={}
    for a in range(n+1):
        for h in range(min(d,1)+1):
            if not h+a:continue
            v=loop(N,j-1,n-a,d-h)
            if not v:continue
            for r,t in combinations(range(len(N)),2):
                alpha=tuple(int(i in (r,t))for i in range(len(N)))
                for e,w in shift(N[r]^N[t],a,h).items():
                    u=e+(0,)*3+alpha
                    for p,x in v.items():addto(out,plus(u,p),x*w)
    return {k:v for k,v in out.items()if v}

@lru_cache(5000)
def angular(N,P,n):
    """[z^n] after angle average, keyed also by increase of u."""
    Q0=tuple((m,i)for m,i in zip(masks[1:],P[1:])if i and m<13)
    pre=[P[0]+2,P[0]+2]+[0]*6
    for m,i in zip(masks[1:],P[1:]):
        if i:
            for q,x in enumerate(base[m]):pre[q]+=i*x
    out={}
    for l in range(n+1):
        for r in range(l+1):
            avg=average(l,2*r)
            for h in range(2*r+1):
                for a in range(n-l+1):
                    X=external(Q0,n-l-a,2*r-h)
                    if not X:continue
                    for j in range(h,a+h+1):
                        Y=loop(N,j,a,h)
                        if not Y:continue
                        for p,w in X.items():
                            u=plus(p,pre)
                            for e,v in Y.items():
                                for m,s in avg.items():
                                    key=plus(plus(u,m+(0,)*3)+(0,)*len(N),e)
                                    addto(out,(j,key),s*(w*v*Q((-1)**j,factorial(j))))
    return {k:v for k,v in out.items()if v}

def taylor(N,E,limit=0,ids=None,show=False):
    data=raw(N,E,limit,ids,show)
    if show:print('raw',len(data),Counter(k[1][0]for k in data),flush=True)
    tab=defaultdict(dict)
    for (c,P,V,u),w in data.items():
        m=P[0]
        H=2*u-len(N)-sum(V)
        for n in range(m,limit+1):
            for (j,key),x in angular(N,P,n-m).items():
                Y=key[:8]+plus(key[8:],V)+(H,-u-j)
                addto(tab[c,n],Y,x*w)
    for k,T in tab.items():
        tab[k]={key:x*poch(-key[-1],-1)*b for key,x in T.items()if x}
    return {k:v for k,v in tab.items()if v}
