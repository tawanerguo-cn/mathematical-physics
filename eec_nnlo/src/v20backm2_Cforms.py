"""The nine m=3 central intersections with no active f chord."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backr3_center import centers,expanded,shifts,centpath
from v20backr3_source import Q,P,colors,results,write,read,usage
from v20rvjet_rat import R,b,poch,reg,Series,ctx
from math import comb,prod,factorial as fac
from collections import defaultdict,Counter
from functools import cache,lru_cache
from itertools import product
import time,sys
ctx.cap=max(ctx.cap,22)
IDS=(0,1,2,3,4,5,13,14,15)
@cache
def beta(i,j):return poch(i,1)*poch(j,1)/poch(i+j,2)
@cache
def radial(p,q,k):
    return poch(k-p,-1)*poch(k-q,-1)*poch(p+q-k,1)/(2*(1+b))
@cache
def fr(i,j,x):
    if not j:return R(1)
    return poch(i+x,1)*fac(j-1)/poch(i+j+x,1)

@cache
def mixed(x,y,h,m,n):
    """Reduced simplex alpha^x (1-alpha)^(y+b) (1+alpha z)^(h+b).
    An additional integer beta density represents (alpha z+u)^(h+b).
    """
    if m<0:return ((x,y,h,0,0,R(1)),)
    vals=defaultdict(R)
    for g in range(n+1):
        r=m+g
        for l in range(r+1):
            a=r-l
            u=R(comb(n,g)*comb(r,l)*(-1)**(g+a))/(h+1+l+b)
            vals[x+a,y,h+1+l,a,0]+=u
            j=h+r+1
            vals[0,0,None,j,1]-=u*beta(x+1+j,y+1)
    return tuple((*k,v)for k,v in vals.items()if v)

@cache
def kernel(ix,k,mu):
    G=centers()[ix][0]
    T=dict(zip(G,mu))
    p=sum(v+1 for g,v in T.items()if g&1)
    q=sum(v+1 for g,v in T.items()if g&2)
    assert p and q and all(g&3!=3 for g in G)
    r=radial(p,q,k)
    if ix in (0,1,14,15):
        r*=fr(T[6]+1,T.get(2,-1)+1,p-k)*fr(T[9]+1,T.get(1,-1)+1,q-k)
        return p-k,q-k,((0,0,None,0,0,r),)
    if ix==2:
        r*=beta(T[0]+1+q-k,T[4]+1+p-k)
        return p-k,q-k,((0,0,None,q-k,1,r),)
    if ix in (3,5):
        d,h=p-k,q-k
        x,y=T[0],T[4]+d
        m,n=(T[13],T[5])if ix==3 else(-1,-1)
    else:
        assert ix in (4,13)
        d,h=q-k,p-k
        x,y=T[4],T[0]+d
        m,n=(T[10],T[2])if ix==4 else(-1,-1)
    return d,h,tuple((*v,r*t)for *v,t in mixed(x,y,h,m,n))

@cache
def reduce_angle(d,e,f,p):
    """P=D/z+E and f=(1+z)P-1. Keep a single angular denominator."""
    T=Counter()
    def rec(d,e,f,p,s,z,x):
        if f>0:
            rec(d,e,f-1,p+1,s+1,z,x)
            rec(d,e,f-1,p,s,z,-x)
        elif p<0 and f<0:
            rec(d,e,f,p+1,s+1,z,x)
            rec(d,e,f+1,p,s,z,-x)
        elif p>0 and f<0:
            rec(d,e,f+1,p-1,s-1,z,x)
            rec(d,e,f,p-1,s-1,z,x)
        elif p>0:
            rec(d+1,e,0,p-1,s,z-1,x)
            rec(d,e+1,0,p-1,s,z,x)
        elif e>0 and f<0:
            rec(d,e-1,f+1,0,s-1,z,x)
            rec(d,e-1,f,0,s-1,z,x)
            rec(d+1,e-1,f,0,s,z-1,-x)
        elif e>0 and p<0:
            rec(d,e-1,0,p+1,s,z,x)
            rec(d+1,e-1,0,p,s,z-1,-x)
        elif p or f or e<0:
            T[d,-e,-f,-p,s,z]+=x
    rec(d,e,f,p,0,0,1)
    return tuple((*k,x)for k,x in T.items()if x)

@cache
def bubble(d,m):
    return (poch(1+d,2)*poch(1-m,1)*poch(m-d-1,-2)/
             (poch(-d,-1)*fac(m-1)*poch(2+d-m,3)))

@cache
def angular(d,q,f,p):
    """Return chart, z, z_b, S, S_b, (a,c,U,T) exponents, prefactor."""
    if not f and not p:
        return 'G',0,0,0,0,(),bubble(d,q)
    if f and not q:
        return 'G',2+2*d-f,4,-2-2*d,-4,(),bubble(d,f)
    r=p+f
    A=q+r-d
    w=poch(A-1,-2)/(poch(-d,-1)*fac(r-1)*fac(max(q-1,0)))
    chart='F'if f else 'P'if q else 'A'
    return chart,d+1,2,0,0,(-1-d,q-1,A-2,1-A),w

@cache
def coeff(n,d):
    s=Series(list(n),prec=16)/Series(list(d),prec=16)
    return P(s.coeffs())
def series(x):
    a=x.u;b=x.v
    u=next(i for i,c in enumerate(a.coeffs())if c)
    v=next(i for i,c in enumerate(b.coeffs())if c)
    assert u-v>=-8
    return coeff(tuple(a.coeffs()[u:]),tuple(b.coeffs()[v:])).left_shift(8+u-v).truncate(20)

@cache
def kernel_series(ix,k,mu):
    a,h,L=kernel(ix,k,mu)
    return a,h,tuple((*z,series(u))for *z,u in L)

def rows(ix):
    for (c,n,k,z,d,e,f,p,s,mu),w in expanded(ix):
        a,h,L=kernel_series(ix,k,mu)
        if ix in (4,13):
            z,d,e,s,p=-z,d+z,e-z+p-s+h-a,p,s
        for x,y,r,l,j,m in L:
            v=w*m
            yield (c,n,z-a+l,j-1,d+a,e,f,p,s,x,y,r),v.truncate(20)

def scalar(ix):
    T=defaultdict(P)
    for key,v in rows(ix):T[key]+=v
    return {k:w for k,w in T.items()if w}

@cache
def app(d,q,f,p):
    char,a,g,b,h,L,t=angular(d,q,f,p)
    return char,a,g,b,h,L,series(t)
def form(ix,stop=-2):
    S=scalar(ix);T=defaultdict(lambda:defaultdict(P))
    for (c,n,z,j,d,e,f,p,s,x,y,r),w in S.items():
        for D,E,F,A,ds,dz,l in reduce_angle(d,e,f,p):
            chart,a,g,b,h,U,v=app(D,E,F,A)
            d0=(1+int(r is not None)+dict(G=0,A=1,P=2,F=2)[chart])
            key=chart,j+g,h,r is not None
            y0=(x,-x-y-r-2,r)if r is not None else()
            t=(w*v).right_shift(8)
            assert not (w*v).truncate(8)
            t=t.truncate(9+d0+stop)
            if t:T[key][c,n,z+dz+a-1,s+ds+b,*y0,*U]+=t*l
    return {k:{a:w for a,w in v.items()if w}for k,v in T.items()if any(v.values())}

def stats(ix):
    t=time.monotonic()
    T=form(ix)
    print(ix,len(T),sum(len(a)for a in T.values()),round(time.monotonic()-t,2),round(usage()[1]),flush=True)
    for k,d in T.items():
        print(k,len(d),min(next(j for j,t in enumerate(w.coeffs())if t)-8 for w in d.values()),flush=True)
if __name__=='__main__':
    for ix in map(int,sys.argv[1:]):stats(ix)
