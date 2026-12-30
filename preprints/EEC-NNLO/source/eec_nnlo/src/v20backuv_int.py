"""Finite-part integrals with common x^lambda overlap regulator, x=(1-k)/k."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20backuv_source import *
from v20vseries_uvint import mon,limit,ZETA
from v20vseries_uvred import reduce
from v20vseries_half import scale
from fractions import Fraction as F
from math import factorial
from flint import fmpq_series as S,ctx
from v20backvv_odd import odd
from v20backvv_rank import reduce as odd_reduce

def frac(v):return F(int(v.p),int(v.q))
@lru_cache(256)
def parts(c,den):
    d=P(list(den))
    a=d;out=[]
    for b in ((0,1,-1)if c=='L'else (0,1,2)):
        n=0
        while a and not a%(U-b):
            a//=U-b;n+=1
        if not n:continue
        old=ctx.cap
        try:
            ctx.cap=n
            v=d//(U-b)**n
            p=P(S(v(U+b).coeffs()).inv().coeffs())
        finally:ctx.cap=old
        out.append((b,n,p))
    assert len(a)==1,(c,a)
    return out
def partial(c,p,d):
    q,r=divmod(p,d)
    for j,t in enumerate(q.coeffs()):
        if t:yield 0,j,frac(t)
    if not r:return
    for b,n,u in parts(c,tuple(d.coeffs())):
        v=r(U+b).mul_low(u,n)
        for l,t in enumerate(v.coeffs()):
            if t:yield b,l-n,frac(t)

@lru_cache(None)
def smooth(h):
    # (lambda)_h/h!, Taylor terms through degree 4
    if not h:return (F(1),)
    z=smooth(h-1)
    return tuple((z[k-1]if k else F(0))/h+((h-1)*z[k]/h if k<len(z)else 0)
                 for k in range(min(5,len(z)+1)))
@lru_cache(None)
def shift(c,w,a,m):
    # Laurent poles in lambda and the endpoint parts of its finite term.
    # Index (pole degree, log(y) exponent). a is the endpoint 0 or 1.
    out=defaultdict(dict)
    if a not in (0,1)or m>=0 or (c=='L'and a):return {}
    rate=F(-1,2)if c=='L'else F(1-2*a)
    shift={'B':F(0),'H':F(-1),'L':F(1,2)}[c]
    for j in range(len(w)+1):
        pref=(-1)**((m*a+j)%2)*factorial(j)/rate**(j+1)
        for h in range(-m):
            V=limit(w,a,-m-1-h,j)
            if not V:continue
            mult=smooth(h)if c!='L'else [F(int(h==0))]
            for k,r in enumerate(mult[:j+2]):
                if not r:continue
                for d in range(j+2-k):
                    q=pref*r*rate**k*shift**d/factorial(d)
                    if q:plus(out[j+1-k-d,d],V,q)
    return out
@lru_cache(None)
def ztimes(c,h,w):
    if c=='L':
        k=tuple(1-a for a in w[::-1])
        return mul({k:(-1)**len(w)},ZETA[h])
    return mul({w:1},ZETA[h])
def transformed(c,j,v):
    a={}
    for w,q in v.items():
        if q:plus(a,ztimes(c,j,w),q)
    return a
def diag_odd(n,d,data):
    obj=defaultdict(lambda:defaultdict(Q))
    for (col,b,k,w,j),p in data.items():
        for a,q in odd(p,d,w).items():obj[col,b,k][j,a]+=q
    cnt=0
    for s,v in obj.items():
        row={k:q for k,q in v.items()if q}
        if row:
            cnt+=len(row)
            re,im=odd_reduce(row)
            assert not re and not im,(n,s,re,im)
    return cnt

def sector(c,n,data,denominator=None):
    if not data:return {}
    T=L[c]*D[c]**(n-MIN[c])if denominator is None else denominator
    out=defaultdict(dict)
    if c=='L':
        assert not n%2 and not any(T.coeffs()[1::2])
        T=P(T.coeffs()[::2])
    for (col,b,k,w,j),p in data.items():
        if c=='L':
            assert not any(p.coeffs()[::2])
            p=P(p.coeffs()[1::2])/Q(2**(k+1))
        v=defaultdict(dict)
        for a,m,q in partial(c,p,T):
            plus(v[0,0],mon(w,a,m),q)
            for t,h in shift(c,w,a,m).items():plus(v[t],h,q)
        for (pole,h),raw in v.items():
            plus(out[col,b,k+h,pole],transformed(c,j,raw))
    return {k:v for k,v in out.items()if v}

def coefficient(n,get=read,show=False):
    obj=defaultdict(dict)
    st=monotonic()
    for c,m in (('B',n),('H',n),('L',2*n)):
        y=sector(c,m,get(c,m))
        for k,v in y.items():plus(obj[k],v,2)
        if show:print('sector',c,m,len(y),round(monotonic()-st,2),flush=True)
    # Compare partial-fraction representations of the pole words.
    poles={s:reduce(v)for s,v in obj.items()if v and s[-1]}
    poles={s:v for s,v in poles.items()if v}
    assert not poles,(n,poles)
    phase=({():1},{():-3},plus({():7},ZETA[1],-2),
           plus(plus({():-15},ZETA[1],6),ZETA[2],F(8,3)))
    sig=defaultdict(dict)
    for (i,b,k,h),v in obj.items():
        if h or not v:continue
        for j in range(4-b):
            plus(sig[i,b+j-2,k],mul(v,phase[j]))
    out={s:q for s,v in sig.items()if (q:=reduce(v))}
    assert all(isinstance(q,(int,F))for y in out.values()for q in y.values())
    return out
def check(n):
    t=coefficient(n,show=True)
    odd_count=diag_odd(2*n+1,L['L']*D['L']**(2*n+1-MIN['L']),read('L',2*n+1)) if (WORK/f'L{2*n+1}.gz').exists()else None
    print('order',n,'odd',odd_count,'basis',sorted({j for v in t.values()for j in v}),'terms',len(t),usage(),flush=True)
    if n<0:print({k:v for k,v in t.items()if k[0]==3})
if __name__=='__main__':
    for n in sys.argv[1:]:check(int(n))

