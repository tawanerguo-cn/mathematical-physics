"""Reduce extra-pole rows to regular Appell, line boundary, and two polar masters."""
from v20rb14_extra import *
Rr=Ring.get(('h','L','tag'))
h,l,g=Rr.gens()
xx=1-l
one=Rr.constant(1)
zero=lambda:Rr.constant(0)
eta=2*h+1
def clean(d):return {k:v for k,v in d.items()if v}

@cache
def H(m,d,n):
    a=one
    for j in range(n):a*=m*h+d+j
    return a

def prepare_raw(T,source=table9):
    table=source(T)
    terms9.cache_clear()
    bridge9.cache_clear()
    tag={};active=defaultdict(zero)
    off=min(f+u for k,(f,y,u,a,s,v),w in table)
    j0=min(y for k,(f,y,u,a,s,v),w in table)
    for (q,(f,y,u,a,s,v),(hp,b,n0)),terms in table.items():
        Z=H(1,b,n0-b)*h**hp*xx**(f+u-off)*l**(y-j0)
        for (i,c,n),coef in terms.items():
            t=Z*(h-1)**n*coef
            for z in range(v+1):
                label=i,c,a+z-u,s
                k=tag.setdefault(label,len(tag))
                active[q]+=t*comb(v,z)*(-1)**z*g**k
    return tuple(tag),off,j0,clean(active)

def lower_powers(raw):
    tag,off,j0,V=raw
    T=defaultdict(zero);Y=defaultdict(zero)
    for (k,p,n,a,b,d,j),v in V.items():
        if j>0:Y[k,p,n,a,b,d,j]+=v
        else:
            for m in range(1-j):
                for r in range(m+1):T[k,p,n+m,a,b,d+r]+=v*xx**r*comb(-j,m)*comb(m,r)*(-1)**r
    for j in range(max(q[-1]for q in Y),1,-1):
        for q in list(Y):
            if q[-1]!=j:continue
            k,p,n,a,b,d,q0=q
            v=Y.pop(q)*Q(1,j-1)
            Y[k,p,n,a,b,d,j-1]+=v*(2*eta+p+k+j-1-n)
            Y[k+1,p,n,a,b,d,j-1]-=v
            Y[k,p+1,n,a,b,d,j-1]-=v*(eta+p)
    Y=clean(Y)
    nmax=max(q[2]for q in Y)
    R=defaultdict(zero)
    for q,v in Y.items():R[q[:-1]]+=v*l**(nmax-q[2])
    T=defaultdict(zero,{q:v*l**(nmax-1)for q,v in T.items()})
    for n in range(nmax,1,-1):
        for q in list(R):
            if q[2]!=n:continue
            k,p,n,a,b,d=q
            v=R.pop(q)
            R[k-1,p,n-1,a,b,d]+=v*(eta+k-1)*xx
            R[k,p,n-1,a,b,d]-=v
            T[k,p,n-1,a,b,d]+=v*l**(n-1)
    return tag,off,j0-(nmax-1),clean(T),clean(R)

def reduce9(T,verbose=True,rows=None):
    # Every input to R,T represents (eta)_k times the corresponding integral.
    # A boundary B is (eta)_(k-1) times Phi.
    st=time.monotonic()
    tag,off,j0,T0,R0=lower_powers(prepare_raw(T)if rows is None else rows)
    if verbose:print('polar powers',len(T0),len(R0),time.monotonic()-st,flush=True)
    B=defaultdict(zero);W=defaultdict(zero);V=defaultdict(zero)
    d0=min(q[5]for q in R0);d1=max(q[5]for q in R0)
    for q,v in R0.items():
        n=q[5]
        W[q]+=v*xx**(d1-n)*H(3,n,d1-n)
    scales=H(3,d0,d1-d0)*xx**(d1-d0)
    for q,v in T0.items():V[q]+=v*scales
    for d in range(d1-1,d0-1,-1):
        pref=xx**(d-d0)*H(3,d0,d-d0)
        for q in list(W):
            if q[5]!=d+1:continue
            k,p,n,a,b,dp=q
            v=W.pop(q)
            W[k,p,1,a,b,d]+=v*(3*h+d-2*eta-k-p)
            W[k+1,p,1,a,b,d]+=v
            V[k,p+1,1,a,b,d]+=v*pref*(eta+p)
            B[k+1,p,1,a,b]-=v*pref*l
    W=clean(W)
    if verbose:print('d',len(V),len(B),len(W),time.monotonic()-st,flush=True)
    p0=min(q[1]for q in W);p1=max(q[1]for q in W)
    V=defaultdict(zero,{q:v*l**(p1-p0)for q,v in V.items()})
    B=defaultdict(zero,{q:v*l**(p1-p0)for q,v in B.items()})
    W=defaultdict(zero,{q:v*l**(q[1]-p0)for q,v in W.items()})
    for p in range(p0,p1):
        for q in list(W):
            if q[1]!=p:continue
            k,p,n,a,b,d=q
            v=W.pop(q)
            V[k,p+1,1,a,b,d]+=v*l**(p1-p)
            W[k-1,p+1,1,a-1,b,d]+=v*xx*(eta+k-1)
            W[k,p+1,1,a-1,b,d]-=v*xx
    W=clean(W)
    if verbose:print('p',len(V),len(B),len(W),time.monotonic()-st,flush=True)
    a0=min(q[3]for q in W);b0=min(q[4]for q in W);s0=a0+b0
    s1=max(q[3]+q[4]for q in W)
    def hs(s,t):return H(4,1+p1+s,t-s)
    V=defaultdict(zero,{q:v*hs(s0,s1)for q,v in V.items()})
    B=defaultdict(zero,{q:v*hs(s0,s1)for q,v in B.items()})
    W=defaultdict(zero,{q:v*hs(q[3]+q[4],s1)for q,v in W.items()})
    for s in range(s1-1,s0-1,-1):
        for q in list(W):
            if q[3]+q[4]!=s+1:continue
            k,p,n,a,b,d=q
            v=W.pop(q)
            if a>a0:
                W[k,p,1,a-1,b,d]+=v*(h+a-1+eta+p)
                V[k,p+1,1,a-1,b+1,d]-=v*(eta+p)*hs(s0,s)
            else:
                assert b>b0
                W[k,p,1,a,b-1,d]+=v*(h+b-1)
                V[k,p+1,1,a,b,d]+=v*(eta+p)*hs(s0,s)
    W=clean(W)
    if verbose:print('a,b',len(V),len(B),len(W),time.monotonic()-st,flush=True)
    k0=min((q[0]for q in W),default=0)+1
    W=defaultdict(zero,W)
    for k in range(max((q[0]for q in W),default=k0)-1,k0-1,-1):
        v=W.pop((k+1,p1,1,a0,b0,d0),zero())
        if not v:continue
        K=eta+k;P=eta+p1;d=3*h+d0
        W[k,p1,1,a0,b0,d0]+=v*(K+P-d+xx*(d-1+K))
        W[k-1,p1,1,a0,b0,d0]+=v*xx*(1-P-K)*(K-1)
        V[k,p1,1,a0,b0,d0]+=v*l*(1-P-K)
        V[k+1,p1,1,a0,b0,d0]+=v*l
        B[k+1,p1,1,a0,b0]+=v*l
    W=clean(W);V=clean(V);B=clean(B)
    pk=(k0,p1,1,a0,b0,d0)
    coeff=(d0,d1,s0,s1,p1,off-d1+d0,j0-p1+p0)
    if verbose:print('done',pk,coeff,len(V),len(B),len(W),time.monotonic()-st,flush=True)
    return tag,pk,coeff,V,B,W

def polar_scale(h,coef):
    d0,d1,s0,s1,p1,off,j0=coef
    return 1/(mult(3*h+d0,d1-d0)*mult(4*h+1+p1+s0,s1-s0))

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(497,)
    tag,pk,coeff,V,B,W=reduce9(data_extra(ids))
    for typ,y in [('G',V),('B',B),('W',W)]:
        print(typ,len(y),sum(len(v)for v in y.values()),[(min(z),max(z))for z in zip(*y)],flush=True)
