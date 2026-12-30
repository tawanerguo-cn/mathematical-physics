"""Adjacent shifts without differentiating the enlarged angular system."""
from v20rb14_reduce import *
from v20rb14_system import R0 as arb
from v20rb9_fast import outer_fast
from v20rb7_solve import master
from v20rb7_lower import plus

def arithmetic(table):
    context=next(iter(table.values())).context()
    if context==Rr:return zero,h,l,xx,eta,H
    a,y,_=context.gens()
    @cache
    def poch(m,r,n):
        out=context.constant(1)
        for i in range(n):out*=m*a+r+i
        return out
    return lambda:context.constant(0),a,y,1-y,2*a+1,poch

def regular(tab,verbose=True):
    tag,pk,meta,V,B,W=tab
    zero,h,l,xx,eta,H=arithmetic(V)
    d0,d1,s0,s1,p1,off,j0=meta
    t=time.monotonic()
    minP=min([p-n+1 for k,p,n,a,b,d in V]+[p for k,p,n,a,b in B])
    maxP=max(q[1]for q in (*V,*B))
    minS=min([q[3]+q[4]for q in V]+[q[3]+q[4]for q in B])
    maxS=max([q[3]+q[4]for q in V]+[q[3]+q[4]for q in B])
    minD=min(q[5]for q in V)
    maxD=max(q[5]for q in V)
    am=min(q[3]for q in (*V,*B));bm=min(q[4]for q in (*V,*B))
    minS=min(minS,am+bm)
    def P(p,n):return H(2,1+p,n-p)
    def S(s,n):return H(2,s,n-s)
    def D(d,n):return H(3,d,n-d)*l**(n-d)
    B0=defaultdict(zero)
    F=defaultdict(zero)
    for (k,p,n,a,b,d),v in V.items():F[k,p,n,a,b,d]+=v*P(p,maxP)
    def report(st):
        if verbose:print(st,len(F),len(B0),time.monotonic()-t,flush=True)
    for n in range(max(q[2]for q in F),1,-1):
        for q in list(F):
            if q[2]!=n:continue
            k,p,n,a,b,d=q
            v=F.pop(q)
            F[k,p-1,n-1,a,b,d]+=v*(n-1-3*h-d)
            B0[k,p-1,n-1,a,b]+=v
    report('n')
    F=defaultdict(zero,{q:v*D(q[-1],maxD)for q,v in F.items()if v})
    B0=defaultdict(zero,{q:v*D(minD,maxD)for q,v in B0.items()if v})
    for d in range(maxD-1,minD-1,-1):
        for q in list(F):
            if q[-1]!=d+1:continue
            k,p,n,a,b,dp=q
            v=F.pop(q)
            F[k,p+1,n,a,b,d]+=v
            F[k-1,p+1,n,a,b,d]-=v*(eta+k-1)
            B0[k,p,n,a,b]+=v*l*D(minD,d)
    report('d')
    F=defaultdict(zero,{q:v*S(q[3]+q[4],maxS)for q,v in F.items()if v})
    B0=defaultdict(zero,{q:v*S(q[3]+q[4],maxS)for q,v in B0.items()if v})
    for s in range(maxS-1,minS-1,-1):
        for q in list(F):
            if q[3]+q[4]!=s+1:continue
            k,p,n,a,b,d=q
            v=F.pop(q)
            if a>am:
                F[k,p,n,a-1,b,d]+=v*(h+a-1+3*h+d-eta-k)
                F[k+1,p,n,a-1,b,d]+=v
                B0[k,p,n,a-1,b]-=v
            else:
                assert b>bm
                F[k,p,n,a,b-1,d]+=v*(h+b-1-3*h-d+eta+k)
                F[k+1,p,n,a,b-1,d]-=v
                B0[k,p,n,a,b-1]+=v
    report('a,b')
    for p in range(max(q[1]for q in F),minP,-1):
        for q in list(F):
            if q[1]!=p:continue
            k,p,n,a,b,d=q
            v=F.pop(q)
            F[k,p-1,n,a,b,d]+=v*(eta+p-1-n+eta+k)
            F[k+1,p-1,n,a,b,d]-=v
    report('P')
    F=clean(F);F=defaultdict(zero,F)
    k0=min(q[0]for q in F)
    for i in range(max(q[0]for q in F),k0+2,-1):
        q=i,minP,1,am,bm,minD
        v=F.pop(q,zero())
        if not v:continue
        k=i-3;P=eta+minP;K=eta+k;a=h+am;b=h+bm;d=3*h+minD
        r=xx*(b-d-1+P)-l*(2*d+a+K)
        s=xx*(1-P)*(b-d)-l*(d*(d+a)+(2*d+a)*K)
        t0=-l*d*(d+a)*K
        F[k+2,minP,1,am,bm,minD]+=v*(r+3*K+3)
        F[k+1,minP,1,am,bm,minD]+=v*(s-(2*K+1)*r-3*K**2-3*K-1)
        F[k,minP,1,am,bm,minD]+=v*(t0-K*s+K*K*r+K**3)
        B0[k+2,minP,1,am,bm]+=v*l
        B0[k+1,minP,1,am,bm]+=v*l*(P+d+a-1)
        B0[k,minP,1,am,bm]+=v*l*K*(1-P-K)
    report('K')
    spec=k0,minP,1,am,bm,minD
    pref=minP,maxP,minS,maxS,minD,maxD
    return (spec,pref,clean(F),clean(B0))

def line_powers(src,pref,A0,B0,rho,verbose):
    zero,h,l,xx,eta,H=arithmetic(src)
    p0,p1,s0,s1,d0,d1=pref
    R=defaultdict(zero)
    for q,v in src.items():
        k,p,n,a,b=q
        if rho:
            assert p0<=p<=p1 and s0<=a+b<=s1
            v=v*H(2,1+p,p1-p)*H(2,a+b,s1-a-b)*H(3,d0,d1-d0)*l**(d1-d0)
        R[q]+=v
    nmax=max(q[2]for q in R)
    R=defaultdict(zero,{q:v*l**(nmax-q[2])for q,v in R.items()if v})
    for n in range(nmax,1,-1):
        for q in list(R):
            if q[2]!=n:continue
            k,p,n,a,b=q
            z=R.pop(q)
            R[k-1,p,n-1,a,b]+=z*(eta+k-1-rho)
            R[k,p,n-1,a,b]-=z
    R=defaultdict(zero,{q:v*l**(s1-q[3]-q[4])for q,v in R.items()if v})
    for s in range(s1-1,s0-1,-1):
        for q in list(R):
            if q[3]+q[4]!=s+1:continue
            k,p,n,a,b=q
            v=R.pop(q)
            if a>A0:
                a-=1
                R[k,p,n,a,b]+=v*l*(h+a+eta+p)
                v=-v
            else:
                assert b>B0
                b-=1
                R[k,p,n,a,b]+=v*l*(h+b-eta-p)
            R[k,p+1,n,a,b]-=v*xx
            R[k-1,p+1,n,a,b]+=v*(eta+k-1-rho)
    if verbose:print('line shifts',rho,len(R),sum(len(y)for y in R.values()),flush=True)
    return clean(R),nmax-1+s1-s0

def line(reg,extra,verbose=True):
    spec,pref,F,B=reg
    zero,h,l,xx,eta,H=arithmetic(B)
    p0,p1,s0,s1,d0,d1=pref
    _,_,_,a0,b0,_=spec
    Y,n=line_powers(B,pref,a0,b0,0,verbose)
    V,m=line_powers(extra,pref,a0,b0,1,verbose) if extra else ({},0)
    j0=min((q[0]for q in V),default=0)
    j1=max((q[0]for q in V),default=-1)
    z=max(n,m)
    S=H(2,j0,j1-j0+1)
    R=defaultdict(zero)
    for q,v in Y.items():R[q]+=v*S*l**(z-n)
    for q,v in V.items():
        k=q[0]
        R[q]+=v*H(2,j0,k-j0)*H(2,k+1,j1-k)*l**(z-m)
    for p in range(max(q[1]for q in R),p0,-1):
        for q in list(R):
            if q[1]!=p:continue
            k,p,n,a,b=q
            v=R.pop(q)
            R[k,p-1,n,a,b]+=v*(2*eta+p-1+k-n)
            R[k+1,p-1,n,a,b]-=v
    R=clean(R)
    if verbose:print('line done',len(R),sum(len(y)for y in R.values()),flush=True)
    return (j0,j1,z),R

def pre(T,verbose=True,rows=None):
    tag,pk,meta,V,B,W=tab=reduce9(T,verbose,rows)
    spec,pref,F,B0=reg=regular(tab,verbose)
    q,R=line(reg,B,verbose)
    return tag,pk,meta,spec,pref,q,W,F,R

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(497,)
    tag,pk,meta,spec,pref,q,W,F,R=pre(data_extra(ids))
    print(spec,pref,q,len(R),sum(len(y)for y in R.values()),flush=True)
