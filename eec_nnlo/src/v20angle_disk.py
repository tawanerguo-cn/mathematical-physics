"""One angular power series on the whole physical interval.
All moment coefficients use the same z=1/2 fan; no contour integral or fit.
The physical regular VV part is added only after undoing its b-dependent factor.
"""
from v20horn import Block,Cone,Q,Poly,arb,ctx,prod,coeffs,rational,majorant,tail
from v20kernel import family
from v20analytic import weights,UV_weights,families
from v20fast import values,accelerated_tail
from v20rconv import norm,inflate,fixed_shift
from flint import fmpq_mpoly_ctx as Ctx,arb_series
from dataclasses import replace
from math import factorial,comb
from collections import defaultdict
from functools import lru_cache
import numpy as np

def omega(z):
    a=rational(z)
    if a==Q(1,2):return arb(0)
    s,t=arb(a).sqrt(),arb(1-a).sqrt()
    return arb(2*a-1)/(s+t)**2
def z_from(w):
    return (1+w)**2/(2*(1+w*w))
def profile(f,V,shift):
    """Coefficients of d/d(2z-1) after extracting the same common monomial as at center."""
    p=defaultdict(Q);xy=tuple(map(int,shift))
    for m,c in f.terms():
        if not m[-1]:continue
        assert m[-1]==1
        key=tuple(int(k)-x for k,x in zip(V@np.array(m[:-1],np.int64),xy))
        assert min(key)>=0
        p[key]+=c*Q(1,2)
    return {k:c for k,c in p.items()if c}
def circle_bound(B,active,R,r=None):
    """Bound of the scaled Laurent coefficient on |w|=R, excluding r^(-j)."""
    assert 0<R<1
    r=r or Q(1,2*max(4,*map(abs,B.slope)))
    assert 0<r<=Q(1,2*max(4,*map(abs,B.slope)))
    m=sum(max(0,1-a) for a in B.a)
    cap=m+1
    P=Poly([1])
    G=norm(B,r)*arb(4)**arb(r)
    Z=(0,)*B.dim
    for i,q in enumerate(B.numer):
        v=inflate(q,m)
        if i in active:v*=(1+R)**2
        P=P.mul_low(v,cap)
    for i,(q,a,s) in enumerate(zip(B.P,B.power,B.rate)):
        lo=q[Z];v=inflate(q,m)
        if i==3:
            lo*=(1-R)**2
            v*=(1+R)**2
            G*=(arb.pi()*abs(s)*arb(r)).exp()
        hi=v[0]
        G*=arb(lo if a>=0 else hi)**(-a)*arb(max(hi,1/lo))**(abs(s)*arb(r))
        U=(v-hi)/lo
        factor=Poly([1]);prev=factor
        for j in range(1,cap):
            prev=prev.mul_low(U,cap)*((abs(a)+abs(s)*r+j-1)/j)
            if not prev:break
            factor+=prev
        P=P.mul_low(factor,cap)
    G*=arb(sum(P.coeffs()))
    for a,s in zip(B.a,B.slope):G*=arb(fixed_shift(a,s,r))
    return G,r

class Disk:
    def __init__(self,C,row):
        self.key=(C.f.cut,C.f.idx)
        B=C.block(row);self.B=B
        assert B.z==Q(1,2)
        u=C.f.P[3]
        T=self.ring=Ctx.get(tuple('t'+str(i)for i in range(B.dim))+('b',))
        self.b=T.gens()[-1]
        def lift(p):return T.from_dict({k+(0,):v for k,v in p.items()})
        def angular(f,q,shift):
            d=profile(f,C.V,shift)
            assert all(abs(x)<=q.get(k,0)for k,x in d.items())
            return lift(d)
        self.P=lift(B.P[3]);self.D=angular(u,B.P[3],C.B[:,3])
        A=[T.constant(1)]
        self.active=[]
        for i,((j,v),q)in enumerate(zip(row[-1],B.numer,strict=True)):
            if j!=3:
                A=[x*lift(q)for x in A]
                continue
            self.active.append(i)
            d=angular(C.f.s[j][v],q,C.jet((j,v))[0])
            W=[lift(q),2*d,lift(q)]
            S=[T.constant(0)for _ in range(len(A)+2)]
            for h,x in enumerate(A):
                for k,y in enumerate(W):S[h+k]+=x*y
            A=S
        assert B.power[3]==3+len(self.active)and B.rate[3]==2
        self.numerator=A
        self.lam=self.b*B.rate[3]+B.power[3]
    def numerators(self,N,cap=None):
        """Q_n/P^n in the fixed variables. P=K(1/2)."""
        a=self.lam;D=self.D;T=self.ring
        H=[p*self.P**i for i,p in enumerate(self.numerator)]
        q1=T.constant(0);q=T.constant(1);P2=self.P**2
        seq=[]
        for n in range(N+1):
            seq.insert(0,q)
            if len(seq)>len(H):seq.pop()
            val=sum((x*g for x,g in zip(seq,H)),T.constant(0))
            yield val
            if n==N:return
            t=(-2*(n+a)*D*q-(n+2*a-1)*P2*q1)*Q(1,n+1)
            if cap is not None and n+1>=cap:
                t=T.from_dict({m:c for m,c in t.terms()if m[-1]<cap})
            q1,q=q,t
    def blocks(self,n,v,j=0):
        """Split by b power and sign to get positive polynomial numerators."""
        B=self.B
        p=list(B.power);p[3]+=n
        by=defaultdict(dict)
        for m,c in v.terms():
            k=int(m[-1])
            if k<=B.poles+j:by[k,(1 if c>0 else -1)][tuple(map(int,m[:-1]))]=abs(c)
        for (k,s),d in by.items():
            yield replace(B,numer=[d],factor=B.factor.left_shift(k)*s,power=tuple(p)).check()
    def coefficients(self,N,inner,j=0,accelerated=False,enclose=True):
        """inner may be an integer or a callable (block,degree,order) -> depth."""
        cap=self.B.poles+j+1
        if cap<=0:
            for i in range(N+1):yield arb(0)
            return
        ctx.cap=max(cap,ctx.cap)
        for n,v in enumerate(self.numerators(N,cap)):
            x=arb(0)
            for B in self.blocks(n,v,j):
                h=inner(B,n,j)if callable(inner)else inner
                x+=values(B,h,j,accelerated,enclose)[j]
            yield x
    def remainder(self,z,N,j=0,R=Q(4,5)):
        if j < -self.B.poles:return arb(0)
        if rational(z)==Q(1,2):return arb(0)
        if not isinstance(R,Q):R=rational(R)
        t=abs(omega(z))/arb(R)
        if not t<1:return arb('+inf')
        G,r=circle_bound(self.B,self.active,R)
        return G*arb(r)**(-j)*t**(N+1)/(1-t)
    def enclose(self,z,N,inner,j=0,R=Q(4,5),accelerated=False):
        c=list(self.coefficients(N,inner,j,accelerated))
        return series(c,z)+arb(0,self.remainder(z,N,j,R))

def series(c,z):
    w=omega(z);v=arb(0)
    for q in reversed(c):v=v*w+q
    return v
def virtual(z,label,digits=22,order=0):
    """[b^order] (1-w^2)^(-2b) V_ren. Applicable to the full physical sum."""
    from v20vv import enclose
    if order>0:raise ValueError(order)
    if order< -4:return arb(0)
    z=rational(z)
    with ctx.workdps(max(ctx.dps,digits+30)):
        h=-2*(1-omega(z)**2).log()
        V=enclose(z,digits)
        return sum(sum(arb(u)*v for u,v in zip(weights(label),V[4+order-j]))*h**j/factorial(j)for j in range(5+order))
def term(cut,idx,cone,row):
    from itertools import islice
    f=family(cut,idx);V=f.basis();A=f.cones(V)
    return Disk(Cone(f,V[A[cone]],Q(1,2)),next(islice(f.expanded(),row,None)))
def sources(label,*,cuts=('UV','RV','RR'),indices=None,cones=None,rows=None):
    for cut in cuts:
        w=UV_weights(label) if cut=='UV'else weights(label)
        degree=int(cut=='UV')
        if not any(w):continue
        for idx in range(families[cut])if indices is None else indices:
            f=family(cut,idx);V=f.basis();A=f.cones(V)
            for i in range(len(A))if cones is None else cones:
                C=Cone(f,V[A[i]],Q(1,2))
                for j,row in enumerate(f.expanded()):
                    if rows is not None and j not in rows:continue
                    if w[row[0]]:yield (cut,idx,i,j),w[row[0]],degree,Disk(C,row)

def radius(z):
    """An exact dyadic R with |omega(z)|<R<1. Use x=min(z,1-z)."""
    a=rational(z);x=min(a,1-a)
    k=2
    # 1-|omega| >= 2 sqrt(x)/(sqrt(x)+sqrt(1-x)) >= sqrt(x).
    while Q(1,4**k)>=x:k+=1
    return 1-Q(1,2**k)

def projection(zs,stream,N,inner,*,R=None,order=0,accelerated=False,enclose=True):
    """Sum a user-specified stream. Does not include virtual().

    order is the Laurent order relative to finite, after including 1/b on UV.
    Returns (count, scaled centre coefficients, scaled outer bounds, values).
    Input row restrictions restrict the sum and do not imply a physical cut.
    """
    if N<0 or order>0:raise ValueError('N >= 0 and order <= 0 required')
    zs=tuple(map(rational,zs))
    if not zs:raise ValueError('empty angular grid')
    R=max(map(radius,zs)) if R is None else rational(R)
    if not all(abs(omega(z))<arb(R)for z in zs):raise ValueError('increase radius or working precision')
    a=[arb(0)]*(N+1);e=[arb(0)]*len(zs);count=0
    for key,w,j,T in stream:
        count+=1
        h=j+order
        if not any(T.B.factor[k]for k in range(T.B.poles+h+1)):continue
        for k,y in enumerate(T.coefficients(N,inner,h,accelerated,enclose)):a[k]+=arb(w)*y
        if enclose:
            G,r=circle_bound(T.B,T.active,R)
            C=G*arb(r)**(-h)*abs(arb(w))
            for i,z in enumerate(zs):
                t=abs(omega(z))/arb(R)
                e[i]+=C*t**(N+1)/(1-t)
    out=[(1+omega(z)**2)**3*(series(a,z)+arb(0,t))for z,t in zip(zs,e)]
    return count,a,(e if enclose else None),out

def full(zs,label,N,inner,*,R=None,order=0,accelerated=False,digits=22):
    """Direct formula for the full open result. The unreduced index set is huge.
    Use projection() for selected terms. Never add counterterms a second time.
    """
    zs=tuple(map(rational,zs))
    _,_,_,vals=projection(zs,sources(label),N,inner,R=R,order=order,accelerated=accelerated)
    return [virtual(z,label,digits,order)+y for z,y in zip(zs,vals)]
