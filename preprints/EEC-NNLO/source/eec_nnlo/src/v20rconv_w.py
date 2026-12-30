"""One disk for the whole physical ray. Coefficients reduce to center moments.
Mode angle represents E(z,b), mode fixed represents G_k(b) 4^(-b) Q(x,b).
"""
from dataclasses import dataclass,replace
from itertools import islice,product
from v20rconv import *
from v20horn import Cone,tail as horn_tail,truncated
from v20mellin import mfamily,geom
from v20kernel import family,subdiv
from math import prod
from flint import fmpq_series as Jet,ctx
import numpy as np

def term(f,i):
    return next(islice(f.expanded(),i,i+1))
def net(marks):
    return {h:v for h,v in marks.items()if v}

def ratio(p,U,m,axis=None,x0=Q(1)):
    """Center and signed coefficient of the unit K. In angle mode z=r/(1+r) is centered at r=x0.
    In fixed mode the linear split is T vs x0 V."""
    F={};R={}
    for deg,c in p.terms():
        a=np.array(list(map(int,deg[:-1])),dtype=np.int64)
        k=tuple(map(int,U@a-np.array(m)))
        if axis is None:
            assert deg[-1] in (0,1)
            z0=x0/(1+x0)
            t=Q(c)*z0 if deg[-1] else Q(c)
            s=-t if deg[-1] else (1-2*z0)*t
        else:
            assert not deg[-1]and a[axis]in (0,1)
            t=Q(c)*x0**int(a[axis])
            s=-t if a[axis]else t
        F[k]=F.get(k,Q(0))+t;R[k]=R.get(k,Q(0))+s
    F=net(F);R=net(R)
    assert all(min(k)>=0 and v>=abs(R.get(k,0))for k,v in F.items())and set(R)<=set(F)
    return F,R

def compress(P,i):
    out={}
    for m,v in P.items():
        k=m[:i]+m[i+1:]
        out[k]=out.get(k,Q(0))+v
    return net(out)

def block(cut,idx,cone,termidx,mode='angle',x0=Q(1)):
    if mode=='angle':
        f=family(cut,idx);V=f.basis()
    elif mode=='fixed':
        f,V=mfamily(cut,idx)
    else:raise ValueError(mode)
    A=f.cones(V)
    return build(f,V[A[cone]],term(f,termidx),mode,x0)

def build(f,U,row,mode='angle',x0=Q(1)):
    x0=Q(x0)
    if x0<=0:raise ValueError('center must be positive')
    Z=Cone(f,U,x0/(1+x0) if mode=='angle' else Q(1,2))
    B=Z.block(row)
    axis=None
    if mode=='fixed':
        axis=2 if f.cut=='RR'else 1
        a,=[i for i,w in enumerate(U[:,axis]) if w]
        assert U[a,axis]>0
        skip=lambda t:tuple(u for i,u in enumerate(t)if i!=a)
        U=np.delete(U,a,axis=0)
        PP=[compress(p,a)for p in B.P];NN=[compress(p,a)for p in B.numer]
        PP[1]={(0,)*(B.dim-1):Q(1)}
        reset=lambda t:tuple(0 if j==1 else v for j,v in enumerate(t))
        B=replace(B,a=skip(B.a),slope=skip(B.slope),P=PP,numer=NN,
                  power=reset(B.power),rate=reset(B.rate),factor=B.factor/Q(int(Z.V[a,axis])))
    elif mode=='angle':
        skip=lambda t:tuple(t)
    else:raise ValueError(mode)
    F,R=ratio(f.P[3],U,skip(Z.B[:,3]),axis,x0)
    if mode=='angle'or x0==1:assert F==B.P[3]
    B.P[3]=F
    signs={}
    for i,(j,m)in enumerate(row[-1]):
        if j!=3:continue
        G,S=ratio(f.s[j][m],U,skip(Z.jet((j,m))[0]),axis,x0)
        if mode=='angle'or x0==1:assert G==B.numer[i]
        B.numer[i]=G
        signs[i]=S
    assert len(signs)==B.power[3]-3
    return Map(B.check(),R,signs,mode)

def polmul(X,Y):
    V={}
    for m,c in X.items():
        for n,d in Y.items():
            h=tuple(a+b for a,b in zip(m,n))
            V[h]=V.get(h,Q(0))+c*d
    return net(V)
def polpow(V,j,d):
    T={(0,)*d:Q(1)}
    while j:
        if j&1:T=polmul(T,V)
        j//=2
        if j:V=polmul(V,V)
    return T
def full_bound(B,N,k):
    """Absolute inner tail for a block with signed numerator factors."""
    A=replace(B,numer=[{m:abs(v)for m,v in p.items()}for p in B.numer])
    return horn_tail(A,N,k)

@dataclass
class Map:
    B:object
    R:dict
    signs:dict
    mode:str
    def estimate(self,k=0,r=None):
        """[b^k w^n] absolute majorant C*binomial(n+H-1,n)."""
        B=self.B
        r=r or Q(1,2*max(4,*map(abs,B.slope)))
        assert 0<r<=Q(1,2*max(4,*map(abs,B.slope)))
        A=sum(max(0,1-a)for a in B.a)
        C=norm(B,r)*arb(B.z*(1-B.z))**(-arb(r))*arb(r)**(-k)
        cap=lambda p:Poly(p.coeffs()[:A+1])
        t=Poly([1])
        for p in B.numer:t=cap(t*inflate(p,A))
        for p,h,q in zip(B.P,B.power,B.rate):
            c=p[(0,)*B.dim]
            C*=bounds(c,sum(p.values()),h,abs(q)*r)
            L=inflate(p,A)
            delta=(L-L[0])/c
            P=Poly([1]);W=P
            for a in range(A):
                W=cap(W*delta)*(abs(h)+abs(q)*r+a)/(a+1)
                P+=W
            t=cap(t*P)
        C*=arb(sum(t.coeffs()))*prod(arb(fixed_shift(a,s,r))for a,s in zip(B.a,B.slope))
        # Affine K-source numerators and derivatives, with denominator index d+ell.
        D=B.power[3]+abs(B.rate[3])*r
        H=2*(D+A)
        C*=2**(2*(len(self.signs)+A))
        if self.mode=='angle':
            C*=arb(2+2*abs(1-2*B.z))**3;H+=2*r
        else:
            C*=64;H+=4*r
        return C,ceil(Fr(str(H)))
    def tail(self,w,N,k=0):
        C,H=self.estimate(k)
        v=abs(arb(w))
        if not v<1:raise ValueError('w must be in the open unit disk')
        n=N+1
        m=v*(n+H)/(n+1)
        return C*comb(n+H-1,n)*v**n/(1-m) if m<1 else arb('+inf')

    def terms(self,n):
        """Center moments. The outside factors are applied by disk_series below."""
        B=self.B
        for flags in product((0,1),repeat=len(self.signs)):
            j=n-sum(flags)
            if j<0:continue
            v=B.factor*(-1)**sum(flags)
            for i in range(j):v=v*Poly([B.power[3]+i,B.rate[3]])/(i+1)
            nn=list(B.numer)
            for i,a in zip(self.signs,flags):
                if a:nn[i]=self.signs[i]
            if j:nn.append(polpow(self.R,j,B.dim))
            if any(not p for p in nn):continue
            po=list(B.power);po[3]+=j
            yield replace(B,power=tuple(po),numer=nn,factor=v)
    def moments(self,n,N,k=0):
        """Arb Laurent coefficients of a single center moment, including the Horn tail."""
        V={m:arb(0)for m in range(-self.B.poles,k+1)}
        for block in self.terms(n):
            for m,u in truncated(block,N,k).items():
                V[m]+=u+arb(0,full_bound(block,N,m))
        return V


def kernel(mode,j,N):
    """Push one coefficient of u^j to powers of w, including its common factor.
    angle: u=2w/(1+w^2), (1-w^2)^(2b)/(1+w^2)^eta. D^3 follows.
    fixed: x=x0 ((1+w)/(1-w))^2, ((1-w)^2/(1+w^2))^eta.
    """
    b=Poly([0,1])
    Z=Poly([1]);zero=Poly([])
    if mode=='angle':
        a=2*b;d=-3-2*b-j
        A=Z;B=zero
        for t in range((N-j)//2+1):
            yield j+2*t,A*(2**j)
            A,B=((d-a)*A+(t-1-a-d)*B)/(t+1),A
    elif mode=='fixed':
        a=6+4*b;d=-3-2*b-j
        A=Z;B=C=zero
        for t in range(N-j+1):
            yield j+t,A*(2**j)
            A,B,C=((t-a)*A+(2*d-t+1)*B+(t-2-a-2*d)*C)/(t+1),A,B
    else:raise ValueError(mode)

def disk_series(mode,moments,k=0,z0=Q(1,2)):
    """Return the b^k coefficients of w^0,...,w^N, using interval center moments."""
    N=len(moments)-1
    V=[arb(0)for _ in moments]
    for j,U in enumerate(moments):
        for m,P in kernel(mode,j,N):
            V[m]+=sum(arb(P[k-n])*arb(v)for n,v in U.items()if n<=k)
    if mode=='angle':
        D=(Poly([1,-2*(1-2*z0),1])**3).coeffs()
        V=[sum(arb(c)*V[m-i]for i,c in enumerate(D)if i<=m)for m in range(N+1)]
    return V

def enclose(A,w,N,inner,k=0):
    """Full inner and outer truncation bounds; use ctx.cap >= A.B.poles+k+1."""
    if not isinstance(w,arb):w=arb(w)
    M=[A.moments(n,inner,k)for n in range(N+1)]
    V=disk_series(A.mode,M,k,A.B.z)
    q=arb(0)
    for t in reversed(V):q=q*w+t
    return q+arb(0,A.tail(w,N,k))

