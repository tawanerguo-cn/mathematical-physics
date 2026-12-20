"""Inclusive massless four-body cuts, dimension h=(D-2)/2, normalized to unit volume.
Use near either endpoint of t the Frobenius basis of the Gauss or primitive equation.
"""
from v18harmonic import *
from flint import acb as C,acb_poly as P,ctx
import math
ctx.prec=196
one=C(1);half=one/2;log=half.log()
def B(x,y):return x.gamma()*y.gamma()/(x+y).gamma()
def series(a,b,c,N):
    p=[one]
    for k in range(N-1):p.append(p[-1]*(a+k)*(b+k)/(c+k)/(k+1))
    return P(p)
def binom(x,N):
    u=[one]
    for i in range(1,N):u.append(u[-1]*(i-1-x)/i)
    return P(u)
def gauss(a,b,c,m,N):
    if m<0:return m,*gauss(c-a,c-b,c,-m,N)[1:]
    A=[];L=[C(0)]*m
    if m:
        v=c.gamma()*factorial(m-1)*(c-a).rgamma()*(c-b).rgamma()
        for j in range(m):
            A.append(v)
            if j<m-1:v=v*(a+j)*(b+j)/((j+1)*(1-m+j))
    v=(-1)**m*c.gamma()*a.rgamma()*b.rgamma()/factorial(m)
    x=a+m;y=b+m
    u=one.digamma()+(one+m).digamma()-x.digamma()-y.digamma()
    for j in range(N-m):
        A.append(v*u);L.append(-v)
        u+=one/(j+1)+one/(j+1+m)-one/(x+j)-one/(y+j)
        v=v*(x+j)*(y+j)/(j+1)/(j+1+m)
    return 0,P(A),P(L)
def radial(q,U,V,g,k,m,N):
    # original lower parameters q-g,q-k. At least one has shift 0 or 1.
    if g<k:g,k=k,g
    assert g in (0,-1)
    c=q-k
    X=series(U,V,c,N)
    p,A,L=gauss(U,V,c,m+g,N)
    if g==0:return X,p,A,L
    # (q-(1-t)d/dt)Y=q F. Resolve all terms in powers t^i and log t.
    X=P([X[i]*q/(q+i) for i in range(N)])
    r=min(0,p+1);a=[];l=[];u=v=C(0)
    for i in range(r-1,N+r-1):
        f=A[i-p]if i>=p else 0
        w=L[i-p]if i>=p else 0
        if i==-1:
            assert w==0 and v==0
            v=(q+i)*u-q*f;u=C(0)
        else:
            v=((q+i)*v-q*w)/(i+1)
            u=((q+i)*u-q*f+(l[-1] if l else C(0))-v)/(i+1)
        a.append(u);l.append(v)
    Y,Z=P(a),P(l)
    shift=(X(half)-(Y(half)+log*Z(half))*half**r)*half**q
    Y+=shift*P([0]*(-r)+[binom_value for binom_value in binom(-q,N+r)])
    return X,r,Y,Z
def split(a,b):
    if min(a,b)>=0:return [(a,b,1)]
    if max(a,b)<=0:
        if a==b==-1:return [(-1,0,1),(0,-1,1)]
        return [(a,b,1)]
    if a==-1:return [(-1,0,1)]+[(0,i,-1)for i in range(b)]
    if b==-1:return [(0,-1,1)]+[(i,0,-1)for i in range(a)]
    raise ValueError
def angular(h,a,b,c,d):
    # polynomial in t plus two possible eikonal functions of t and 1-t
    def leg(u,v,k):
        return mult(h,u)*mult(h,v)/mult(2*h,u+v)*sum(x*mult(h+u,j)/mult(2*h+u+v,j)for j,x in enumerate(pol(k)))
    @lru_cache(None)
    def pol(k):
        return [(-1)**i*math.comb(k,i)*mult(2*h+k-1,i)/mult(h,i) for i in range(k+1)]
    out=P([]);K=[0,0]
    if min(a,b)>=0 or min(c,d)>=0:terms=[(a,b,c,d,1)]
    else:terms=[(i,j,r,s,v*w)for i,j,v in split(a,b)for r,s,w in split(c,d)]
    for i,j,r,s,v in terms:
        if min(i,j)<0 and min(r,s)<0:
            K[int(i!=r)]+=v;continue
        end=min(u+w for u,w in [(i,j),(r,s)]if min(u,w)>=0)
        for k in range(end+1):
            out+=v*(2*k+2*h-1)*mult(2*h-1,k)/(2*h-1)/factorial(k)*leg(i,j,k)*leg(r,s,k)*P(pol(k))
    return out,K
def integrals(h,shapes,N):
    H=h
    F4=(2*h).gamma()**3*h.gamma()/((4*h).gamma()*(3*h).gamma())
    Z=B(h,h)*F4
    K=(4+2/(h-1))
    # 2F1(1,1;h;1-t)
    fast=series(one,one,h,N)
    slow=(h-1)/(h-2)*series(one,one,3-h,N)
    singular=h.gamma()*(2-h).gamma()*binom(1-h,N)
    @lru_cache(None)
    def rule(a,b):
        s=h+a+(h-2)*b
        v=half**s
        w=[];l=[]
        for i in range(N):
            u=v/(s+i);w.append(u);l.append(u*(log-1/(s+i)));v*=half
        return w,l
    @lru_cache(None)
    def common(E,F,g,k,U0,V0):
        q=4*h+U0+V0-E+F+g+k
        U=2*h+U0;V=2*h+V0
        X,p,A,L=radial(q,U,V,g,k,F-E,N)
        return B(U,q-g-U)*B(V,q-k-V)/Z,binom(h-1+E,N)*X,p,binom(h-1,N)*A,binom(h-1,N)*L
    res={}
    for arg in shapes:
        a,b,c,d,E,F,g,k=arg
        norm,X,p,A,L=common(E,F,g,k,a+b+E,c+d+E)
        P0,(i,j)=angular(h,a,b,c,d);P1=P0(P([1,-1]))
        ans=C(0)
        for near,coeff,exp,Y,V in [(0,P0,E+p,A,L),(1,P1,0,X,None)]:
            u,v=(i,j)if not near else (j,i)
            for r,Q in [(0,coeff+K*(v*fast+u*slow)),(1,K*u*singular)]:
                if not Q:continue
                W,T=rule(exp,r)
                ans+=sum(x*y for x,y in zip(W,Y*Q))
                if V:ans+=sum(x*y for x,y in zip(T,V*Q))
        res[arg]=norm*ans
    return res
if __name__=='__main__':
    T=assemble();S=sorted(set(p for c,k,p in T));h=C('2.37')
    D=integrals(h,S+[(0,)*8],88)
    print(D[(0,)*8]);print(list(D.items())[:3])
