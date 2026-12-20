"""Pointwise complex evaluator for the compact RR m=1 integration formula.
Inputs are a sector and a vector of lifted logarithms. Measures are d log coordinates.
A 10-component source is kept in the integrand; no derivatives, x^(-k), G or z powers
are silently included. The bound is the inner hypergeometric tail, not quadrature error.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen_fan import *
from mpmath import mp
from flint import fmpz_mat
def mpq(q):return mp.mpf(int(q.p))/int(q.q)
def matrix_sum(Z,L,R,lam,depth):
    """Numerically nonsingular even at repeated affine forms; absolute series bound."""
    if not L or not R:return mp.mpf(1),mp.mpf(0)
    assert len(L)<=2 and mp.re(lam)>0
    m=len(L);H={(0,0):mp.mpf(1)}
    for j,r in enumerate(R):
        for _ in range(r):
            G=defaultdict(int)
            for (u,v),a in H.items():
                G[u,v]+=a;G[u+1,v]-=a*Z[0][j]
                if m==2:G[u,v+1]-=a*Z[1][j]
            H=G
    del H[0,0]
    zmax=max(abs(z)for row in Z for z in row)
    h={(0,0):mp.mpf(1)};total=mp.mpf(1);major=mp.mpf(1)
    rising=[mp.mpf(1)]*(depth+1);falling=[mp.mpf(1)]*(depth+1)
    den=mp.mpf(1)
    for n in range(1,depth+1):
        den*=lam+n-1
        rising[n]=rising[n-1]*(L[0]+n-1)
        if m==2:falling[n]=falling[n-1]*(L[1]+n-1)
        for j in range(n+1 if m==2 else 1):
            i=n-j
            h[i,j]=-sum(c*h[i-a,j-b]for (a,b),c in H.items()if i>=a and j>=b)
            total+=h[i,j]*rising[i]*falling[j]/den
        major*=zmax*(sum(L)+n-1)*(sum(R)+n-1)/(n*(mp.re(lam)+n-1))
    a=sum(L);b=sum(R);k=depth+1
    first=major*zmax*(a+k-1)*(b+k-1)/(k*(mp.re(lam)+k-1))
    q=zmax*max(1,(a+k)/(mp.re(lam)+k))*max(1,mp.mpf(b+k)/(k+1))
    return total,first/(1-q) if q<1 else mp.inf
def normalized(T,L,R,lam,x,depth):
    """I(x)/I(0) including all rational powers in the detector variables."""
    D,p,U,V,C=T
    def f(u):return u[0]+u[1]*x
    Z=[[1-f(c)*f(p)/(f(a)*f(b))for c,b in zip(row,V)]for a,row in zip(U,C)]
    phi,tail=matrix_sum(Z,L,R,lam,depth)
    s=mp.exp((sum(L)+sum(R)-lam)*mp.log(1+x*p[1]/p[0]))
    for a,j in zip(U+V,(*L,*R)):s/= (1+x*a[1]/a[0])**j
    return phi*s,tail*abs(s)
class Sector:
    """Integral of __call__ over the product path gives one cone of x^k Q before sources."""
    def __init__(self,i,j,cone):
        pl=self.plan=match(data()[i]['masks'])
        kr=self.kernel=list(kernels(pl))[j]
        v,cones,slope,self.stats=fan(pl,kr)
        self.V=v[cones[cone]];self.slope=slope[cones[cone]]
        self.det=abs(int(fmpz_mat(self.V.tolist()).det()))
        self.logs=-mp.log(self.stats['tau_inverse'])
        assert self.det
        d=pl['d'];fctx=fmpz_mpoly_ctx.get(tuple('x'+str(i)for i in range(d+1)))
        g=fctx.gens()
        re={2:g[0],3:g[1],4:fctx.constant(1)}
        te=dict(zip(pl['rest'],g[2:-1]))
        tt=massmap(pl,kr,te,[0]*(len(pl['U'])+len(pl['V'])))
        D0,p0,_=angular(re,tt,(0,)*10)
        self.leading=[(self.V@np.array(supp(poly)).T).min(axis=1) for poly in (sum(re.values()),D0,p0)]
    def path(self,i,t):
        """t in (0,1). Return (log(u), dlog(u)/dt) along axis i."""
        t=mp.mpf(t)
        if not self.slope[i]:return mp.log(t),1/t
        h=self.logs
        if 3*t<=1:return 3*t*h,3*h
        if 3*t<=2:return h+2j*mp.pi*(3*t-1),6j*mp.pi
        return (3-3*t)*h+2j*mp.pi,-3*h
    def __call__(self,logu,xi,b,x,depth=16,include_monodromy=True):
        pl=self.plan;kr=self.kernel;V=self.V
        assert len(logu)==pl['d']
        z=[sum(int(u)*v for u,v in zip(row,logu))for row in V.T]
        r={2:mp.exp(z[0]),3:mp.exp(z[1]),4:mp.mpf(1)}
        t=dict(zip(pl['rest'],map(mp.exp,z[2:])))
        lam=3+2*b-pl['k']
        L,R=kr['l'],kr['r']
        D,p,P,Q0,C=T=block(pl,kr,r,t,xi,False)
        normalized_value,inner_tail=normalized(T,L,R,lam,x,depth)
        # Monodromies of R, D and p=DAB: log of the leading monomial plus
        # the principal branch of the positive normalized residual polynomial.
        def lifted(value,index):
            ords=self.leading[index]
            l=sum(int(h)*s for h,s in zip(ords,logu))
            return l+mp.log(value/mp.exp(l))
        scale=(1+b)*(z[0]+z[1])+(4-2*pl['k']+2*b)*lifted(sum(r.values()),0)
        scale+=(2-pl['k']+b)*lifted(D,1)+(sum(L)+sum(R)-lam)*lifted(p[0],2)
        fac=mpq(kr['factor'])*self.det*mp.exp(scale)
        fac*=prod(t[i]**(1+h) for i,h in kr['powers'])
        fac*=prod(factorial(h-1)/a[0]**h for h,a in zip(L+R,P+Q0))
        fac/=prod(3+2*b-j for j in range(1,pl['k']+1))
        fac/=prod(lam-j for l in (L,R)for j in range(1,sum(l)+1))
        if include_monodromy:
            fac/=prod(mp.expm1(2j*mp.pi*b*int(s))for s in self.slope if s)
        return fac*normalized_value,abs(fac)*inner_tail
