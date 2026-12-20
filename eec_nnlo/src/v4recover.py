"""Recover an interior density from endpoint-safe moments of a real bare RV tensor.
Finite band Chebyshev kernel with a smooth flat-top multiplier, compared with
the normalized beta kernel and a direct Gauss function. No fitted parameters.
"""
from v4moments import *
from functools import lru_cache
from math import comb
@lru_cache(None)
def mk(k):
    # integral z^k(1-z) f(z), k>=1. Series for q=z(1-z)f, coefficient of z^(n+2)
    # is 3/8 * (n+1)(n+2)/[(n+3)(n+4)(n+5)(n+6)].
    assert k>=1
    a=Counter([3,4,5,6,k+2]);H=F(0);H2=F(0)
    for j,n in a.items():
        L=F(3*(1-j)*(2-j),8*prod((i-j)**m for i,m in a.items() if i!=j))
        p=L
        if n==2:
            H2+=L;H-=L*harm(j,2)
            p*=F(1,1-j)+F(1,2-j)-sum(F(m,i-j) for i,m in a.items() if i!=j)
        H-=p*harm(j,1)
    return H,H2
@lru_cache(None)
def harm(n,k):
    return F(0) if n==1 else harm(n-1,k)+F(1,(n-1)**k)
@lru_cache(None)
def cheb(n):
    if n<2:return Poly([-1,2]) if n else Poly([1])
    return Poly([-2,4])*cheb(n-1)-cheb(n-2)
def value(u):
    a,b=u;return rat(a)+rat(b)*mp.zeta(2)
@lru_cache(None)
def fourier(n):
    return tuple(sum(c*mk(k+1)[j] for k,c in enumerate(cheb(n).coeffs())) for j in [0,1])
def window(u):
    if u<=mp.mpf('.5'):return 1
    if u>=1:return 0
    return 1/(1+mp.exp(1/(1-u)-1/(u-mp.mpf('.5'))))
def recover(N,z):
    # q=z(1-z)f. Formula uses x=(1+cos(theta))/2 on theta in [0,pi].
    return fourier_sum(fourier,N,z)
def fourier_sum(M,N,z):
    t=mp.acos(2*z-1)
    V=mp.fsum((2 if n else 1)*window(mp.mpf(n)/N)*mp.cos(n*t)*value(M(n)) for n in range(N))
    return V/(mp.pi*(z*(1-z))**mp.mpf('1.5'))
def beta_sum(N,z):
    d=beta_kernel(N,z)
    # B/(x(1-x)): divide the coefficient array, using B(0)=B(1)=0.
    a=0;v=[F(0),F(0)]
    for i in range(1,N):
        a+=d.get(i,0)
        for j,x in enumerate(mk(i)):v[j]+=x*a
    assert a+d[N]==0
    return value(v)
def run():
    mp.dps=68
    data={}
    for x in (ROOT/'data/nine_z.txt').read_text().split():
        z=mp.mpf(x)
        ref=z*mp.hyp2f1(4,4,7,z)/480
        out={}
        for n in [128,256,512]:
            a,b=recover(n,z),beta_sum(n,z)
            out[n]=dict(cos=mp.nstr(a,34),beta=mp.nstr(b,34),cos_diff=float(abs(a-ref)),beta_diff=float(abs(b-ref)))
        print(z,mp.nstr(ref,18),[o['cos_diff'] for o in out.values()],flush=True)
        data[x]=dict(expected=mp.nstr(ref,38),recovered=out)
    (ROOT/'results/v4recover.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':run()
