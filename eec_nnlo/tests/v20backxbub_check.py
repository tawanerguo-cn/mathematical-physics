"""Independent Euler/Gauss and separable moments for the X-collinear bubbles."""
from v20rfseven_guard import install
if __name__=='__main__':install(850)
import mpmath as mp
from v20backxbub_run import *
def m(v):return mp.mpf(str(v.numerator))/int(v.denominator)
def value(r,b):return mp.polyval([m(x)for x in r.u.coeffs()[::-1]],b)/mp.polyval([m(x)for x in r.v.coeffs()[::-1]],b)
def test_gauss():
    mp.mp.dps=49
    b0=mp.mpf(13)/71
    y,t=mp.mpf(3)/7,mp.mpf(4)/9
    u,h=1-y,1-t
    def num(p):return mp.fprod(x**k for x,k in zip((u,y,t,h,1-y*h,1-y*t),p))
    D=set((swap(G)if(G[0]^G[1])==10 else G,J,n,l)for G,c,J,n,l,p,d,w in raw(2))
    err=mp.mpf(0)
    for G,J,n,l in D:
        a,d=(i+1-J+b0 for i in n)
        m0=num(f.S[G[0]^G[1]])
        p0=0 if G[0]in (0,1)else num(f.S[G[0]])
        p1=num(f.S[G[1]])if l else 1
        z=1-p0/p1
        ref=mp.beta(a,d-l)if not p0 else mp.beta(a,d)*mp.hyp2f1(l,a,a+d,z)
        ref*=m0**(-J)*p1**(-l)*mp.gamma(J-b0)/mp.gamma(1-b0)/(2*(1+b0))
        base=mp.gamma(1+b0)**2/mp.gamma(1+2*b0)
        K=b0*z*mp.beta(1+b0,1+b0)*mp.hyp2f1(1,1+b0,2+2*b0,z)if p0 else 0
        test=sum(num(p)*value(r,b0)*(K if j else base) for profile,j,p,r in factors(G,J,n,l))
        err=max(err,abs((ref-test)/ref))
    assert err<mp.mpf('1e-41'),err
    print('Gauss',len(D),mp.nstr(err,7),flush=True)
def test_moments():
    for profile in [(6,0),(12,0),(14,0),(6,9),(12,3)]:
        m0,z=profile
        a,c,i,j,_,_=tuple((S-1)*x+y for x,y in zip((1,2,1,1,0,0),rotate(f.S[m0])))
        g=combine(norm()[1],gamma(((1,-1),))[1],gg((1,1),(2,)),gg((a,c),(a+c,)),gg((i,j),(i+j,)))
        V=Engine(profile).run({((-1,-1,-1,-1,0,0),0,0):Series([0,1],prec=7)})
        for n in range(6):
            q=s.cancel(reg(g)[n]*(a+c)*(i+j)/(a*c*i*j))
            U=s.series(q,S,0,1).removeO().expand()
            for h in range(4):
                assert s.expand(V.get((0,n-5,-1-h),0)-U.coeff(S,-h))==0,(profile,n,h)
        print('Beta',profile,flush=True)
if __name__=='__main__':
    test_gauss()
    test_moments()

