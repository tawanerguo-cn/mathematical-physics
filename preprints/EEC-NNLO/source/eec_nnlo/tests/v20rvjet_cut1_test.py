"""One-point independent checks for the i=1 pentagon contraction."""
from v20rvjet_iweight import *
from mpmath import mp

def eval_poly(v,x):
    return mp.fsum(mp.mpf(str(c))*x**i for i,c in enumerate(v.coeffs()))
def val(R,x):
    return eval_poly(R.u,x)/eval_poly(R.v,x)
def check_lam():
    x=mp.mpf(3)/4;t=mp.mpf('0.47');u=mp.mpf('0.32')
    r=t*(1-u)/(1-t*u)
    X,W=mp.gauss_quadrature(72,'legendre')
    pts=[(((l+1)/2)**4,2*w*((l+1)/2)**3)for l,w in zip(X,W)]
    def f(v):return (1-t*v)**x
    def integ(F):return mp.fsum(w*F(z) for z,w in pts)
    def h(v):return mp.hyp2f1(1,x,1+2*x,1-r*v)
    V0=[1,f(1),h(1)*f(1),-x*t*integ(lambda v:h(v)*f(v)/(1-t*v)),
        -x*r*integ(lambda v:h(v)*f(v)/(1-r*v)),-x*r*integ(lambda v:f(v)/(1-r*v))]
    def evaluate(D):
        return mp.fsum(val(w,x)*V0[k]*mp.fprod(v**i for i,v in zip(p,(t,1-t,u,1-u,1-t*u))) for (p,k),w in D.items())
    cases={(nu,e,p[-1])for E in (7,14)for p,nu,e,y in terms(E,1,0)}
    for nu,eta,g in sorted(cases):
        a=1-eta+g-x;c=1+nu[0]-a;s0=2+nu[1]+nu[2]-a
        target=integ(lambda v:v**nu[1]*(1-v)**nu[2]*(1-t*v)**(-a)*mp.hyp2f1(1+eta,s0,c+s0,1-r*v))
        v,G,J=j1(nu,eta,g)
        got=evaluate(J)
        assert abs(got-target)<mp.mpf('1e-22'),(nu,eta,g,target,got)
def check_angular():
    x=mp.mpf(3)/4
    u=mp.mpf('0.21');w=mp.mpf('0.53')
    m=u+w-2*u*w;d2=4*u*(1-u)*w*(1-w)
    @lru_cache(None)
    def rule(p):return mp.gauss_quadrature(126,'jacobi',p,p)
    def average(a,c,g):
        p=x-mp.mpf('.5')-g
        X,W=rule(p)
        return mp.fsum(y*(m+mp.sqrt(d2)*x0)**a*(1-m-mp.sqrt(d2)*x0)**c for y,x0 in zip(W,X))/mp.beta(mp.mpf('.5'),x+mp.mpf('.5'))/d2**g
    for j in range(3):
        a,c,*_=slope_i(j);a*=x;c*=x
        V=[average(a,c,0),(u-w)*average(a-1,c,0),(1-u-w)*average(a,c-1,0)]
        for f,q,g in [(-1,0,1),(-1,1,0),(1,0,1),(2,0,1)]:
            v=mp.fsum(val(z,x)*u**i*w**k*(u-w)**i0*(1-u-w)**i1*V[l] for (i,k,i0,i1,l),z in angular1(j,f,q,g).items())/d2**g
            ref=average(a+f,c+q,g)
            assert abs(v-ref)<mp.mpf('1e-20'),(j,f,q,g,ref,v)
def test_cut1():
    with mp.workdps(46):
        check_lam()
        check_angular()
if __name__=='__main__':
    test_cut1()
    print('Cut 1 quadratures passed')
