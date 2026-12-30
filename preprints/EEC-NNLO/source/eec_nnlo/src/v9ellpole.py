"""A crossing term with all eight dimensions integrated through the two highest poles."""
from v7energy import root,mp,Q
from v4moments import rrblocks
import numpy as np
from scipy.integrate import quad
from scipy.special import spence,hyp2f1
from math import log,log1p,comb,pi
import json

def coefficient():
    m=(3,0,0,0,0,0,0,1,0,0) # s12^3 s34
    out={}
    for c,w,e,p in rrblocks('RRg'):
        if tuple(sorted(e))==(5,10,20,24,29,30):
            out[c]=out.get(c,0)+p[m]*w
    assert out['FFA'].coeffs()==[Q(-1,2),Q(1,2)]
    assert out['FAA']==-out['FFA']/2
    return {c:list(map(str,p.coeffs())) for c,p in out.items()}

def analytic(z):
    # leading pole, closed form
    z=mp.mpf(str(z));q=z/(1-z)
    b=mp.zeta(2)-sum(mp.mpf(1)/n**2 for n in range(1,5))-mp.polylog(2,-q)
    for n in range(1,5):
        L=mp.log1p(q)/n-q*mp.hyp2f1(1,n+1,n+2,-q)/(n*(n+1))
        b+=(-1)**n*comb(4,n)*L-mp.beta(5,n)*mp.hyp2f1(n,5,n+5,z)/n
    return b*z**3/(1-z)
def semi(z):
    def f(x):
        X=1-x;K=1-z*x;Y=X/K
        lY=log(x*(1-z)/K)
        s=-lY-sum(Y**k/k for k in range(1,5))
        u=-spence(1-Y)+sum(Y**k/k**2 for k in range(1,5))
        v=-spence(1-Y)-.5*lY*lY+sum(Y**k*sum(1/j for j in range(1,k+1))/k for k in range(1,5))
        w=-log(1-z)*lY-spence(1+z/(1-z))+spence(1+z*x/K)
        for k in range(1,5):
            w-=Y**k*(log1p(-z*Y)/k+z*Y*hyp2f1(1,k+1,k+2,z*Y)/(k*(k+1)))
        H=2.5+log(z*(1-z))+2*log(x*Y*X)+.5*log((1-z)/K)
        return x**4/X*(s*H+2*(u+v)-w/2)
    r,e=quad(f,0,1,epsabs=2e-12,epsrel=1e-10,limit=180)
    return -z**3/(1-z)*r

def direct(z,n):
    # Independent DE integration without log moments.
    t=np.arange(-n,n+1,dtype=np.longdouble)*np.longdouble(5)/n
    r=np.exp(np.sinh(t));A=1/(1+r);B=r*A;W=A*B*np.cosh(t)*5/n
    x,X=A[:,None],B[:,None]
    u,U=A[None,:],B[None,:]
    K=(1-z)+z*X; Y=X/K;y=Y*u
    D=(1-z)/(1-z+z*X*U)
    base=z**3/(1-z)*W[:,None]*W[None,:]*x**4*y**4/(x*(1-z)+X*U)
    mu=2.5+log(z*(1-z))+2*np.log(x*y*X*U)+np.log(D)/2
    return float(np.sum(base)),float(-np.sum(base*mu))

def run():
    mp.dps=55
    obj=dict(term='One aligned RRg denominator block, labelled pair 01 only. Includes N5, excludes color monomials.',trace=coefficient(),FFA={})
    for z in (.01,.05,.1,.25,.5,.75,.9,.95,.99):
        a=analytic(z);b=semi(z);x,y=direct(z,145);p,q=direct(z,215)
        err=max(abs(float(a)-p)/abs(p),abs(b-q)/abs(q))
        print(z,float(a),b,err,flush=True)
        assert err<1e-7
        obj['FFA'][str(z)]=dict(eps_m3=mp.nstr(a,32),eps_m2=q,DE145=[x,y],DE215=[p,q],one_axis_m2=b,relative_discrepancy=err)
    (root/'results/v9ellpole.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__':run()
