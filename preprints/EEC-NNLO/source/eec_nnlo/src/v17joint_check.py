"""Independent checks: quadrature of the lifted kernel, unmarked daughters and angular root."""
from v17joint import *
from scipy.special import beta, betainc, gammaln, roots_legendre, roots_jacobi, spence
from scipy.integrate import quad
from functools import lru_cache
def liftcheck(a,H,b):
    # Use Dirichlet triangle minus y,alpha >= a for soft target.
    # Direct integral below instead integrates alpha at fixed y.
    h=1+b;B=beta(h,h);c=np.array([1.,1.,0.])
    P=np.array([(-3+b)/2,-2+h/(6+4*b),1-1/(3+2*b)])
    D=np.array([float(k)for k in parts(mp.mpf(str(b)))[:3]])
    remainder=0.
    if 2*a<1:
        # Remap triangle alpha,beta >= a using symmetric Jacobi rule
        v,t=roots_jacobi(96,b,0);v=(v+1)/2;t=t/2**(1+b)
        s=1-2*a
        # remove algebraic endpoint of z integration by Gauss-Jacobi
        remainder=s**(2+b)*np.sum(t[:,None]*t*(1-v)*((a+s*v)*(a+s*(1-v)*v[:,None]))**(b-1))
    Jsoft=np.exp(2*gammaln(b)+gammaln(h)-gammaln(1+3*b))-remainder
    Jreg=B*beta(b,2*h)*betainc(b,2*h,a)
    Z=c/b**2+D*H**(-b)/b-c*Jsoft-P*Jreg
    def piece(y,i):
        u=0 if y>=.5 else 2*(1-y)**(2*b)*beta(b,h)*(1-betainc(b,h,y/(1-y)))
        return c[i]*u+B*P[i]*(1-y)**(1+2*b)+Z[i]*h*(2+b)*(y/a)*(1-y/a)/a**b
    def run(i):
        return quad(lambda t:piece(a*t**(1/b),i),0,1,points=[(.5/a)**b] if a>.5 else [],epsabs=1e-12,epsrel=1e-13)[0]*a**b*b
    err=max(abs(np.array(list(map(run,range(3))))-c-D*H**(-b)*b))
    return dict(a=a,H=H,b=b,scaled_b2=float(err))
def marked(b):
    # x=actual quark fraction, not marked. Transform x and 1-x separately.
    z,w=roots_legendre(80);t=(z+1)/2;w=w/2
    # alpha and beta Sudakov powers transformed to uniform variables.
    # The lower bound on alpha splits the two orientations exactly.
    def average(r):
        boundary=r[:,None]**b*t
        v=t[:,None,None];q=boundary[None]
        u=q*v
        # integrate third variable u^b from zero to the actual gate using its midpoint
        return np.sum(w[:,None,None]*w*(u*q+q*(1-q)),axis=(0,2))
    v=np.zeros(5)
    for right in (False,True):
        l=t**(1/b)/2;r=1-l;x,y=(r,l)if right else(l,r)
        jac=w*2**(-b)*r**(b-1)
        X=x*y
        q=x*(2-2*y+(1+b)*y*y)
        M=np.array([q*average(x),q*average(y),(1-X)**2*average(x),X*(1-2*X/(1+b))*average(x),q*average(np.ones_like(x))])
        v+=M@jac
    m=lambda j:np.array(list(map(float,moments(mp.mpf(str(b)),j,0))))
    e=np.r_[m(1)/2-m(2)/6,m(0)[0]/3]*b
    return dict(b=b,max_abs=float(max(abs(e-v))),direct=v.tolist(),beta=e.tolist())
def hard(z,n,b):
    t,w=roots_legendre(n);t=(t+1)/2;w=w/2
    e=t**4+(1-t)**4;r=t**4/e;k=(1-t)**4/e
    D=1-z*r;Y=k/D;J=(r*Y)**2/(2*D)*w*4*(t*(1-t))**3/e**2
    i=z*r*Y;j=(1-z)*r/D
    scale=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    @lru_cache(None)
    def integrand(v):
        h=1+complex(b);a=0
        for H,A,B in [(i,j,k),(j,k,i),(k,i,j)]:
            tree=2*H/(A*B)+h*(A/B+B/A)+2*complex(b)
            a+=np.sum(J*tree*np.exp(complex(b)*sum((1+s)*np.log(x)for s,x in zip(v,[H,A,B]))))
        return scale*(mp.mpf(float(a.real))+mp.j*float(a.imag))
    return integrand
def angles(z,row):
    def f(b):
        data=value(b,z,hard(z,150,b))
        M,L,R,S=[data[5*i:5*i+5]for i in range(4)]
        return [i-j for i,j in zip(M+R,L+S)]
    ref=np.array(row['full']+row['endpoints_removed'])
    v=series(f,30,'.055')
    return np.max(abs(v-ref)/(1+abs(ref)),axis=0).tolist()
if __name__=='__main__':
    mp.dps=42
    checks=[liftcheck(a,H,b)for b in [.25,.50,.75]for a,H in [(.023,.46),(.32,.08),(.50,.13),(.87,.04),(1.,.015)]]
    frac=[marked(b)for b in [.25,1/3,.5]]
    pts0=json.loads((root/'results/v17joint.json').read_text())['points']
    out={z:angles(float(z),r)for z,r in pts0.items()}
    print(checks,frac,out,flush=True)
    (root/'results/v17joint_check.json').write_text(json.dumps(dict(lift=checks,fractions=frac,angular_scaled=out),indent=1)+'\n')
