"""Coupled s13 s23 master, detectors 12, N5 included, b=-epsilon."""
from v15gauss import root,mp,json,np
from scipy.special import roots_legendre
from functools import lru_cache
def pref(h):
    n=2*h+1
    return mp.exp(3*mp.euler*(1-h))*mp.gamma(n)*mp.beta(h,h)/(2*h*mp.gamma(h)*mp.gamma(4*h-1))
def bracket(t):
    # split p<x, x<p
    a=1-t;L=mp.log(t);M=mp.log(a)
    A=-M/t
    B=L/t
    g=mp.polylog(2,-a/t)
    return (1/t,A+B-1/t,(3-2*mp.zeta(2)-g)/t-A-B-(1/t+a*M/t**2-L/a)/2)
def analytic(z):
    z=mp.mpf(str(z))
    def F(r,j):
        if r==0 or r==1:return 0
        t=z*r;a=1-t
        B=bracket(t)
        s=mp.log(z*(1-z)*r**2*(1-r)**4/a**2)
        return r**2*(1-r)**2/a**2*mp.fsum(B[j-k]*s**k/mp.factorial(k)for k in range(j+1))
    v=[mp.quad(lambda x:F(x,j),[0,.5,.9,1])for j in range(3)]
    P=mp.taylor(lambda b:pref(1+b)/(2+2*b),0,2)
    return [mp.fsum(v[i]*P[j-i]for i in range(j+1))for j in range(3)]
@lru_cache(None)
def rule(n):
    t,w=roots_legendre(n)
    t=(t+1)/2;v=(1-t)
    d=t**3+v**3
    return t**3/d,1.5*w*(t*v)**2/d**2
def ibp(z,n):
    # Direct both logarithmic derivatives, no radial parameter integrated out
    t,w=rule(n)
    u,v,s=np.meshgrid(t,t,t,indexing='ij')
    W=w[:,None,None]*w[None,:,None]*w[None,None,:]
    out=np.zeros(3)
    for l,c in zip(t,w):
        for x,r,p,q,J in [(l,l*u,v,s,l),(l*u,l,u*v,s,l*u),(l*u*v,l,u,v*s,l*u*v),(l*u*v*s,l,u,v,l*u*v)]:
            a=1-z*r
            H=a+z*r*p*q/x
            A=q*(a+z*r*p)/H;B=p*(a+z*r*q)/H;C=p*q/H
            # log-v1 log-v2 divergence subtracted operator
            d0=(x+3*A)*(x+3*B)-x*(1-x)-3*(C-A*B)
            d1=(3*x+2*A)*(x+3*B)+(x+3*A)*(3*x+2*B)-3*x*(1-x)-2*(C-A*B)
            d2=(3*x+2*A)*(3*x+2*B)
            T=W*c*J*r**2*(1-r)**2*(1-x)*(1-p)*(1-q)/(x**2*H**3)
            L=np.log(z*(1-z)*r**2*(1-r)**4*x*((1-x)*(1-p)*(1-q)/H)**2)
            out+=[np.sum(T*a0)for a0 in (d0,d1+L*d0,d2+L*d1+L*L*d0/2)]
    return np.convolve(out,list(map(float,mp.taylor(lambda b:pref(1+b),0,2))))[:3]
def run(z):
    mp.dps=32
    a=analytic(z)
    print('analytic',z,a,flush=True)
    ns=[22,32,44] if z<.9 else [28,40,54]
    v=[ibp(z,n)for n in ns]
    e=np.max(abs((np.array(v)-np.array(a,float))/(1+abs(np.array(a,float)))),axis=1)
    print(z,v[-1],e,flush=True)
    return dict(analytic_b=list(map(str,a)),ibp=[x.tolist()for x in v],orders=ns,scaled=e.tolist())
if __name__=='__main__':
    from multiprocessing import Pool
    zs=[.01,.05,.1,.25,.5,.75,.9,.95,.99]
    with Pool(3)as pool:L=pool.map(run,zs)
    (root/'results/v16linked.json').write_text(json.dumps(dict(scope='1/(s13 s23), b=-eps, N5 and pair 12, before trace weights',points=dict(zip(zs,L))),indent=1)+'\n')
