"""Compare boundary functions with the direct conditional angular integrals."""
from v20jpent_l2 import *
from v20jpent_check import regular_axis
from scipy.integrate import quad_vec
from scipy.special import hyp2f1,digamma
import numpy as np,math
def direct(tag,B0,t,u):
    omega=(1-t*u)/(1-t);hh=4*B0
    def angle(w):
        m=(1-u)*(1-w);n=w*u
        x=max(m,n);sig=min(m,n)/x
        a=-3*B0
        if sig==1:return np.array([0.,0.])
        return np.array([x**a*hyp2f1(-a,-a-B0,1+B0,sig),
               (1-u-w)*x**(a-1)*hyp2f1(1-a,1-a-B0,1+B0,sig)])
    def H(q):return hyp2f1(1,hh,1+hh,q)
    def v(w):
        g=H(w/omega)-1 if tag=='r' else H(w)-1 if tag=='v' else H(w/(1-omega))
        return np.kron([1.,g],angle(w))
    s0=v(0)
    if tag!='v':s1=v(1);q0=0*s1
    else:
        s1=np.kron([1.,-hh*(digamma(1+hh)+np.euler_gamma)],angle(1))
        q0=np.kron([0.,-hh],angle(1))
    def f(w):
        x=1-w
        if w<=0 or x<=0:return np.zeros(8 if tag=='v'else 10)
        y=v(w)
        w0=B0*w**(hh-1)*(x**B0*y-s0)
        w1=-B0*x**(B0-1)*(w**hh*y-s1-q0*np.log(x))
        if tag=='v':return np.r_[w0,w1]
        r=omega if tag=='r' else 1-omega
        return np.r_[w0,w1,B0*w**hh*x**B0*y[:2]/(w-r)]
    z=quad_vec(f,0,1,points=[1-u],epsabs=2e-11,epsrel=2e-11)[0]
    z[:4]+=s0/4;z[4:8]+=-s1+q0/B0
    return z
def propagated(tag,bp,t,u):
    if tag=='r':s0=atw0();V=system_r(True)
    else:s0=zini(tag);V=zsystem(tag,True)
    left=sum(bp**k*np.array(q,float).ravel()for k,q in enumerate(s0))
    E=[np.array(q,float)for q in V]
    end=regular_axis(u,bp,left,E[2]+(E[5]if len(E)==6 else 0),(1,E[3]))
    args=[(1,E[1]),(u,E[4])]
    if len(E)==6:args.append((2-1/u,E[5]))
    F=regular_axis(t,bp,end,E[0],*args)
    G=(t**2*(1-t)**5*u*(1-u)**4/(1-u*t)**8)**bp
    return F[::3]/G
def run():
    rows=[]
    for tag in ['v','z','r']:
        for b0 in [.01,.005,.0025]:
            u=.43;t=.34
            y=direct(tag,b0,t,u)
            z=propagated(tag,b0,t,u)
            print(tag,b0,np.round(y-z,9),max(abs(y-z)),flush=True)
            rows.append(dict(tag=tag,b=b0,t=t,u=u,observed=y.tolist(),dlog=z.tolist(),err=float(max(abs(y-z)))))
    (results/'v20jpent_tcheck.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

