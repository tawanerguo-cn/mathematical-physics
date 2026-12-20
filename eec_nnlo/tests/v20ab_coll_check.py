"""Two checks of the integrated collinear-logarithm block."""
import numpy as np
from scipy.special import roots_legendre,spence
from v20ab_pp import borntrace
from v20ab_coll import ROOT,solve
import json
def gl(n):
    x,w=roots_legendre(n)
    p=(1+x.astype(np.longdouble))/2
    u=lambda s:s**3*(10-15*s+6*s*s)
    return u(p),u(1-p),w*15*p*p*(1-p)**2
def at_mass(z,u,n):
    # Direct angular residues with a common cutoff in r, removed analytically.
    t,ot,w=gl(n)
    x=(1-u)*t[:,None]
    H=1-z*x
    C=1-u-x
    Y=C/H
    W=z*x*Y
    R=C/(1-x)
    r=R*t
    m=u/(1-r)
    y=C*ot/((1-r)*H)
    B=y*H
    Z=z*m/(H*(1-z*y))
    D=(x*y)**2*m/((1-r)*H)/48
    G=borntrace(1-x,1-Y,u,W)
    T=(x*Y)**2*G/(24*H)
    def col(a,b):
        e=r*m/(1-z*a)
        F=e+b
        return (r/F)*2*((F**2+b**2)/e)*borntrace(1-a,1-b-e,u,z*a*F)/(b*(1-z*a))
    j=col(x,y)+col(y,x)
    e=r*m/H
    g=(r/Y)*2*((Y**2+e**2)/y)*G/B
    adj=4*T*(np.log(W*u)*np.log(R)+np.log(R)**2)
    raw=(D*(j*np.log(z*x*y*r*r*m)+2*g*np.log(z*x*y*r*B))-4*T*np.log(W*u*r*r))/t
    own=(1-u)*w@(raw@w+adj[:,0])
    b=C/u
    d=np.log(b);L=np.log(W*u)
    J=(1+b)**2/(2*b**2)*np.log1p(b)-.75-.5/b
    X=4*d*L+4*d*d-3*L-6*d+9.5-2*np.pi**2/3+4*spence(np.asarray(1+b,float))+6*J
    expected=(1-u)*w@(T*X)[:,0]
    return float(own),float(expected)
def ref(z,n):
    p,q,w=gl(n)
    x=p[:,None];mu=q[:,None]
    t=p;y=q
    e=1-z
    H=mu+e*x
    V=mu/H
    # Compute the transfer directly from Xi, without integrated HPLs.
    def B(t):
        return (x*V)**3*t**3/(3*H)*(e/mu**2+e/(1-V*t)**2+2*z*(1+mu*(1-t))/(mu*(1-V*t)))
    A=B(1)
    a=np.log(z*x*V*mu)
    Z2=np.pi**2/6
    M=np.log(y)
    L=np.log(t)
    Li=spence(np.asarray(t,float))
    X0=5-8*Z2-3*a-4*a*M-2*M*M
    D=L*(4*a+8*L-4*M-9)+4*Li+3*(1-1/t)+3*M*(1-1/t**2)
    # Xi-X0 = D; Li2(t) expressed via reflection.
    diff=(B(t)*D+(B(t)-A)*X0)/y
    finite=diff@w
    U=np.log(mu)
    c2=-4*A
    c1=4*a*A
    c0=(5-8*Z2-3*a)*A
    return np.array([w@b[:,0] for b in [c2,c1+c2*U,c0+c1*U+c2*U*U/2,
            finite[:,None]+c0*U+c1*U*U/2+c2*U**3/6]],float)
def run():
    checks=[];local=[]
    for z,u in [(.5,.075),(.14,.135),(.87,.045)]:
        a,b=at_mass(z,u,104)
        print('fixed',z,u,a,b,abs(a-b),flush=True)
        local.append(dict(z=z,u=u,raw=a,analytic=b,abs_error=abs(a-b)))
    for z in [.5,.25,.75,.1,.9,.05,.95,.01,.99]:
        a=ref(z,238)
        b=ref(z,348)
        v=np.array(list(map(float,solve(z,int(70/(1-z)**.5)))))
        disc=max(abs(b-v)/(1+abs(v)))
        print(z,v,b,disc,flush=True)
        checks.append(dict(z=z,GL238=a.tolist(),GL348=b.tolist(),relative=disc))
    out=dict(fixed=local,full=checks)
    (ROOT/'results/v20ab_coll_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    assert max(x['relative'] for x in checks)<1.e-8
    assert max(x['abs_error'] for x in local)<2.e-6
if __name__=='__main__':run()
