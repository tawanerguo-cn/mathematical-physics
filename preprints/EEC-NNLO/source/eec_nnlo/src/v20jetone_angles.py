"""Convergent independent radial checks of the nested angular bubbles."""
import json
from scipy.special import roots_jacobi,hyp2f1,gamma
import numpy as np
from v20jetone import results

def beta_quad(n,a,b):
    with np.errstate(invalid='ignore'):
        x,w=roots_jacobi(n,b-1,a-1)
    return (1+x)/2,w/2**(a+b-1)

def first(h,x,y,m,n):
    r=1-x-y
    lam=r*(1-r);C=y*(1-y)/(r*(1-r));p=y/(x+y)
    t,w=beta_quad(n,h-m,1+m-h)
    u=np.sum(w*hyp2f1(.5,1,h,4*(p*p/C)*t*(1-t)))
    v=gamma(1+m-h)*gamma(h-m)*hyp2f1(1+m-h,h-m,h,p*p/C)
    return abs(u/v-1)
def second(h,l,n):
    # radial variable U=|u|^2, invert the upper half U>1 and integrate the
    # polar average of |u-e|^-2.  Split off the noninteger branch at U=1.
    b=h-1; q=2*h-3
    s=0.
    for alpha in [1+2*b-l,l-2*b]:
        t,w=beta_quad(n,alpha,1)
        s+=np.sum(w*hyp2f1(1,2-h,h,t/2))/2**alpha
        t,w=beta_quad(n,1,1)
        v=np.sum(w*(1-t/2)**(alpha-1)*hyp2f1(1,2-h,4-2*h,t/2))*gamma(h)*gamma(q)/(2*gamma(h-1)*gamma(2*h-2))
        p,weights=beta_quad(n,q+1,1)
        u=np.sum(weights*(1-p/2)**(alpha-h))*gamma(h)*gamma(-q)/gamma(2-h)/2**(q+1)
        s+=u+v
    ref=gamma(h)*gamma(l-2*b)*gamma(1+2*b-l)*gamma(b)/(gamma(l-b)*gamma(1+3*b-l))
    return abs(s/ref-1)
def run():
    out={}
    for n in [24,64,128]:
        a=max(first(m+.37,x,y,m,n)for m in (1,2)for x,y in ((.3,.4),(.08,.63),(.06,.17)))
        # A common convergence strip for both pieces of the continuation.
        b=second(1.27,1,n)
        out[n]=dict(v=float(a),u=float(b))
    print(out)
    (results/'v20jetone_angles.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
