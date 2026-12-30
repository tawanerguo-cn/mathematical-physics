"""Direct complex transverse angular average against the two-Schwinger-parameter moment."""
from math import gamma
from scipy.special import roots_jacobi
from pathlib import Path
from functools import lru_cache
import numpy as np,json
root=Path(__file__).resolve().parents[1]
@lru_cache(None)
def jac(n,A=0,B=0):
    # scipy evaluates the removable n=1 ratio before selecting its limit.
    with np.errstate(invalid='ignore'):t,w=roots_jacobi(n,B,A)
    assert np.isfinite(t).all() and np.isfinite(w).all()
    return (1+t)/2,w*2**(-1-A-B)
def direct(n,x,y,z,A,B,C):
    q=2+A+B+C
    u,w=jac(n)
    def part(y,z,A,B):
        r,W=jac(n,2*B+1)
        r=r[:,None]/2
        V=r*r
        U=1+V+2*r*np.cos(np.pi*u)
        M=x*y*U+x*z*V+y*z
        low=W@(U**A*M**(-q))@w /2**(2*B+1)
        v,W=jac(n,1,1+2*C)
        v=v[:,None]
        h=1-v*v
        phase=np.pi-2*np.arcsin(v/np.sqrt(2))
        U=1+4*h*h+4*h*np.cos(phase*u)
        M=x*y*U+x*z+4*y*z*h*h
        high=W@(U**A*M**(-q)*(1+v)**(1+2*C)*phase/np.pi)@w*2**(4+2*C)
        return low+high
    return x*y*z*(x*y)**A*(x*z)**B*(y*z)**C*(part(y,z,A,B)+part(z,y,B,A))
def schwinger(n,x,y,z,A,B,C):
    def F(u,v):
        m=z*u+y*v
        return m**C*(x+m)**(-C-1)
    u,w=jac(n,-0.0,-1-A)
    v,W=jac(n,B,-1-B)
    U=(.5+.5*u)[:,None]
    val=2**A*w@(U**A*F(U,v))@W
    u,w=jac(n,A)
    v,W=jac(n,0,-1-B)
    U=(u/2)[:,None];V=.5+.5*v
    val+=2**(B-1-A)*w@((1-U)**(-1-A)*V**B*F(U,V))@W
    def lower(A,B,y,z):
        u,w=jac(n,A+B+C+1)
        v,W=jac(n,B)
        U=(u/2)[:,None]
        m=z+y*v
        f=m**C*(x+U*m)**(-C-1)*(1-U)**(-A-1)*(1-U*v)**(-B-1)
        return 2**(-2-A-B-C)*w@f@W
    val+=lower(A,B,y,z)+lower(B,A,z,y)
    return gamma(1+C)/(gamma(-A)*gamma(-B)*gamma(2+A+B+C))*val
def run(n=48):
    table=[]
    for x,y,z in ((.3,.2,.5),(.45,.48,.07),(.14,.36,.5)):
        for a,b,c in ((-.2,-.4,-.6),(-.45,-.35,-.25),(-.6,-.5,-.2)):
            lhs=direct(n,x,y,z,a,b,c)
            rhs=schwinger(n,x,y,z,a,b,c)
            diff=abs(lhs/rhs-1)
            table.append(dict(x=x,y=y,z=z,A=a,B=b,C=c,transverse=lhs,dual=rhs,relative=diff))
    peak=max(e['relative']for e in table)
    print(n,peak)
    assert peak<1e-9
    (root/'results/v20mixtri_numeric.json').write_text(json.dumps(dict(order=n,peak=peak,rows=table),indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
