"""Independent angular quadrature using the soft fractions rather than the decay frame."""
from v18joint import angular,mp,root,json,np
from v17joint_check import liftcheck
from scipy.special import roots_jacobi
def rule(n,a):
    x,w=roots_jacobi(n,a,a)
    return (x+1)/2,w/sum(w)
def quad(n,b):
    h=1+b
    x,w=rule(n,b)
    y,v=rule(n+1,b)
    t,W=rule(n+2,b-.5)
    x=x[:,None];y=y[None,:];w=w[:,None]*v[None,:]
    X=x*(1-x);Y=y*(1-y);R=x+y-2*x*y;J=(x-y)**2
    out=np.zeros(6)
    for c,a in zip(2*t-1,W):
        d=R-2*np.sqrt(X*Y)*c
        L=(1-R/2)*(R/d-1)/(X*Y)+h*J/d**2-2/d
        K=1/d-J/d**2
        g=(1/X+1/Y-4+X+Y)/(d*(1-d))
        q=(2-2*(X+Y)/h)/(d*(1-d))
        spin=2*(X+2*Y)/(h*d*(1-d))-((y-x+(2*x-1)*d)**2+2*(x-y+(2*y-1)*d)**2)/(d*(1-d))**2
        out+=a*np.array([np.sum(w*m)for m in [1/(X*Y),L,K,g,q,spin]])
    L,K,_=angular(mp.mpf(str(b)))
    P=(1+2*b)/b
    ref=np.array([4*P*P,L,K,4*P*(2*P-2+h/(4*h+2)),4*P*(1-1/(2*h+1)),0],float)
    dev=float(np.max(abs(out-ref)/(1+abs(ref))))
    print(n,b,dev,out,flush=True)
    return dict(n=n,b=b,direct=out.tolist(),analytic=ref.tolist(),scaled=dev)
if __name__=='__main__':
    mp.dps=32
    rows=[quad(n,b)for n in [64,126,194]for b in [2,3,4]]
    checks=[liftcheck(a,H,b) for a,H in [(.01,.05),(.1,.3),(.45,.02),(.6,.05),(1.,.01)]for b in [.25,.45,.7]]
    (root/'results/v18joint_check.json').write_text(json.dumps(dict(angular=rows,mapped=checks),indent=1)+'\n')
