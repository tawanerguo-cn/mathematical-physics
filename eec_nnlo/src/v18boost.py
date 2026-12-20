"""Independent C-weight check with physical cluster masses and boosted quadrupoles."""
from v18answer import *
from scipy.special import roots_jacobi,hyp2f1,beta
import numpy as np
def physical(h,n):
    def rule(a,b):
        t,w=roots_jacobi(n,b-1,a-1)
        return (1+t)/2,w/w.sum()*beta(a,b)
    def kernel(a,b):
        r=1+a-b;s=1+b-a
        def transverse(d):
            return d*2*h/(2*h+1)*hyp2f1(1,.5,h+1.5,1-d)
        x=transverse(4*a/r**2);y=transverse(4*b/s**2)
        return .75*r*s*(1-a-b)*(x+y-(1+1/(2*h))*x*y)
    y,w=rule(3*h-3,2*h)
    one=w@kernel(0,y)/beta(3*h,2*h)
    def pair(i,j,obs):
        x,w=rule(h+i,2*h+j);u=x[:,None];v=x[None,:]
        return w@((abs(u-v)**(2*h))*obs(u*v,(1-u)*(1-v)))@w
    return one,pair(-1,-2,kernel)/pair(0,0,lambda a,b:1)
def prediction(h):
    f,g,F=map(asmp,weighted(h,256));u,w=mass(h,0);r,t=mass(h,1)
    a,b=(t*f-w*g)/(u*t-r*w),(u*g-r*f)/(u*t-r*w)
    m,n=W(h,2,3,-1,-2)
    return [float(z.real)for z in (F,a*m+b*n)]
if __name__=='__main__':
    mp.dps=40;ctx.prec=300;results=[]
    for h in ('2.64','3.33','4.19'):
        z=prediction(mp.mpf(h))
        for n in (24,56,128):
            x=physical(float(h),n)
            err=max(abs(a/b-1)for a,b in zip(z,x))
            print(h,n,z,x,err)
            results.append(dict(h=h,n=n,from_chart=z,boost=x,relative=err))
        assert err<1.e-9
    (root/'results/v18boost.json').write_text(json.dumps(results,indent=1)+'\n')
