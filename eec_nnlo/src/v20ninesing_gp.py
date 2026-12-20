"""Second GP check with both crossed assignments folded, without azimuthal jumps."""
from v20ninesing import guard,path,record,read,SIDES
if __name__=='__main__':guard()
from v20ninesing_fold import nodes,angular,soft
from scipy.special import hyp2f1
import numpy as np
import math,time,sys
def calc(z,order,shape=(1,2,4,1),warp=True):
    z=float(z);st=time.perf_counter()
    n=(order,order,2*((3*order+7)//8),2*((5*order+15)//16))
    arr=[]
    beta=math.asinh(math.sqrt(z/(1-z)))
    for a,w,u,v,W in nodes(n,'legendre',shape):
        if warp:
            W=W*beta*np.cosh(beta*a)/math.sinh(beta)
            a=np.sinh(beta*a)/math.sinh(beta)
        d=np.sqrt(1-z+z*a*a)
        factor=(1-w+d*w)*(d*(1-w)+w)
        base=W*a*((1-a)*(1+a))**5*(w*(1-w))**2/factor**3*(8/np.pi)
        for t,k,j in angular(a,z,u,v):
            wt=base*(1-k*k)*j/((1+t*t)*(1+k*k)**2)
            val=soft(z,a,w,t,k)
            if not np.isfinite(val).all():raise ArithmeticError('nonfinite GP')
            arr.append([*np.sum(wt[:,None]*val,axis=0),np.sum(wt)])
    s,c,f,phase=map(float,np.sum(arr,axis=0))
    out=dict(z=z,order=list(n),shape=list(shape),warp=warp,same=s,cross=(c+f)/2,total=s+(c+f)/2,
             phase_error=phase-hyp2f1(3,3,7,z)/360,seconds=time.perf_counter()-st)
    print(z,n,s,(c+f)/2,out['total'],out['phase_error'],out['seconds'],flush=True)
    return out
if __name__=='__main__':
    for z in (sys.argv[2:]or SIDES):
        for j in map(int,sys.argv[1]):
            p=path(z,'GPfold',j)
            if not p.exists():record(p,calc(z,(16,24,32,44,56)[j]))
