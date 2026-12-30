"""Cumulative finite-mass diagnostics. NO replacement of the missing low-mass tail."""
from primary_fixed import *
from primary_fixed_mc import zs,net,stats
from scipy.special import spence,roots_legendre
from multiprocessing import Pool
from primary_match import massive
from mpmath import mp
import json,time
b=2/3

def primitive(x):
    L=mp.log(x);Li=mp.polylog(2,-x);Li3=mp.polylog(3,-x)
    W=L**2-4*L*mp.log1p(x)-4*Li-mp.pi**2/3
    return (L**3/3+4*L*Li-8*Li3-mp.pi**2*L/3+(2*x+x*x/2)*W+
        5*L-7*x*x/2-6*x+(2*x*x+6*x)*L+3*L*L/2-6*(L*mp.log1p(x)+Li))

def integrated(x):
    # x lies in (0,1). Stable Li_3(-x) expansion by duplication? Direct convergent Euler transform.
    l=np.log(x)
    li=spence(1+x)
    # alternating sum Li3(-x) = -x sum_n (-x)^n/(n+1)^3, Euler acceleration
    t=x/(1+x)
    f=np.zeros_like(x)
    h=k=0
    for j in range(1,69):
        h+=1/j;k+=1/j**2
        f-=(h*h+k)/(2*j)*t**j
    W=l*l-4*l*np.log1p(x)-4*li-np.pi**2/3
    p=(l**3/3+4*l*li-8*f-np.pi**2*l/3+(2*x+x*x/2)*W+
        5*l-3.5*x*x-6*x+(2*x*x+6*x)*l+1.5*l*l-6*(l*np.log1p(x)+li))
    return (6*1.2020569031595942854+np.pi**2/2-9.5)-p

def counter(z,u,n=120):
    if u>=1:return 0.0
    # integral from u to 1. Solve S>=u separately for each of the two measured-pair classes
    t,w=roots_legendre(n)
    y=np.zeros(2)
    for j in range(2):
        if j==0:
            d=(1+u)**2-4*u/z
            if d<=0:continue
            lower=2*u/z/(1+u+np.sqrt(d));upper=(1+u+np.sqrt(d))/2
        else:lower=u/(1-z+u*z);upper=1
        # log-uniform D, sin^2 endpoint damping
        p=(t+1)/2
        a=p**3*(10-15*p+6*p**2)
        l=-np.log((1-z*upper)/(1-z*lower))
        r=(1-z*lower)*np.exp(-l*a)
        X=lower+(1-z*lower)*(-np.expm1(-l*a))/z
        A=(1-upper)+(1-z*upper)*np.expm1(l*(1-p)**3*(1+3*p+6*p**2))/z
        B=(1-z)*X/r;S=z*X*A/r
        if j==1:B,S=S,B
        # Tree factor grouped with A^2 in the measure
        J=w/2*30*p*p*(1-p)**2*l*r/z
        y[j]=np.sum(J*X**2*A/(2*r**3)*(A*A+B*B+2*S)/B*integrated(u/S))*(1+j)
    return y.sum()

def slab(args):
    k,i=args
    seed=430651+10007*k+19*i
    start=time.perf_counter()
    width=np.log(10)
    def mix(v):
        u=10**(-k-v[:,0])
        w=np.column_stack([v[:,1:3],v[:,1:3],v[:,3:]])
        return (width*u)[:,None]*mixed(w,u,zs)[:,:,0]
    def prim(v):
        u=10**(-k-v[:,0])
        return (width*u)[:,None]*np.column_stack([adapted(v[:,1:],u,z)[:,0] for z in zs])
    vals=[net(f,d,15,seed+j) for j,(d,f) in enumerate([(5,prim),(6,mix)])]
    return i,k,np.array(vals)
def run():
    dm=json.loads((ROOT/'results/primary_match.json').read_text())['points']
    F=np.array([float(dm[str(z)]['F0']) for z in zs])
    out=dict(z=zs,F0=list(F),meaning='each row is a contribution from the indicated decade in u; the unsampled tail is NOT zero',
       powers=15,replicates=12,seed='430651+10007*k+19*i+j, i=0,...,11, j=0 PP,1 PS',decades=[])
    start=time.perf_counter()
    with Pool(6) as pool:
        for k in range(5):
            a=np.array([v for i,j,v in pool.map(slab,[(k,i) for i in range(12)])])
            def ctr(n):
                return np.array([b*(counter(z,10**(-k-1),n)-counter(z,10**(-k),n)) for z in zs])
            c=ctr(176)
            d=ctr(112)
            rows=a.sum(1)-c-np.log(10)*b*F
            info=stats(rows)
            out['decades'].append(dict(k=k,lo=10**(-k-1),hi=10**(-k),integrated_antenna=c.tolist(),
             GL_diff=abs(c-d).tolist(),measured_PP_PS=a.tolist(),subtracted=info))
            print(k,'mean',np.round(info['mean'],5),'se',np.round(info['se'],5),'elapsed',time.perf_counter()-start,flush=True)
            (ROOT/'results/primary_slice.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
