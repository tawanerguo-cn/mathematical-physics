"""Analytic c-azimuth integration of uncut primary RR when neither detector sees the daughters."""
from abrr_angles import normal,density
from abrr_wick import matrix,ROOT
import numpy as np
import json,time
from functools import lru_cache
from scipy.special import hyp2f1,roots_jacobi
from scipy.stats import qmc
from math import comb

@lru_cache(None)
def grouped(D):
    den,mon,M=matrix(D)
    return np.array(den),np.array([w for w in mon if len(w)==3]),M[:,0,[i for i,w in enumerate(mon) if len(w)==3]]
def kin(arg,z):
    x,y0,rho,t=arg.T
    top=(1-x)/(1-z*x)
    y=y0*top
    m=(1-x)*(1-y0)
    ab=z*x*y
    A=x-ab
    B=y-ab
    Z=z*m/((1-z*x)*(1-z*y))
    u=rho*A*t
    h=rho*B*(t+Z-2*t*Z)
    width=rho*B*2*np.sqrt(t*(1-t)*Z*(1-Z))
    return x,y,top,m,ab,A,B,Z,u,h,width

def mean_inverse(h,delta,D):
    """<1/(h+width*cos phi)> with delta=1-(width/h)^2.
    Continue analytically near the internal collinear point to avoid roundoff in 1-delta.
    """
    from scipy.special import gamma
    if D==4:return 1/(h*np.sqrt(delta))
    out=np.zeros_like(h)
    eps=(4-D)/2
    use=(delta<.05) & (abs(np.sin(np.pi*(eps+.5)))>1e-5)
    if np.any(use):
        t=delta[use]
        singular=gamma(1-eps)*gamma(.5+eps)/np.sqrt(np.pi)*t**(-.5-eps)*(1-t)**eps
        regular=2*eps/(1+2*eps)*hyp2f1(.5,1.,1.5+eps,t)
        out[use]=singular+regular
    a=1-delta[~use]
    out[~use]=hyp2f1(.5,1.,1-eps,np.clip(a,0.,1.))
    return out/h

def kernel(arg,z,D=6,pg=False,check=None):
    x,y,top,m,ab,A,B,Z,u,h,width=kin(arg,z)
    rho=arg[:,2]
    s=m*(1-rho)
    o=np.ones(len(x))
    a=np.zeros(len(x))
    # Each denominator is proportional to 1, v or d-v.
    if not pg:
        base=np.array([ab,u,a,A-u,B,rho*m,2*s])/2
        slope=np.array([0,0,1,0,-1,0,0])/2
        denfix=np.array([a,a,u,A-u+s,1-y,o,o,1-x])
        d=B+s
        id_neg=6
    else:
        base=np.array([u,ab,a,A-u,rho*m,B,2*s])/2
        slope=np.array([0,0,1,0,0,-1,0])/2
        denfix=np.array([a,a,ab,A-u+s,o,o,m,1-x])
        d=1-rho*m-u
        id_neg=4
    den,mon,M=grouped(D)
    alpha,beta=(den==5).sum(axis=1),(den==id_neg).sum(axis=1)
    assert max(alpha+beta)<=2
    fixed=np.prod(denfix[den],axis=1)
    p,q,r=base[mon[:,0]],base[mon[:,1]],base[mon[:,2]]
    l,t,b=slope[mon[:,0],None],slope[mon[:,1],None],slope[mon[:,2],None]
    pol=(p*q*r,l*q*r+p*t*r+p*q*b,l*t*r+l*q*b+p*t*b,l*t*b+0*p)
    coeff=np.stack([M@c for c in pol],axis=0)/fixed[None,:,:]
    # alpha=2 implies a vanishing constant term independently in each graph pair
    assert np.max(abs(coeff[0,alpha==2,:]),initial=0)==0
    if check is not None:
        v=h+width*check
        return np.sum(sum(coeff[j]*v**j for j in range(4))/(v**alpha[:,None]*(d-v)**beta[:,None]),axis=0)
    @lru_cache(None)
    def moments(side,k):
        y0=h if side==0 else d-h
        if k==0:return o
        if k==1:return y0
        if k==2:return y0*y0+width**2/(D-2)
        if k==3:return y0**3+3*y0*width**2/(D-2)
        assert k<0 and k>=-2
        if side==0:
            assert k==-1
            delta=(rho*B*(arg[:,3]-Z)/h)**2
            return mean_inverse(h,delta,D)
        else:delta=(y0-width)*(y0+width)/y0**2
        w=np.minimum(1.,np.maximum(0.,1-delta))
        if D==4:
            return (1/np.sqrt(delta) if k==-1 else delta**(-1.5))*y0**k
        return y0**k*hyp2f1(-k/2,(1-k)/2,(D-2)/2,w)
    def master(j,a,b):
        n=j-a
        if not b:return moments(0,n)
        if n==-1:
            assert b==1
            return (moments(0,-1)+moments(1,-1))/d
        return sum((-1)**k*comb(n,k)*d**(n-k)*moments(1,k-b) for k in range(n+1))
    out=np.zeros_like(x)
    for i,(a,b) in enumerate(zip(alpha,beta)):
        for j in range(4):
            col=coeff[j,i]
            if np.any(col):out+=col*master(j,int(a),int(b))
    return out

def integrand(arg,z,D=6):
    if D<=4:raise ValueError('Unsubtracted integration needs D>4')
    x,y,top,m,ab,A,B,Z,u,h,width=kin(arg,z)
    rho=arg[:,2]
    s=m*(1-rho)
    measure=normal(D)*(x*y*rho)**(D-3)*top*density(z,D)*density(arg[:,3],D)
    measure*=s**((D-4)/2)*m**((D-2)/2)
    measure*=x*y/2*2/s*(D-2)/(D-1)
    return np.stack([measure*kernel(arg,z,D),measure*2*kernel(arg,z,D,True)],axis=1)
def verify():
    a=np.random.default_rng(457).uniform(.22,.78,size=(6,4))
    a[:,3]=np.linspace(.56,.8,6)
    out={}
    for D in (4,4.3,6):
        z=.13
        x,w=roots_jacobi(72,(D-5)/2,(D-5)/2)
        direct=np.stack([sum(b*kernel(a,z,D,pg,y) for y,b in zip(x,w))/sum(w) for pg in [False,True]])
        exact=np.stack([kernel(a,z,D,pg) for pg in [False,True]])
        out[str(D)]=float(np.max(abs(exact/direct-1)))
    assert max(out.values())<1.e-10,out
    return out
def run(n=13,nrep=8):
    start=time.perf_counter()
    out={'D':6,'power':n,'reps':nrep,'seed':53501,'azimuth_quad_rel':verify(),'points':{}}
    ref=json.loads((ROOT/'results'/'abrr_primary_D6.json').read_text())['points']
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        sam=[]
        for j in range(nrep):
            v=qmc.Sobol(4,scramble=True,seed=53501+j).random_base2(n)
            r=np.concatenate([integrand(q,float(z),6) for q in np.array_split(v,2**(n-10))])
            assert np.all(np.isfinite(r))
            sam.append(r.mean(axis=0))
        mean=np.mean(sam,axis=0);se=np.std(sam,ddof=1,axis=0)/np.sqrt(nrep)
        old=np.array(ref[z]['mean'][:2]);err=np.array(ref[z]['se'][:2])
        comp=(mean-old)/np.hypot(err,se)
        print(z,mean,se,comp,time.perf_counter()-start,flush=True)
        out['points'][z]=dict(mean=mean.tolist(),se=se.tolist(),difference_in_pooled_se=comp.tolist(),seeds=np.array(sam).tolist())
        (ROOT/'results'/'abrr_recoil.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
