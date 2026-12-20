"""Exact azimuthal integrations of the subtracted primary SS real kernel.
For the analytic formula see derivations/primary_ss.md. No fitted coefficients.
"""
import numpy as np
from primary_ss import phase,five
from primary_sub import _coeff,antenna,born,p2,TAU
from abrr_tree import dot
from abrr_virt import remainder
from functools import lru_cache

@lru_cache(None)
def cosine(d):
    j=np.arange(d)
    a=(j+.5)*np.pi/d
    C=np.cos(a[:,None]*j)
    C[:,1:]*=2
    return np.cos(a),C/d

def real(v,z,d=10):
    # v = (K/Kmax,h,c0,rho,beta) mapped x<y
    q,h,c,rho,beta=v.T
    p4,j,par=phase(np.stack([q,h,c,beta*0+.125],axis=1),z)
    S,k,E,ct,st,u=par
    x=rho*beta*.5
    y=rho-x
    r=y/(1-x);l=1-r
    a,b,p,t=p4.transpose(1,0,2)
    K=p+t
    AK,BK=dot(a,K),dot(b,K)
    # at cos(phi)=0: p1.K, p2.K, g.K. In P rest frame the transverse displacement
    # gives delta=(k * sin theta)*sqrt(x*l*r)*cos(phi).
    A=l*AK+x*r*BK
    B=(1-x)*BK
    G=r*AK+x*l*BK
    width=k*st*np.sqrt(x*l*r)
    left,right=2*A+u,S*y+2*(B+G)+u
    base=2*width
    c0,mat=cosine(d)
    m=c0[:,None]
    A=A+width*m
    G=G-width*m
    B=B+0*m
    X,Y=S*x+0*m,S*y+0*m
    U=u+0*m
    raw=np.array([.5*S*(1-rho)+0*m,.5*X,.5*Y,A,B,G,U,1+0*U])
    prop=np.array([1+0*A,1+0*A,X,2*A+u,X+2*(A+G)+u,Y,2*B+u,Y+2*(B+G)+u])
    den,mon,M=_coeff(4)
    prod=np.prod(prop[den],axis=1)
    num=raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]]
    val=(M@num.reshape(len(mon),-1)).reshape(len(den),8,d,-1)
    H=(val/prod[:,None,:,:]).sum(axis=0)
    # n is a unit spacelike daughter direction in the K rest frame
    ell2=(h*E/k)**2
    mom=[A,B,G]
    dots={(0,1):raw[0],(0,2):raw[1],(1,2):raw[2]}
    en=[(.5*S*(1-rho)+X/2+A),(.5*S*(1-rho)+Y/2+B),(.5*(X+Y)+G)]
    # e is a spacelike unit 4-vector in K rest along the boost
    e=[(E*mom[i]-u*en[i])/(k*np.sqrt(u)) for i in range(3)]
    def tm(i,l):
        return .5*((1-ell2)*(mom[i]*mom[l]/u-dots.get((i,l),0))+(3*ell2-1)*e[i]*e[l])
    matrix=2/u*(H[0]-H[1]-sum(H[2+t]*tm(i,l) for t,(i,l) in enumerate(TAU)))
    # Two exact transverse orientations after daughter symmetrization
    vv=np.stack([q,h,c,q*0+.375],axis=1)
    other=phase(vv,z)[0]
    avgB=.5*(born(p4)+born(other))
    weight=j*rho/32*(S*matrix-2*antenna(x,y)*avgB)
    # numerator of the common denominator with two double poles
    pol=weight*(prop[3]*prop[7])**2
    # normalized moments of cos(m phi) divided by the common denominator
    def cmom(a,b):
        t=np.sqrt((a-b)*(a+b))
        mm=np.arange(d)[:,None]
        r=(-b/(a+t))**mm/t
        return 2*r/(left+right)**3+(a/t+mm)*r/(t*(left+right)**2)
    coef=mat.T@pol
    return np.sum(coef*(cmom(left,base)+cmom(right,-base)),axis=0)

def virtual(v,z):
    # parity even interference: degree <=2, nonconstant modes 1 and 2
    vv=np.repeat(v,3,axis=0)
    b=np.tile(np.arange(3)/3,len(v))
    p,j,_=phase(np.column_stack([vv,b]),z)
    return (j*remainder(p)/16).reshape(-1,3).mean(axis=1)

def run():
    from scipy.stats import qmc
    from nlo_ss import components
    from abrr_tree import ROOT
    import time,json
    old=json.loads((ROOT/'results/primary_ss.json').read_text())['entries']
    output={'columns':['RR-S','RV H','total incl 3Bss/2'],'replicates':10,'pow_R':13,'pow_H':11,'raw':[]}
    start=time.time()
    for i,row in enumerate(old):
        z=row['z']
        samples=[]
        for rep in range(output['replicates']):
            seed=231495+100*i+2*rep
            pts=qmc.Sobol(5,seed=seed).random_base2(output['pow_R'])
            r=np.concatenate([real(v,z) for v in np.array_split(pts,len(pts)//320)]).mean()
            pts=qmc.Sobol(3,seed=seed+1).random_base2(output['pow_H'])
            h=np.concatenate([virtual(v,z) for v in np.array_split(pts,6)]).mean()
            samples.append([r,h,r+h+1.5*float(components(z)[0])])
        mean=np.mean(samples,axis=0)
        se=np.std(samples,axis=0,ddof=1)/np.sqrt(len(samples))
        check=(mean[-1]-row['mean'][-1])/np.hypot(se[-1],row['se'][-1])
        assert np.isfinite(check)
        output['raw'].append(dict(z=z,samples=samples,mean=mean.tolist(),se=se.tolist(),pull=check))
        print(z,mean,se,check,time.time()-start,flush=True)
        (ROOT/'results/primary_ss_reduce.json').write_text(json.dumps(output,indent=2)+'\n')
if __name__=='__main__':run()
