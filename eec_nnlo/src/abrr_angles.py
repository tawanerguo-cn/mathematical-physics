"""Primary photon-like gluon radiation RR. Exact D-dimensional daughter projection."""
from abrr_wick import tensor,TAU
from abrr_tree import ROOT,dot
from scipy.special import beta as B, gamma as gam
from scipy.stats import qmc
import numpy as np
import json,time
EPS=np.euler_gamma
def normal(D):
    eps=(4-D)/2
    return (np.exp(EPS*eps)*gam(1-eps)/gam(2-2*eps))**3/(32*(1-eps))
def density(x,D):
    a=(D-2)/2
    return (x*(1-x))**(a-1)/B(a,a)
def cos_density(x,D):
    return np.maximum(0.,1-x*x)**((D-4)/2)/B(.5,(D-2)/2)
def polar(p,D):
    K=p[:,3]
    s=dot(K,K)
    E=K[:,0]
    U=K[:,1:]/E[:,None]
    a=dot(p[:,:3],K[:,None,:])
    rest=p[:,:3,1:]-K[:,None,1:]*((p[:,:3,0]+a/np.sqrt(s[:,None]))/(E+np.sqrt(s))[:,None])[:,:,None]
    H=tensor(p,D)
    mat=np.zeros((len(p),3,3))
    for j,(u,v) in enumerate(TAU):
        mat[:,u,v]=mat[:,v,u]=H[:,j+2]*(1 if u==v else .5)
    M=rest.transpose(0,2,1)@mat@rest
    return (s,E,U,a,rest,H[:,0],H[:,1],M)
def project(p,z,D=4):
    """Return P² averaged over secondary angles, SS, (1S,2S,5S) including both daughters."""
    s,E,U,a,rest,g,c,M=polar(p,D)
    delta=s/E**2
    b2=(U**2).sum(axis=1)
    tr=np.trace(M,axis1=1,axis2=2)
    d=D-2
    inc=2/s*g*d/(D-1)
    ss=np.zeros_like(s)
    ok=delta<z
    h=U[ok]/np.sqrt(b2[ok,None])
    r2=(1-delta[ok]/z)/b2[ok]
    r=np.sqrt(r2)
    mm=np.einsum('ij,ijk,ik->i',h,M[ok],h)
    w=s[ok]/(2*z)*cos_density(r,D)*delta[ok]/(b2[ok]*r*z*z)
    ss[ok]=2/s[ok]*w*(g[ok]-c[ok]-r2*mm-(1-r2)*(tr[ok]-mm)/d)
    mix=[]
    for j in range(3):
        x=2*p[:,j,0]
        h=a[:,j]/(x*E)
        vec=rest[:,j]*np.sqrt(s)[:,None]/(x*E)[:,None]+z*U
        R=np.sqrt((h-z)**2+delta*z*(1-z))
        axis=vec/R[:,None]
        r=(h-z)/R
        t2=delta*z*(1-z)/R**2
        b=np.einsum('ij,ij->i',axis,U)
        V=U-b[:,None]*axis
        V2=np.sum(V*V,axis=1)
        l=1+b*r
        W=l*l+t2*V2/d
        vv=np.einsum('ij,ijk,ik->i',V,M,V)
        hh=np.einsum('ij,ijk,ik->i',axis,M,axis)
        vh=np.einsum('ij,ijk,ik->i',V,M,axis)
        avg=r*r*hh*W+4*r*t2*l*vh/d+t2*l*l*(tr-hh)/d+t2*t2*(V2*(tr-hh)+2*vv)/(d*(d+2))
        measure=x*E*t2**((D-4)/2)/(B(.5,(D-2)/2)*R)
        mix.append((2/s)*measure*((g-c)*W-avg))
    return inc,ss,np.stack(mix,axis=1)
def outer(samples,D=4,fixed=None,ss=None):
    """Unit cube, in ordered legs (a,b,c) followed by K. If fixed, hold z_ab fixed."""
    t,r,u,v,phi,lam=samples.T
    if fixed is not None:u=np.full_like(t,fixed)
    c=np.cos(np.pi*phi)
    ytop=(1-t)/(1-t*u)
    y=r*ytop
    w=u+v-2*u*v-2*np.sqrt(u*(1-u)*v*(1-v))*c
    mass=(1-t)*(1-r)
    top=mass/(1-t*v-y*w)
    jac=np.ones_like(top)
    if ss is not None:
        z,side=ss
        ef=(2-t-y-top)/2
        H=top/2
        disc=mass*(mass-4*z*ef*H)
        tmp=mass-2*z*ef*H+np.sqrt(np.maximum(0.,disc))
        lower=np.ones_like(top)
        good=disc>0
        lower[good]=np.minimum(1.,2*z*ef[good]**2/tmp[good])
        if side==0:
            x=lower*(2*lam-lam**2)
            jac=2*lower*(1-lam)
        else:
            upper=tmp/(2*z*H**2)
            good&=(upper<1)
            x=np.where(good,upper+(1-upper)*lam**2,lam)
            jac=np.where(good,2*(1-upper)*lam,0.)
        lam=1-x
    ell=top*lam
    p1=np.stack([t,0*t,0*t,t],axis=1)/2
    p2=np.stack([y,2*y*np.sqrt(u*(1-u)),0*y,y*(1-2*u)],axis=1)/2
    p5=np.stack([ell,2*ell*np.sqrt(v*(1-v))*c,2*ell*np.sqrt(v*(1-v))*np.sin(np.pi*phi),ell*(1-2*v)],axis=1)/2
    K=np.array([1.,0.,0.,0.])-p1-p2-p5
    p=np.stack([p1,p2,p5,K],axis=1)
    jac*=ytop*top*(t*y*ell)**(D-3)*(mass*(1-lam))**((D-4)/2)
    jac*=density(u,D)*density(v,D)*np.pi*np.sin(np.pi*phi)**(D-4)/B(.5,(D-3)/2)
    return p,jac
def applycut(p,jac,cut):
    k=p[:,2]
    K=p[:,3]
    ok=jac>0
    if cut:
        for m in (dot(K,K),2*dot(p[:,0],k),2*dot(p[:,1],k)):ok&=m>cut
    return ok
def integrand(samples,z,D=6,cut=0):
    if D<=4 and not cut:raise ValueError('unsubtracted D=4 requires a positive technical cut')
    result=np.zeros((len(samples),5))
    # PP and PG measured external pairs. Remap so 1,2,g are in correct slots.
    for k,order in enumerate(([0,1,2,3],[0,2,1,3])):
        p,j=outer(samples,D,fixed=z)
        weight=2*p[:,0,0]*p[:,1,0]*(1 if k==0 else 2)
        p=p[:,order]
        ok=applycut(p,j,cut)
        s=dot(p[ok,3],p[ok,3])
        value=tensor(p[ok],D)[:,0]*(D-2)/(D-1)*2/s
        result[ok,k]=j[ok]*weight[ok]*value
    # SS with the square-root edge removed by separately mapped intervals.
    for side in [0,1]:
        p,j=outer(samples,D,ss=(z,side))
        ok=applycut(p,j,cut)
        if np.any(ok):result[ok,2]+=j[ok]*project(p[ok],z,D)[1]
    p,j=outer(samples,D)
    ok=applycut(p,j,cut)
    mix=project(p[ok],z,D)[2]
    result[ok,3]=j[ok]*(mix[:,0]+mix[:,1])
    result[ok,4]=j[ok]*mix[:,2]
    return result*normal(D)
def run(D=6,cut=0,n=12,nrep=8,seed=8338):
    start=time.perf_counter()
    out=dict(D=D,eps=(4-D)/2,cut_on_s34_s15_s25=cut,columns=['PP','PG','SS','PS','GS','sum'],
             seed=seed,power=n,replicates=nrep,scope='primary gluon emission RR only, CF² TF nf removed; no RV, VV or subtraction',points={})
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        rows=[]
        for j in range(nrep):
            samples=qmc.Sobol(6,scramble=True,seed=seed+j).random_base2(n)
            vals=np.concatenate([integrand(u,float(z),D,cut) for u in np.array_split(samples,max(1,2**(n-10)))])
            assert np.all(np.isfinite(vals))
            rows.append([np.r_[v,v.sum()] for v in [vals[:2**k].mean(axis=0) for k in [n-2,n]]])
        a=np.asarray(rows)
        mean=a.mean(axis=0)
        se=a.std(axis=0,ddof=1)/np.sqrt(nrep)
        out['points'][z]=dict(mean=mean[-1].tolist(),se=se[-1].tolist(),quarter=mean[0].tolist(),raw=a[:,-1,:].tolist())
        print(z,mean[-1],se[-1][-1],time.perf_counter()-start,flush=True)
        (ROOT/'results'/f'abrr_primary_D{D}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    import sys
    d=int(sys.argv[1]) if len(sys.argv)>1 else 6
    run(d,0 if d>4 else .01)
