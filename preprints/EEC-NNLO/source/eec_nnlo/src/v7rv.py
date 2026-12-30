"""Finite conversion of the EERAD3 large-angle soft term to the actual DAK axes.

The four-dimensional integral here is only the difference of two matched soft
terms. It is NOT the complete real-virtual contribution. See derivations/v7rv.md.
"""
from pathlib import Path
import csv, json, sys
import numpy as np
from scipy.special import expit, roots_legendre
from scipy.interpolate import CubicSpline
from scipy.stats import qmc
from v5probe import z as ANG, project
ROOT=Path(__file__).resolve().parents[1]
OBS=['I0']+['window_%g'%z for z in ANG]+['density_%g'%z for z in ANG]

def regular(y,n=24):
    """D(h) = log(2/y) - regular(y), y=2 sqrt(h (1-h))."""
    x,w=roots_legendre(n)
    b=np.asarray(y)[...,None]
    c=np.cos((x+1)*np.pi/4)
    q=np.sqrt(1+b*c)
    return ((2*b+(1-b*b)*c/(q*q))/(q*(1+q)))@(w*np.pi/4)

def density(t,n=24):
    y=2*np.sqrt(t*(1-t))
    return np.log(2/y)-regular(y,n)

def smooth(u,n):
    """Integrate over H at fixed spectator p, using logit(H) quadrature."""
    p=expit(u[:,None]);q=expit(-u[:,None])
    l=np.arange(-80*n,80*n+1)/n
    H=expit(l);h=expit(-l)
    w=h*p;v=h*q
    tree=np.stack(((H*H+v*v+2*w)/(H*v),(w*w+v*v+2*H)/(w*v)))
    tw=tree*(H*h*h/n)
    j=2*w*H*v/((w+H)*(v+H)*h)
    out=np.zeros((len(u),2,10))
    out[:,:,0]=(tw*j).sum(axis=-1).T
    a=np.zeros((len(u)*len(l),9))
    for x,y in [(H,w*v),(w,H*v),(v,H*w)]:
        r=np.log(x/y).ravel()
        ok=abs(r)<18
        a[ok]+=((x+y).ravel()[ok,None]*.5)*project(r[ok])
    out[:,:,1:]=np.einsum('kij,ijm->ikm',tw,a.reshape(len(u),len(l),9))
    return out

def angular(u,z,mid):
    """Pointwise density for any z in (0,1). Split logit p at ±logit z."""
    p=expit(u[:,None]);q=expit(-u[:,None])
    z=np.asarray(z)
    x=np.log(z/(1-z))
    tau=p*q*z/(1-z)
    h=2/(1+np.sqrt(1+4*tau))
    H=tau*h*h
    D=(2*h*p+H*H+(h*q)**2)*H*h/(q*(1+H))
    A=(2*H+h*h*(p*p+q*q))*H*H/(p*q*(1+H))
    for sign in (1,-1):
        H=np.exp(np.minimum(sign*u[:,None]-x,0))
        h=1-H
        D+=np.where(sign*mid<x,(2*h*p+H*H+(h*q)**2)*h*(p/q if sign>0 else 1),0)
        A+=np.where(sign*mid<x,(2*H+h*h*(p*p+q*q))*H/(q if sign>0 else p),0)
    return np.stack((D,A),axis=1)/(2*z*z*(1-z))

def table(n=32,nh=8,limit=42,angles=ANG):
    """Left and right partial integrals divided by their interval lengths."""
    t=np.round(abs(np.log(angles/(1-angles))),13)
    cuts=np.unique(np.r_[-limit,-t,0,t,limit])
    panels=[np.linspace(a,b,1+max(4,int(np.ceil((b-a)*n)))) for a,b in zip(cuts[:-1],cuts[1:])]
    x=np.concatenate([p[:-1] for p in panels]+[panels[-1][-1:]])
    x=(x-x[::-1])*.5
    mw=np.concatenate([smooth(p,nh) for p in np.array_split(x,int(np.ceil(len(x)/64)))])
    def integrate(rev):
        k=0
        C=[]
        for block in panels:
            ix=slice(k,k+len(block))
            u=x[ix]
            a=(-u if rev else u)
            g=angular(a,angles,a[len(a)//2])
            rho=np.concatenate(((mw[::-1] if rev else mw)[ix],g),axis=-1)
            y=expit(u)*expit(-u)
            if k==0:
                # This tail contributes exponentially little at interior p.
                tail=(rho[0]-(rho[1]-rho[0])/(u[1]-u[0]))*expit(u[0])
            val=CubicSpline(u,rho*y[:,None,None]).antiderivative()(u)+tail
            C.append(val[:-1]);tail=val[-1];k+=len(u)-1
        return np.concatenate(C+[tail[None]])/expit(x)[:,None,None]
    left=integrate(False);right=integrate(True)
    # Reinterpolate each interval separately. Angular derivatives can jump at cuts.
    c=[]; k=0
    for block in panels:
        ix=slice(k,k+len(block))
        c.append(CubicSpline(x[ix],np.stack((left[ix],right[::-1][ix]),axis=1)).c)
        k+=len(block)-1
    return x,np.concatenate(c,axis=1),left[-1],right[-1]

def accumulate(grid,x,params,acc):
    l,d,a,b,y=params
    if not np.isfinite(l+d+a+b+y).all():raise ArithmeticError('nonfinite event')
    x[0]=min(x[0],float(l.min()));x[1]=max(x[1],float(l.max()))
    if l.min()<grid[0] or l.max()>grid[-1]:raise ValueError('increase logit limit')
    j=np.searchsorted(grid,l,side='right')-1
    j=np.minimum(len(grid)-2,j)
    h=l-grid[j]
    for i,A in enumerate((b,y)):
        for k,B in enumerate((d,a)):
            w=A*B
            for p in (3,2,1,0):
                acc[p,:,i,k]+=np.bincount(j,w,minlength=len(grid)-1)
                w=w*h

def weights(x,dreg):
    """One sample, summing h and 1-h, and the two halves of the new azimuth."""
    V,P,Q,R=x.T
    t=.5*V**4
    k=P*P
    y=np.sin(.5*np.pi*Q)**2
    b=np.cos(.5*np.pi*Q)**2
    u=(1-k)*y;v=(1-k)*b
    r=np.sqrt(1+4*y*b*u*v/k)
    m2=b*v+k*(1+r-2*b*v)/(2*(u+k))
    n1=y*u+k*(1+r-2*y*u)/(2*(v+k))
    m1=b*b*u*v/m2;n2=y*y*u*v/n1
    D=2*k/u/v+(k*v+v*v)/u+u*k/v+2.5+v/2
    A=2*k/u/v+u/v+v/u
    c=np.cos(.25*np.pi*R)**2;s=np.sin(.25*np.pi*R)**2
    t2=2*np.sqrt(t*(1-t))
    # Raw wtsoft is E(m,n)-E(I,K)-E(m,L)-E(n,L)+E(I,L)+E(K,L).
    B=2*np.sqrt(u*v/t/(1-t))*(np.log(2/t2)-dreg(t2))*(2*V**3)*2*P*(1-k)*np.pi*np.sqrt(y*b)
    for T,Z in [(t,1-t),(1-t,t)]:
        m,n=np.sqrt(m1*Z),np.sqrt(m2*T)
        a,d=np.sqrt(n1*Z),np.sqrt(n2*T)
        M1=(m-n)**2; M2=(m+n)**2
        N1=(a-d)**2; N2=(a+d)**2
        L=M1+N1;H=M2+N2
        for cp,sp in [(c,s),(s,c)]:
            C=(H*cp-L*sp)/(H*cp+L*sp)
            U=cp/L;W=sp/H
            l=np.log((U*M1+W*M2)/(U*N1+W*N2))
            f=.5*B*C/np.sqrt(L*H)
            yield l,f*D,f*A,b,y

def run(power=19,start=7350,count=24,n=48,nh=10,limit=64,*,angles=ANG,verbose=True):
    angles=np.atleast_1d(np.asarray(angles,dtype=float))
    if angles.ndim!=1 or not np.all((0<angles)&(angles<1)):raise ValueError('open interval only')
    if count<2:raise ValueError('at least two randomized replicates are needed')
    if np.max(abs(np.log(angles/(1-angles))))>limit-12:raise ValueError('increase logit limit')
    g,c,L,R=table(n,nh,limit,angles)
    if verbose:print('tree',L[:,0],np.max(abs(L-R)),flush=True)
    v=np.linspace(0,1,1025)
    dreg=CubicSpline(v,regular(v))
    vals=[]
    for seed in range(start,start+count):
        gen=qmc.Sobol(4,bits=52,seed=seed)
        acc=np.zeros(c.shape[:-1])
        ext=[0.,0.]
        for _ in range(2**max(0,power-16)):
            for params in weights(gen.random(2**min(16,power)),dreg):
                accumulate(g,ext,params,acc)
        d,a=np.einsum('ijkl,ijklm->lm',acc,c)/(2**power)
        vals.append(dict(seed=seed,d=d.tolist(),a=a.tolist(),min_max_logit=ext))
        if verbose:print(seed,round(d[0],5),round(a[0],5),round((2*d[0]-a[0])/8,6),np.round(ext,2),flush=True)
    return dict(power=power,n=n,nh=nh,limit=limit,
                columns=OBS[:10]+['density_'+str(float(z)) for z in angles],tree=L.tolist(),
                max_tree_lr=float(np.max(abs(L-R))),replicas=vals)

def summarize(records):
    d,a=np.array([[r['d'],r['a']] for r in records['replicas']]).transpose((1,0,2))
    A=(2*d-a)/8;B=-a/4
    rows=[dict(obs=name) for name in records['columns']]
    for tag,v in [('d',d),('a',a),('delta_A4',A),('delta_B4',B),('delta_C_3_5',24*A+8*B/3)]:
        for row,m,e in zip(rows,v.mean(0),v.std(0,ddof=1)/np.sqrt(len(v))):
            row[tag]=m;row[tag+'_se']=e
    return rows
def point(z,Nc=3,**kwargs):
    """Only the finite soft conversion for 0<z<1. Includes joint color covariance."""
    if Nc<2 or int(Nc)!=Nc:raise ValueError('integer Nc >= 2')
    data=run(angles=[z],verbose=False,**kwargs)
    d,a=np.array([[r['d'][-1],r['a'][-1]] for r in data['replicas']]).T
    A=(2*d-a)/8; B=-a/4; C=(Nc-1/Nc)*(Nc*Nc*A+B)
    result=dict(z=float(z),Nc=int(Nc),part='DAK finite soft conversion only')
    for name,v in [('delta_A4',A),('delta_B4',B),('delta_C',C)]:
        result[name]=float(v.mean())
        result[name+'_se']=float(v.std(ddof=1)/np.sqrt(len(v)))
    return result

def save(d,name):
    base=ROOT/'results'/name
    base.with_suffix('.json').write_text(json.dumps(d,indent=1)+'\n')
    r=summarize(d)
    with base.with_suffix('.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]))
        w.writeheader();w.writerows(r)
    for row in r:print(row['obs'],row['delta_C_3_5'],row['delta_C_3_5_se'])
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--point':
        print(json.dumps(point(float(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 3),indent=1))
    elif len(sys.argv)>1:
        name=sys.argv[1]; assert name.startswith('v7rv') and '/' not in name
        save(run(*map(int,sys.argv[2:])),name)
    else:save(run(),'v7rv')
