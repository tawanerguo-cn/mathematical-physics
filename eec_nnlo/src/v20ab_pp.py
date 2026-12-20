"""Closed recoil sphere + analytic soft term of the fixed-u PP and PG cuts."""
from v20ab_sphere import Sphere,traces
from v20ab_kernel import poly,mul
from functools import lru_cache
def borntrace(a,b,u,S):
    return 8*(a+b)**2*(a*b-u)/(a*b)**2 + 16*(((1+u)*S+u)/(a*b)-1)
def fixed(x,y,z,r,pg,sqrt,log):
    w=z*x*y
    A=x-w;B=y-w
    m=(1-x)-y*(1-z*x)
    u=m*(1-r)
    Z=z*m/((1-z*x)*(1-z*y))
    # t=z_ac*, v=z_bc* are the polar variables in the M rest frame.
    p=r*A;q=r*B
    lines={
        2:((0,(w,0,0),False) if pg else (1,(0,p,0),True)),
        3:(1,(u+A,-p,0),False),
        4:((3,(1-r*m,-p,-q),False) if pg else (0,(1-y,0,0),False)),
        5:(2,(0,0,q),True),
        6:((0,(m,0,0),False) if pg else (2,(u+B,0,-q),False)),
        7:(0,(1-x,0,0),False)
    }
    sphere=Sphere(lines,(.5,.5),(.25,(1-2*Z)/4,.25),sqrt,log)
    t=poly(0,p/2);v=poly(0,0,q/2);W=poly(w/2)
    k=poly(A/2,-p/2);l=poly(B/2,0,-q/2);c=poly(r*m/2)
    dots=([t,W,v,k,c,l] if pg else [W,t,v,k,l,c])+[poly(u)]
    @lru_cache(None)
    def mon(s):
        return mul(mon(s[:-1]),dots[s[-1]]) if s else {(0,0):1}
    ans=0
    for d,row in traces().items():
        for ms,j,h in row:
            if j:continue
            ans+=h*sum(a*sphere.get(d,i,k1) for (i,k1),a in mon(ms).items())
    def col(X,Y,T):
        e=r*m/(1-z*X)
        f=(e if pg else Y)/(e+Y)
        one=(Y if pg else e)/(e+Y)
        G=borntrace(1-X,1-Y-e,u,z*X*(Y+e))
        return 2*(1+f*f)*G/(one*T)
    res=col(x,y,q)
    if not pg:res+=col(y,x,p)
    scale=w*q if pg else p*q*Z
    return r*r*ans,r*r*res,r*r*(ans+res*log(scale))
def all_pairs(x,y,z,r,sqrt,log):
    return (*fixed(x,y,z,r,False,sqrt,log),*fixed(x,y,z,r,True,sqrt,log))

def integrate(z,u,n,batch,logs=False):
    """Return u times density to permit the u-logarithmic zero-mass subtraction."""
    from v20ab_grid import gauss
    import numpy as np
    from scipy.special import spence
    a,w=gauss(n)
    # No finite cuts. Smooth the logarithms at both endpoint faces.
    t=a*a*(3-2*a)
    weight=w*6*a*(1-a)
    if logs:
        H=-np.log(u)
        P=H*t
        x=-np.expm1(-P)
        jac=H*weight*np.exp(-P)
    else:
        x=(1-u)*t
        jac=weight*(1-u)
    h=1-z*x
    y0=(1-x-u)/h
    W0=z*x*y0
    R=1-u/(1-x)
    Z0=z*u/((1-z*x)*(1-z*y0))
    B0=(x*y0)**2*borntrace(1-x,1-y0,u,W0)/(24*h)
    L=np.log((x-W0)*(y0-W0)*Z0**2)
    LS=np.log(W0)
    Lr=np.log(R)
    zeta2=np.pi**2/6
    soft=2*B0*(.5*(L+2*Lr)**2+spence(Z0)-zeta2)
    ant=B0*(6-2*zeta2-6*LS+4*LS**2)
    if logs:
        hlog=(H-P)[:,None]
        rr=-np.expm1(-hlog*t)
        wr=hlog*np.exp(-hlog*t)/rr*weight
    else:
        rr=R[:,None]*t
        wr=weight/t
    m=u/(1-rr)
    if logs:
        y=np.exp(-P)[:,None]*(-np.expm1(-hlog*(1-t)))/h[:,None]
    else:y=((1-x)[:,None]-m)/h[:,None]
    xx=np.broadcast_to(x[:,None],rr.shape)
    vals=batch(np.stack([xx,y,0*rr+z,rr],axis=-1).reshape(-1,4)).reshape(n,n,-1)
    D=(xx*y)**2*m/((1-rr)*h[:,None])/48
    delta=vals[:,:,2]*D-4*B0[:,None]*(L[:,None]+2*np.log(rr))
    pp=jac@((delta*wr).sum(axis=1)+soft-ant)
    pg=2*jac@((vals[:,:,5]*D*wr).sum(axis=1))
    # Simple pole after including the soft term and the g antenna.
    single=jac@(((vals[:,:,1]*D-4*B0[:,None]+2*vals[:,:,4]*D)*wr).sum(axis=1)
                +2*B0*(L+2*Lr)-B0*(-3+4*LS))
    return np.array([pp,pg,pp+pg,single])
def run(ns,quad=True,zs=None):
    import numpy as np
    import json,time
    from v20ab_build import ROOT,bind
    tab=json.loads((ROOT/'results/primary_fixed.json').read_text(encoding='utf-8'))
    u=tab['u']
    data=dict(u=u,columns=['PP','PG','sum','pole'],rows=[])
    batch=bind(quad,True)
    for p in tab['raw_PP_SS']:
        z=p['z']
        if zs is not None and z not in zs:continue
        qmc=p['cylinder']['mean'][0]
        se=p['cylinder']['se'][0]
        row=dict(z=z,old=qmc,old_se=se,grid=[])
        for n in ns:
            x=integrate(z,u,n,batch)/u
            pull=(x[2]-qmc)/se
            print(z,n,x,'old',qmc,'pull',pull,flush=True)
            row['grid'].append(dict(n=n,density=x.tolist(),pull=pull))
        data['rows'].append(row)
    (ROOT/'results'/('v20ab_pp_'+('quad' if quad else 'long')+'.json')).write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':
    import sys
    run([int(s) for s in sys.argv[1:] if s.isdigit()],'--long' not in sys.argv,[.5] if '--test' in sys.argv else None)
