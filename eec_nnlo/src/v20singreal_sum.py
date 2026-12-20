"""Finite projections of the elementary R_P function in a two-focus K chart."""
from v20singreal import *
def chart(z,x):
    t,L,w,a,b=x.T
    P=t*t
    Z=z*P/(1-z+z*P);R=np.sqrt(Z);T=np.sqrt(1-Z)
    y=np.cos(a*np.pi);s=np.sin(a*np.pi)
    c=np.cos(b*np.pi);j=np.sin(b*np.pi)
    h=np.hypot(s,R*y)
    d=-y*(h-T*s*c);e=T*y*y+h*s*c
    Kx=-d*T+e*R;Kz=d*R+e*T;Ky=s*j
    jac=4*t*L*np.pi*s/2*(1-T*s*c/h)
    return np.column_stack((P,L,w,Kx,Ky,Kz)),jac
def leg(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return np.column_stack(((1+x)/2,w/2))
def circle(n):
    return np.column_stack(((np.arange(n)+.5)/n,np.full(n,1/n)))
def tensor_blocks(counts,chunk=1024):
    """Generate the tensor indices in bounded memory."""
    from math import prod
    tables=[(leg if j<4 else circle)(n)for j,n in enumerate(counts)]
    n=prod(counts)
    for start in range(0,n,chunk):
        ix=np.unravel_index(np.arange(start,min(start+chunk,n)),counts)
        yield np.column_stack([v[i,0]for v,i in zip(tables,ix)]),np.prod([v[i,1]for v,i in zip(tables,ix)],axis=0)
def paired(z,x,power=1):
    p,h=chart(z,x)
    P,L,w,Kx,Ky,Kz=p.T
    Z=z*P/(1-z+z*P)
    a=Kz;b=Kz*(1-2*Z)+2*np.sqrt(Z*(1-Z))*Kx
    A=((1+a)*(1+b))**power
    B=((1-a)*(1-b))**power
    wt=A/(A+B)
    v=np.vstack([p,p]);v[len(x):,3:]*=-1
    return v,np.tile(h*wt,2)
def finite(z,counts,*,save=None,cap=None,repair=2e-7,verify=True,edge=False):
    counts=tuple(counts)
    if len(counts)!=5 or min(counts)<2:raise ValueError('five orders >= 2 required')
    cap=16*np.sqrt(min(counts)/(1-z if edge else 1.)) if cap is None else cap
    tic=time.time()
    y=np.zeros(3);loss=np.zeros(3)
    peak=0.;rescued=0;nclip=0;nodes=0
    for x,w in tensor_blocks(counts):
        if edge:
            r=np.sqrt((1-z)/z);d=np.arcsinh(1/r)
            a=x[:,0]*d;b=x[:,2]*np.pi
            x[:,0]=r*np.sinh(a);x[:,2]=.5*(1-np.cos(b))
            weight=r*d*np.cosh(a)*(.5*np.pi*np.sin(b))
        p,h=paired(z,x);size=len(p)//2;nodes+=len(p)
        if edge:h*=np.tile(weight,2)
        b=project(z,p,tol=0,verify=verify)
        bad=(h*b[:,3:6].sum(axis=1)>repair)|(~np.isfinite(b).all(axis=1))
        if bad.any():
            rescued+=int(bad.sum())
            b[bad]=project(z,p[bad],prec=2,tol=0)
        if not np.isfinite(b).all()or np.max(h*b[:,3:6].sum(axis=1))>repair:
            raise ArithmeticError('unresolved chart near an exceptional sphere')
        q=b[:,:6]*h[:,None];q=q[:size]+q[size:]
        v=q[:,:3];loss+=w@q[:,3:6]
        peak=max(peak,float(np.abs(v).max()));nclip+=int((abs(v)>cap).sum())
        y+=w@np.clip(v,-cap,cap)
    row=dict(z=z,orders=counts,projected=nodes,same=float(y[0]),cross=float(y[1]),qg=float(y[2]),total=float(sum(y)),
             cap=float(cap),clipped=nclip,peak=peak,weighted_residual=loss.tolist(),
             quad_rescue=rescued,seconds=time.time()-tic)
    if edge:row['edge']='sinh(t) and cosine(w)'
    if save is not None:
        path=ROOT/'results'/save
        rows=json.loads(path.read_text(encoding='utf8'))if path.exists()else []
        rows.append(row)
        path.write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
    return row

def evaluate(z,level=2,*,edge=None):
    """Deterministic finite projection. Levels 1,2,3 use base orders 4,6,8."""
    from v20sing_total import angle
    z=float(angle(z))
    if not isinstance(level,int) or level<1:raise ValueError
    n=(4 if level%2 else 6)*2**((level-1)//2)
    return finite(z,(n,n,n,2*n,3*n//2),edge=z>=.95 if edge is None else edge)
def complete(z,level=2,*,nonreal_level=3,use_archive=True,edge=None):
    """S(z) from the deterministic nonreal cuts and the elementary RR tensor."""
    from v20sing_total import nonreal,assemble
    ref=nonreal(z,level=nonreal_level,use_archive=use_archive)
    rr=evaluate(z,level=level,edge=edge)
    result=assemble(ref,rr)
    result['sources']['RR']='v20singreal_sum.evaluate'
    result['RR_projection']=rr
    return result
if __name__=='__main__':
    import argparse
    args=argparse.ArgumentParser()
    args.add_argument('z',type=float)
    args.add_argument('--level',type=int,default=2)
    q=args.parse_args();guard()
    print(json.dumps(evaluate(q.z,q.level),indent=1))
