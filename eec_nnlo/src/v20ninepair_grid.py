"""Endpoint-aware H4 grid. Remove the finite surface terms before changing coordinates."""
from v20ninepair_base import *
if __name__=='__main__':single()
import numpy as np
from v20virt_grid import angular_data,idx
from v20virt_fgrid import grids
from v20virt_full import full_box
from v20virt_pedge import edgesum
from v20virt_pscan import risk,kernel

def box(z,part,x,y,r,az):
    def g(s):return angular_data(z,part,x,y,r,az,s)
    S,W=g('hard')
    L=np.log(x);M=np.log(y)
    ct=np.zeros_like(S)
    px=part<5;py=part<2 or part>=4
    if px:ct-=g('soft')[1](L)
    if py:ct-=g('col')[1](M)
    if px and py:ct+=g('corner')[1](L,M)
    return S,W,ct

def warp(u,q):
    a=np.arctanh(q)
    v=np.tanh(a*u)
    return v/q,a*(1-v*v)/q

def grid(z,part,n,m,ex,mode=1):
    if mode==0:return grids(z,part,n,m,ex)
    (x,y,r,az),w=grids(z,part,n,m,ex)
    J=w*x*y
    t0=np.sqrt(z)/(1+np.sqrt(1-z));eta=(1+t0)/2
    xi=eta/t0
    disk=min(.78,(xi-1)*.85)
    if part!=5:
        x,j=warp(x,t0)
        J*=j
    if part in (2,3):
        c=np.cos(az)
        lim=np.sqrt(xi*xi-1+c*c)-c
        high=np.where(c < -1/np.sqrt(1+xi**2),np.minimum(lim,-1/np.minimum(-.01,c)),lim)
        span=np.log(high/disk)
        e=span*y
        y=np.expm1(e)/np.expm1(span)
        J*=span*np.exp(e)/np.expm1(span)
    if part>=4:
        Q=eta if part==4 else eta+(1-eta)*x
        y,j=warp(y,t0/Q)
        J*=j
        if mode!=2:
            b=(t0*y/Q)**2
            delta=1-np.sqrt((1-b)/(1+b))
            J*=1-delta*np.cos(2*az)
            az=az-.5*delta*np.sin(2*az)
    if mode==4:
        J*=np.pi/2*np.sin(np.pi*r)
        r=np.sin(np.pi*r/2)**2
    elif mode!=3:
        eps=2*np.sqrt((1-z)/z)
        a=np.arcsinh(1/eps)
        J*=eps*a*np.cosh(a*(1-r))
        r=1-eps*np.sinh(a*(1-r))
    if not (np.min(J)>0 and np.min(r)>0):raise ArithmeticError('grid')
    return (x,y,r,az),J/(x*y)

def audit(z,n=5,m=4,ex=(1.12,1.03,1.5)):
    err=[];normal=[]
    e=edgesum(z,n,m,ex)
    for part in range(6):
        a,w=grid(z,part,n,m,ex,0)
        u=full_box(z,part,*a)[-1]
        v=box(z,part,*a)[-1]
        shift=((u-v)*w[...,None]).sum(axis=(0,1,2,3))
        err.append(abs(shift-e[part])/(1+abs(e[part])))
        (x,y,r,f),wt=grid(z,part,13,8,ex,1)
        normal.append(abs(np.sum(wt*x*y)-1))
    print('z',z,'raw CT identity',np.max(err),'grid constant change',np.max(normal),flush=True)
    if np.max(err)>1.e-6 or np.max(normal)>.005:raise ArithmeticError('bad map')
    return dict(bulk_identity_scaled=float(np.max(err)),constant_change=float(np.max(normal)))

# Precision tiers and audit based on v20virt_pscan.guarded. Peak scale accounts for z(1-z).
def guarded(z,part,n,m,ex,mode=1,quadlim=2.e-10,mixedlim=2.e-5):
    ext=kernel()
    mixed=kernel(mixed=True)
    quad=kernel(quad=True)
    arrays,wt=grid(z,part,n,m,ex,mode)
    S,W,ct=box(z,part,*arrays)
    L=risk(S)
    i,j,k,b=np.indices(L.shape)
    severe=(L<quadlim)
    if part in (0,1,4):
        severe|=((i==0)&(j==0))
    medium=(L<mixedlim)&(~severe)
    other=~(severe|medium)
    r=np.empty_like(S)
    for f,ix in [(ext,other),(mixed,medium),(quad,severe)]:
        if np.any(ix):r[ix]=f(S[ix])
    h=wt[...,None]*(r*W[...,None]+ct)
    bad=~np.all(np.isfinite(h),axis=-1)
    top=np.max(abs(np.sum(h,axis=-2)),axis=-1)
    group=(top>12000./(4*z*(1-z)*n**3))
    recheck=(bad|group[...,None])&(~severe)
    if np.any(recheck):
        r[recheck]=quad(S[recheck])
        h=wt[...,None]*(r*W[...,None]+ct)
    assert np.isfinite(h).all(),(part,n)
    # At least two sets of independent calculations, biased towards the
    # remaining smallest invariants of both lower-precision classes.
    audit=[]
    rng=np.random.default_rng(24817+part)
    for label,ix in [('extended',other),('mixed',medium)]:
        ids=np.flatnonzero(ix&~recheck)
        if not len(ids):continue
        e=np.max(abs(h),axis=-1).ravel()[ids]
        ids=np.unique(np.r_[ids[np.argsort(L.ravel()[ids])[:18]],ids[np.argsort(-e)[:12]],rng.choice(ids,12)])
        ix=np.unravel_index(ids,L.shape)
        diff=(W[ix]*wt[ix])[:,None]*(quad(S[ix])-r[ix])
        row=dict(label=label,n=len(ids),sumabs=abs(diff).sum(axis=0).tolist(),delta=diff.sum(axis=0).tolist())
        audit.append(row)
        h[ix]+=diff
    result=h.sum(axis=(0,1,2,3))
    return dict(part=part,cell=result.tolist(),n=len(L.ravel()),mixed=int(medium.sum()),quad=int(severe.sum()),repair=int(recheck.sum()),
         peak=np.max(abs(np.sum(h,axis=-2)),axis=(0,1,2)).tolist(),audit=audit)

def calibrator():
    import subprocess,ctypes as c
    from hashlib import sha256
    src=ROOT/'src/v20ninepair_ff.cpp'
    header=ROOT/'build/v20virt/kernels.hpp'
    tag=sha256(src.read_bytes()+header.read_bytes()).hexdigest()[:16]
    dll=ROOT/'build'/('v20ninepair_ff_'+tag+('.dll' if os.name=='nt'else'.so'))
    if not dll.exists():
        subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno','-shared','-static'if os.name=='nt'else'-fPIC',
                        '-I'+str(header.parent),str(src),'-o',str(dll)],cwd=ROOT,check=True)
    f=c.CDLL(str(dll)).ff
    f.argtypes=[c.c_int,c.c_void_p,c.c_void_p];f.restype=None
    def invoke(S):
        S=np.ascontiguousarray(S,dtype='d')
        ans=np.empty(S.shape[:-1])
        f(ans.size,S.ctypes.data,ans.ctypes.data)
        return ans
    return invoke

def calibration(z,n,m,mode,fn,ex=(1.12,1.03,1.5)):
    vals=[]
    for part in range(6):
        a,w=grid(z,part,n,m,ex,mode)
        S,W=angular_data(z,part,*a,'hard')
        ct=0
        if part<2 or part>=4:
            # Fff has only the f^2 gluon-parent collinear face.
            ev,w0=angular_data(z,part,*a,'colraw')
            i,j=(part,2)if part<2 else (2,3)
            k,l=[p for p in range(4)if p not in (i,j)]
            s=lambda i,j:ev[...,idx(i,j)]
            den=s(i,j);H=s(k,l);A=s(i,k)+s(j,k);B=s(i,l)+s(j,l)
            t=s(i,k)*s(j,k)/A**2
            tree=A/B+B/A+2*H/(A*B)
            ct=-(w0/den)*tree*(1-2*t)*(4./3*np.log(den*a[1]**2)-20./9)
        vals.append(float(np.sum(w*(W*fn(S)+ct))))
    return np.array(vals)

def probe(z,f,archive=False):
    key=angle(z)
    metrics=audit(z)
    d=read()
    h=d['h4'][key]
    base=h['grids']['6_4']
    old=np.array(base['bulk'])[:,5]
    a=calibration(z,6,4,0,f)
    if max(abs(a-old))>1.e-4:raise ArithmeticError((z,a-old))
    high=calibration(z,16,10,1,f)
    ref=base['H4'][5]-base['Fff_minus_reference']
    # Freeze the original surface resolution even after the production run refines it.
    face_order=h.get('map_check',{}).get('calibration_face_order',base['face_order'])
    face=np.array(h['faces'][str(face_order)]['values'])[:,5].sum()
    c=lambda a:a.sum()+face-np.array(h['ct'])[:,5].sum()-ref
    print(z,'independent Fff kernel vs full n6',max(abs(a-old)),'residual high',c(high),flush=True)
    metrics.update(kernel_delta=(a-old).tolist(),calibration_face_order=face_order,
                   Fff_H4_reference=ref,high_bulk=high.tolist(),high_residual=float(c(high)),rows=[])
    configs=[(6,4,0,1.5),(6,4,1,1.5),(8,5,0,1.5),(8,5,1,1.5),(8,5,2,1.5),(8,5,3,1.5),(10,6,1,1.5),(12,7,1,1.5)]
    configs+=[(8,6,3,2.),(8,6,3,2.5),(8,6,4,1.),(8,6,4,1.3),(11,7,4,1.3),(14,9,4,1.3)]
    for n,m,mode,p in configs:
        a=calibration(z,n,m,mode,f,(1.12,1.03,p))
        print(z,n,m,mode,p,'sector deltas',np.round(a-high,3),'Fff residual',round(c(a),4),flush=True)
        metrics['rows'].append(dict(n=n,m=m,mode=mode,power_r=p,sector_delta=(a-high).tolist(),residual=float(c(a))))
    if archive:h['map_check']=metrics;save(d)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('z',type=float,nargs='*')
    p.add_argument('--save',action='store_true')
    a=p.parse_args()
    f=calibrator()
    for z in a.z or SIDES:probe(z,f,a.save)
