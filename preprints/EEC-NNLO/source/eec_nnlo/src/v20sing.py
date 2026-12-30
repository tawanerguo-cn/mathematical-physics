"""Open-angle vector singlet coefficient with independent recoil and angular charts.
The finite estimates carry scramble errors, not rigorous error bars.
For the exact RR radial primitive see v20sing_radial.py.
"""
from pathlib import Path
import sys,ctypes as ct,time,json,csv,math,argparse
import numpy as np
from scipy.stats import qmc
from functools import lru_cache
from v20sing_compile import ROOT,WORK,compile
R=ROOT/'results'
@lru_cache(None)
def lib(fast):
    file=WORK/('v20sing_fast.dll' if fast else 'v20sing.dll')
    if not file.exists():compile(fast)
    v=ct.CDLL(str(file))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    v.four_batch.argtypes=[ct.c_int,dp,dp]
    v.four_batch.restype=None
    v.eik_angle.argtypes=[ct.c_int,ct.c_double,dp,dp]
    v.eik_angle.restype=None
    return v
def energies(v,z):
    # dP dr, r=w/[(1-w)sqrt(d)], H=1-P, d=1-zH
    a,w=v.T[:2]
    P=a*a
    H=(1-a)*(1+a)
    d=(1-z)+z*P
    D=np.sqrt(d)
    t=D*(1-w)+w
    q=D*w+(1-w)
    x=H*w/t
    y=H*(1-w)/q
    jac=2*a*H/(t*q)
    return x,y,P,jac
def four(v,z):
    x,y,P,j=energies(v,z)
    m=np.sqrt(P)
    sz=2*np.sqrt(z*(1-z))
    A=np.stack([x*0,x*0,x],axis=1)/2
    B=np.stack([y*sz,y*0,y*(1-2*z)],axis=1)/2
    h=1-(x+y)/2
    k=-A-B
    # Rotation to the canonical P-rest frame. n_A points along azimuth alpha.
    base=m[:,None]*np.array([0.,0.,1.])-k*(1-k[:,2]/(h+m))[:,None]
    alpha=np.arctan2(base[:,0],base[:,2])
    b=8*v[:,2]
    sector=b.astype(int)
    r=b-sector
    psi=v[:,3]*np.pi/2
    ch=np.sqrt(z/(1-z))*m
    L=np.where(sector%2==0,ch,1/ch)
    anchor=sector//2
    alpha=alpha+(anchor%2)*(2*np.arctan(ch))+(anchor//2)*np.pi
    sgn=np.where((anchor+sector)%2==0,1,-1)
    limit=np.arctan2(L,np.cos(psi))
    theta=r*limit
    f=np.cos(theta);g=np.sin(theta)*np.cos(psi)*sgn
    n=np.stack([np.sin(alpha)*f+np.cos(alpha)*g,
                np.sin(psi)*np.sin(theta),
                np.cos(alpha)*f-np.sin(alpha)*g],axis=1)
    def pair(n):
        p=np.sum(n*k,axis=1)
        return np.column_stack([h+p,m[:,None]*n+k*(1+p/(h+m))[:,None]])/2
    p=np.stack([np.column_stack([x/2,A]),np.column_stack([y/2,B]),pair(n),pair(-n)],axis=1)
    return np.ascontiguousarray(p),j*(x*y)**2*np.sin(theta)*limit

def cut4(p,fast=True):
    a=np.empty((len(p),7))
    lib(fast).four_batch(len(p),np.ascontiguousarray(p),a)
    return a

def weights4(v,z,fast=True,audit=True):
    p,j=four(v,z)
    a=cut4(p,fast)
    if audit and fast:
        n=p[:,:,1:]/p[:,:,:1]
        # The old spinor code has large cancellations when two gluons become
        # collinear or one is hard and the other nearly antipodal.
        def risk(i,k):
            s=p[:,i,0]*p[:,k,0]*np.sum((n[:,i]-n[:,k])**2,axis=1)
            h=p[:,i,0]*p[:,k,0]*np.sum((n[:,i]+n[:,k])**2,axis=1)
            return np.minimum(s,h)
        loc=np.minimum.reduce([risk(i,k) for i,k in [(0,1),(2,3),(1,3)]])
        sel=(loc<1.e-6)|(~np.isfinite(a).all(axis=1))|(abs(a*j[:,None]).max(1)>20)
        if np.any(sel):a[sel]=cut4(p[sel],False)
    if not np.isfinite(a).all():raise ArithmeticError('nonfinite 4-body event')
    return np.column_stack([j[:,None]*a,j])
def weights5(v,z,fast=True,audit=True):
    x,y,P,j=energies(v,z)
    g=np.sqrt(P/(1-x))
    w=np.ascontiguousarray(v.copy())
    w[:,0]=x;w[:,1]=g
    J=j*(1-z*x)/(2*g*(1-x))
    def apply(w,mode):
        a=np.empty((len(w),4))
        lib(mode).eik_angle(len(w),z,np.ascontiguousarray(w),a)
        return a
    a=apply(w,fast)
    if audit and fast:
        sel=(abs(a[:,:3]*J[:,None]).max(1)>4)|(~np.isfinite(a).all(axis=1))|(w[:,4]>.99995)
        if np.any(sel):a[sel]=apply(w[sel],False)
    if not np.isfinite(a).all():raise ArithmeticError('nonfinite 5-body event')
    return a*J[:,None]

def evaluate(fn,z,m,rep,seed):
    start=time.perf_counter()
    rows=[];peak=0.
    k=4 if fn==weights4 else 7
    for i in range(rep):
        v=qmc.Sobol(k,seed=seed+i,scramble=True,bits=52).random_base2(m)
        y=fn(v,z)
        peak=max(peak,float(abs(y[:,:-1]).max()))
        rows.append([a.mean(axis=0).tolist() for a in [y[:len(y)//2],y]])
    arr=np.array(rows)
    cuts=arr[:,1,:-1].sum(1)
    se=float(np.std(cuts,ddof=1)/rep**.5)
    return dict(time=time.perf_counter()-start,power=m,rep=rep,seed=seed,peak=peak,
        total=float(cuts.mean()),se=se,half=float(arr[:,0,:-1].sum(1).mean()),
        mean=arr[:,1].mean(0).tolist(),stderr=(arr[:,1].std(0,ddof=1)/rep**.5).tolist(),
        per_seed=arr[:,1].tolist())
def vv(z):
    from amplitude_gpl import stripped as gg
    from amplitude_qqg import stripped as qq
    return dict(ggg=float(gg(z)),qqg=float(qq(z)))
def run(args):
    dest=R/('v20sing_'+args.name+'.json')
    data={'scope':'S(z), Born / a^3 kappa stripped, local recoil; four and five body estimates are statistical',
          'four':['Bqq','Bqg','Bgg','Fsame','Fcross','Gsame','Gcross','phase4'],
          'five':['RRsame','RRcross','RRqg','phase5'],'points':{}}
    if args.resume and dest.exists():data=json.loads(dest.read_text(encoding='utf-8'))
    def save():
        dest.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf-8')
    for t in args.z:
        if not 0<float(t)<1:raise ValueError('open angle required')
        z=float(t)
        q=data['points'].setdefault(t,{})
        for k in args.cuts:
            if args.resume and k in q:continue
            if k=='vv':q[k]=vv(t)
            if k=='four':q[k]=evaluate(weights4,z,args.m4,args.rep,args.seed)
            if k=='five':q[k]=evaluate(weights5,z,args.m5,args.rep,args.seed+19451)
            print(t,k,q[k].get('total',q[k]),q[k].get('se'),q[k].get('time'),flush=True)
            save()
        if all(i in q for i in ('four','five','vv')):
            S=sum(q['vv'].values())+q['four']['total']+q['five']['total']
            SE=math.hypot(q['four']['se'],q['five']['se'])
            q.update(S=S,SE=SE,SU3_nf5=S*40/99,SU3_nf5_SE=SE*40/99)
            print(t,S,SE,flush=True)
            save()
    return data
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('z',nargs='+')
    p.add_argument('--name',default='new')
    p.add_argument('--cuts',nargs='+',choices=['four','five','vv'],default=['five','four','vv'])
    p.add_argument('--m4',type=int,default=12)
    p.add_argument('--m5',type=int,default=15)
    p.add_argument('--rep',type=int,default=8)
    p.add_argument('--seed',type=int,default=8123081)
    p.add_argument('--resume',action='store_true')
    run(p.parse_args())
