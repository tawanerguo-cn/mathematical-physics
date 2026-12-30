"""Exact transport of a massless event to a prescribed pair angle.
All momenta given as spatial three-vectors in the unit-energy c.m. frame.
No smearing approximation. The density of shifts integrates to unity.
"""
from itertools import combinations
import math
import numpy as np
from scipy.special import roots_legendre
import lo
from exch_kernel import c40
from primary_fixed_mc import ROOT,net,stats
from multiprocessing import Pool
import json,sys

def sq(v):
    return np.einsum('...i,...i->...',v,v)

def norm(v):
    return np.sqrt(sq(v))

def unit(v):
    return v/norm(v)[...,None]

def axes(p,i,j):
    a,b=unit(p[:,i]),unit(p[:,j])
    return unit(a+b),unit(a-b),sq(a+b)/4,sq(a-b)/4

def shift(p,i,j,r):
    # r=exp(s/4), scalar or per event. det L=1.
    x,y,ct,st=axes(p,i,j)
    return move(p,i,j,x,y,r)

def move(p,i,j,x,y,r):
    def proj(h):
        return np.einsum('bki,bi->bk',p,h)[:,:,None]*h[:,None,:]
    a=np.asarray(r).reshape(-1,1,1)
    t=p+(1/a-1)*proj(x)+(a-1)*proj(y)
    E=norm(t)
    N=E.sum(axis=1)
    J=N**(3-2*p.shape[1])
    for k in range(p.shape[1]):
        if k not in (i,j):J*=norm(p[:,k])/E[:,k]
    return t/N[:,None,None],J

def push(p,i,j,z,power=3):
    x,y,ct,st=axes(p,i,j)
    o=z*ct/((1-z)*st)
    t,J=move(p,i,j,x,y,np.sqrt(np.sqrt(o)))
    a=power
    rho=math.factorial(2*a-1)/math.factorial(a-1)**2*(o/(1+o)**2)**a
    return t,J*rho*2*norm(t[:,i])*norm(t[:,j])/(z*(1-z))

def sij(p,i,j):
    a,b=p[:,i],p[:,j]
    return norm(a)*norm(b)*sq(unit(a)-unit(b))

def dalitz(v):
    # S13=x, S23=y, S12=h. Event oriented along parton 3.
    r,b=v.T
    x=r*b;y=r*(1-b);h=1-r
    c=(1-y)/2-b
    t=np.sqrt(b*(1-b)*h)
    h0=np.zeros_like(c)
    a=np.stack([t,h0,c],axis=1)
    g=np.stack([h0,h0,r/2],axis=1)
    return np.stack([a,-a-g,g],axis=1),r

def loint(v,z,power):
    p,j=dalitz(v)
    val=np.zeros(len(p))
    for i,k in combinations(range(3),2):
        q,w=push(p,i,k,z,power)
        x=sij(q,0,2);y=sij(q,1,2)
        val+=w*((1-x)**2+(1-y)**2)/(x*y)
    return val*j

def gauss(z,n=128,power=3):
    v,w=roots_legendre(n)
    v=(1+v)/2;w=w/2
    b,r=np.meshgrid(v,v)
    vec=np.column_stack([r.ravel(),b.ravel()])
    return np.sum(np.outer(w,w)*loint(vec,z,power).reshape(n,n))

def four(v):
    # 1 + (234), use d=s23,f=s34, normalized to the cluster virtuality.
    r,b,c,t,h=v.T
    m=r*r
    d=b*c*c/2; f=b-d
    Y2=1-f;Y3=b
    k=d/(Y2*Y3)
    cp=1-2*k;sp=2*np.sqrt(k*(1-k))
    ct=2*t-1;st=2*np.sqrt(t*(1-t));zero=np.zeros_like(r)
    a=np.stack([st,zero,ct],axis=-1)
    e=np.stack([ct*np.cos(2*np.pi*h),np.sin(2*np.pi*h),-st*np.cos(2*np.pi*h)],axis=-1)
    def boost(y,n):
        return np.stack([r*y*n[:,0]/2,r*y*n[:,1]/2,y*((1+m)*n[:,2]+1-m)/4],axis=1)
    p1=np.stack([zero,zero,-(1-m)/2],axis=1)
    p2=boost(Y2,a)
    p3=boost(Y3,cp[:,None]*a+sp[:,None]*e)
    p4=-p1-p2-p3
    return np.stack([p1,p2,p3,p4],axis=1),2*r*m*(1-m)*b*2*c

def exchange(v,z,power=3):
    p,j=four(v)
    B=np.zeros(len(p));C=B.copy()
    for i,k in combinations(range(4),2):
        q,w=push(p,i,k,z,power)
        a,b,c,d,h,f=[sij(q,l,m) for l,m in combinations(range(4),2)]
        fac=-j*w*c40(a,b,c,d,h,f)
        B+=fac
        C+=fac*(2/3)*(np.log(d*f)-10/3)
    return np.stack([B,C],axis=1)

def work(arg):
    z,seed,ex,power=arg
    return net(lambda v:exchange(v,z,power),5,ex,seed)

def run(ex=15,reps=12):
    zz=[.01,.05,.1,.25,.5,.75,.9,.95,.99]
    ref=json.loads((ROOT/'results/exch.json').read_text())['runs']['n52_p5']
    rows=[]
    with Pool(6) as pool:
        for k,z in enumerate(zz):
            arg=[(z,836920+187*k+i,ex,2+i%2) for i in range(reps)]
            r=pool.map(work,arg)
            a=stats(r)
            b=ref[str(z)]
            tar=np.array([float(b['B_exact']),float(b['C'])])
            a.update(z=z,reference=tar.tolist(),pull=((a['mean']-tar)/a['se']).tolist(),
                     a2=stats(r[::2]),a3=stats(r[1::2]))
            rows.append(a)
            print(z,a['mean'],a['se'],a['pull'],flush=True)
            out=dict(columns=['B_X','X'],exponent=ex,replicates=reps,seed='836920+187*k+i',rows=rows)
            (ROOT/'results/angle_flow.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    run(*map(int,sys.argv[1:]))
