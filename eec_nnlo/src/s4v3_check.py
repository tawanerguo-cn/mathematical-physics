# SPDX-License-Identifier: GPL-3.0-or-later
"""Numerical regression of the ordered projection, triangle moments and fixed angular kernel."""
import singlet_rv as rv
from s4v3 import *
from scipy.special import roots_legendre
import numpy as np
import time
from functools import lru_cache

def reference(ev):
    a,b,s=rv.angles(ev[None])
    def make(idx,parity=False):
        ind=np.ix_([0]+list(idx),[0]+list(idx))
        return (b[ind],a[ind],s[ind]) if parity else (a[ind],b[ind],s[ind])
    out=0
    for st in ['pp','pm']:
        flip=st=='pp'
        af=make(range(6))
        ah=make((2,3,0,1,5,4) if flip else (2,3,0,1,4,5),flip)
        _,f=rv.primitive(af,st)
        h,_=rv.primitive(ah,st,False)
        out+=np.sum((f*h.conj()).real)
    return out

def spin(seed):
    e=rv.born.sample(seed)
    s=2*(e[:,0:1]@e[:,0:1].T-e[:,1:]@e[:,1:].T)
    q=[s[int(i)-1,int(j)-1] for i,j in pairs]
    a=scalar(*q)
    b=reference(e)
    c=F(*q)
    d=float(rv.sym(e)['F'][0])
    row=dict(seed=seed,ordered=mp.nstr(a,26),spin=b,F=mp.nstr(c,26),spinF=d,err=max(abs(float(a)-b)/max(1,abs(b)),abs(float(c)-d)/max(1,abs(d))))
    if seed in [0,2]:
        a1=scalar(*q,direct=True)
        row['triangle_abs']=mp.nstr(abs(a-a1),7)
        assert abs(a-a1)<mp.mpf('1e-28')
    print(seed,row['err'],flush=True)
    assert row['err']<2e-9
    return row

def angular(same):
    # Independent evaluation at L=J=1. Direct angular quadrature with explicit linear kernels.
    ns,nphi=16,36
    u,wt=roots_legendre(ns)
    cost=np.repeat(u,nphi)
    phi=np.tile(2*np.pi*np.arange(nphi)/nphi,ns)
    def angle(t):return t*cost+np.sqrt((1-t*t)*(1-cost*cost))*np.cos(phi)
    g,A,B,m=1/8,3/8,1/4,1/4
    d1=cost*A
    d2=angle(1-2*g*m/(A*B))*B
    dat=[g,(A+d1)/2,(A-d1)/2,(B+d2)/2,(B-d2)/2,m]
    if not same:dat=[dat[i] for i in [1,0,2,3,5,4]]
    arr={pair:val+np.zeros_like(cost) for pair,val in zip(pairs,dat)}
    v={'s'+i:np.concatenate([arr[''.join(sorted((p[int(i[0])-1],p[int(i[1])-1])))] for p in perms]) for i in pairs}
    v['s56']=1
    for i in '1234':
        v['x'+i]=sum(v['s'+p] for p in pairs if i in p)
        v['t'+i]=1-v['x'+i]
    for i,j in pairs:v['h'+i+j]=v['x'+i]*v['x'+j]-v['s'+i+j]
    def linear(label):
        name,args=label.split(':')
        a,b,*w=[v[x] for x in args.split(',')]
        if name in ('mX','mY','mZ'):return .5
        if name=='i3m':return -1.5
        if name=='l0':return -b
        if name=='l1':return -b/2
        p,q=w
        if name=='lsm1':return b-a+q-p+(a-b)*(p-q)-1
        ans=p-b+q-b-(a-b)**2/2+(a-p)*(a-q)/2
        return ans if name=='lsm1_2mht' else ans-1.5*((a-p-q)/2+p*q/b)
    from collections import Counter
    common=Counter()
    for _,d,_ in blocks():common|=Counter(d)
    powers=[[v['s'+name]**k for k in range(14)] for name in pairs]
    def val(num):
        out=0
        for e,c,q in num:
            p=1
            for i,k in enumerate(e):
                if k:p=p*powers[i][k]
            out=out+(c/q)*p
        return out
    acc=0
    for name,d,num in blocks():
        q=val(num)*linear(name)
        for k,n in (common-Counter(d)).items():q=q*v[k]**n
        acc=acc+q
    ans=(acc.reshape(len(perms),ns,nphi).mean(axis=-1)@wt).sum()/(64*2)*(2 if same else 4)
    a,b=((21504549907015919,1099331782805420855588038901760) if same else
         (138101244771397,16531305004592794820872765440))
    print('angular',same,ans,a/b,ans/(a/b)-1,flush=True)
    assert abs(ans/(a/b)-1)<1e-10
    return dict(order=[ns,nphi],direct=ans,exact=[a,b],relative=abs(ans/(a/b)-1))

def common_points():
    from s4v3_common import masks,pieces,factors,gfun
    from flint import fmpq
    local,full=masks()
    p,u=pieces(1,1)
    data=[]
    for vals in [[2,3,5,7,8,11],[3,4,6,6,4,3],[10,12,16,14,12,11]]:
        # Exact rational interior invariant test points. Check four-body Gram sign.
        a,b,c,d,e,f=vals
        assert (a*f-b*e-c*d)**2-4*b*e*c*d<0
        s=dict(zip(pairs,[fmpq(y,sum(vals)) for y in vals]))
        ordered=0
        unweighted=0
        weights=[]
        for perm in perms:
            v=[s[''.join(sorted((perm[int(i)-1],perm[int(j)-1])))] for i,j in pairs]
            lw,cw=fmpq(1),fmpq(1)
            for k,n in full.items():
                t=factors[k](*v)
                cw*=t**n
                lw*=t**local[k]
            assert u(*v)*lw==cw
            ordered+=p(*v)*u(*v)
            unweighted+=p(*v)/lw
            weights.append(cw)
        assert len(set(map(str,weights)))==1 and ordered==unweighted*weights[0]
        data.append(dict(invariants=vals,denominator=sum(vals),weight=str(weights[0]),F_L1_J1=str(ordered/64)))
    return data

if __name__=='__main__':
    mp.dps=35
    out=dict(spin=[spin(i) for i in range(12)],angular=dict(same=angular(True),cross=angular(False)),common=common_points())
    (ROOT/'results/s4v3_check.json').write_text(json.dumps(out,indent=2)+'\n')
