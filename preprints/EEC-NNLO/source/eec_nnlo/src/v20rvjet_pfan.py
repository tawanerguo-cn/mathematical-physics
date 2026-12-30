"""Raw pre-pinch leading-divergence analysis, massless one-loop collinear sectors."""
from v20rvjet_scalar import rows,lower,results
from v20ab_rrfan import refine,standard,pareto,dot
from flint import fmpq_mpoly_ctx,fmpq as Q,fmpz_mat
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod
import numpy as np
import json
from itertools import product
R=fmpq_mpoly_ctx.get(('x','y','r','d','l0','l1','l2','l3','W','b'))
x,y,r,d,l0,l1,l2,l3,W,b=R.gens()
S=x+y+r;T=l0+l1+l2+l3
V=l0*S+(y+r)*l1+r*l2
def factors(soft):
    m=[x*y,x*r,y*r]
    m[soft]*=d;m[(soft+1)%3]*=W
    p,q,f=m;F=p+q+f
    G=l0*l2*p+l0*l3*F+l1*l3*f
    return (x,y,r,d,l0,l1,l2,l3,W,F,G,V,x+y,x+r,y+r,S,T)
@lru_cache(None)
def lattice(color='FFF',chain=(0,1,3,7,15)):
    out={}
    for c,E,M,P in rows():
        if c!=color or M!=chain:continue
        tab=defaultdict(lambda:R.constant(0));U=(4+2*b)
        for (core,k,hard,Z,A,nu,eta),power,g in lower(E,M,P):
            p0,p1,p2=core;i,j,z=hard
            h=sum(eta)
            a=(2+i+p0+p1,2+j+p0+p2,2+z+p1+p2,*nu,-k,-A,-1-h,-Z[2],-Z[1],-Z[0],-5,-3-sum(nu)+2*A+h)
            tab[a,core]+=g*U**power*(-1,b,b*(1-b))[A]
        out[E]={a:c for a,c in tab.items()if c}
    return out
@lru_cache(6)
def _full(color,subset,soft):
    fs=factors(soft)
    packets=lattice(color)
    points=defaultdict(lambda:R.constant(0))
    for E in subset:
        for (a,core),v in packets[E].items():
            e=a[:3]
            m=(*e,1+core[soft],*(q+1 for q in a[3:7]),core[(soft+1)%3],*a[7:])
            assert len(m)==len(fs)
            points[m]+=v
    points={m:v for m,v in points.items()if v}
    lo=tuple(map(min,zip(*points)))
    W0=defaultdict(dict)
    for m,v in points.items():
        t=tuple(q-a for q,a in zip(m,lo))
        for i,w in v.terms():W0[t[9:]][t[:9]+(int(i[9]),)]=w
    U=sum((R.from_dict(a)*prod(f**n for f,n in zip(fs[9:],u)if n) for u,a in W0.items()),R.constant(0))
    return lo,U
def full(color,subset,soft,meas):
    lo,U=_full(color,tuple(subset),soft)
    return tuple(q+int(i<3 and i!=2-meas)for i,q in enumerate(lo)),U
def vec(m):return tuple(map(int,m[:8]))
def sup(f):return tuple(set(vec(m)for m,v in f.terms()))
def mask(i,j):
    return tuple(idx for idx in range(8)if idx not in (i,j))
def faces(fs,lo,ij):
    groups=sorted({pareto(tuple(tuple(k[i]for i in ij)for k in sup(f)))for f,t in zip(fs,lo) if t},key=lambda a:(len(a),a))
    cones=[standard(6)]
    for g in groups:
        if len(g)>1:cones=[q for M in cones for q in refine(g,M)]
    return [tuple(tuple(z[ij.index(k)]if k in ij else 0 for k in range(8))for z in M)for M in cones]
def selected(color='FFF'):
    g=json.loads((results/'v20rvjet_complete33.json').read_text(encoding='utf8'))
    return tuple(tuple(a[1])for a in g['families']if a[0]==color)
def profile(soft=0,meas=0,color='FFF',subset=None,n=4):
    if subset is None:subset=selected(color)
    fs=factors(soft);lo,U=full(color,subset,soft,meas)
    weights=(2,2,2,1-3*(soft==meas),0,0,0,0,0,0,1,0,0,0,0,-8,-2)
    print('axes',soft,meas,lo,'size',len(U),flush=True)
    V=np.array([m for m,v in U.terms()if m[9]<=3],dtype='int32')
    mats=[np.array(sup(f),dtype='int32')for f in fs]
    stat=Counter();bad=Counter();acc=Counter()
    for i,j in product(range(3),range(4,8)):
        for t in faces(fs,lo,mask(i,j)):
            M=np.array(t,dtype='int32').T
            Z=np.stack([np.min(A@M,axis=0)for A in mats],axis=0)
            H=V[:,:8]@M+np.array(lo)@Z
            C=np.sum(H<=0,axis=1)+1-V[:,9]
            sel=np.flatnonzero(C>=n)
            stat[np.max(C)]+=1
            if not len(sel):continue
            low=np.min(H[sel],axis=0)
            slope=np.array(weights)@Z
            for g,p,ss in zip(t,low,slope):
                if p<=0 and not ss:bad[g,p]+=1
            for a0 in set((int(V[z,9]),int(sum(H[z]<=0)),int(sum(np.minimum(H[z],0))),int(sum(M[3,H[z]<=0])==0)) for z in sel):
                acc[a0]+=1
    print('top',stat,acc,'bad',bad,flush=True)
if __name__=='__main__':
    for u in range(3):profile(u,(u+1)%3)

