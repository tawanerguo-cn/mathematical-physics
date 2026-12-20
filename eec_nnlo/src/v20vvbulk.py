"""Single-scale loops of connected RV: tensor reduction and exact CDR coefficients."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import permutations,combinations,product
from functools import lru_cache
from math import prod,factorial
import time,gzip,json
from flint import fmpq_mpoly_ctx as ctx,fmpq as Q,fmpq_poly as Poly
from v19rv import components,unpack,files,load,root,edges,orbits,mass,perm
from v20four_cert import powers4,masks
import numpy as np
outpath=root/'results/v20vvbulk_terms.json.gz'
colors=('FFF','FFA','FAA','FFf','FAf','Fff')
simple={(1,1),(2,),(3,)}

def connected():
    for src in files:
        obj=load(files[src])
        scale=Q(*obj.get('multiplier',[1,1]))
        for i,(c,e,M,tt)in enumerate(obj['rows']):
            if M[-1].bit_count()<2 or len(components(e,M))>1:continue
            k=tuple((s^t).bit_count()for s,t in zip(M,M[1:]))
            yield src,i,c,tuple(e),tuple(M),tt,k,scale

@lru_cache(None)
def factors(n,m,alpha,d):
    u=n-2-m
    # Return b * (-b)_u (1+b)_{alpha0-u}(1+b)_{alpha_last-u} *
    # prod(alpha_mid!) * D^d / (1+2b)_{n+sum alpha-2u-1}. Overall minus in caller.
    B=Poly([0,1]);p=B*Poly([4,2])**d*prod(factorial(t)for t in alpha[1:-1]);q=Poly([1])
    for x,h in ((-B,u),(1+B,alpha[0]-u),(1+B,alpha[-1]-u)):
        for j in range(h):p*=x+j
        for j in range(-h):q*=x-1-j
    for j in range(n+sum(alpha)-2*u-1):q*=1+2*B+j
    while not q[0]:
        assert not p[0]
        p,q=p.right_shift(1),q.right_shift(1)
    v=[]
    for i in range(5):
        v.append((p[i]-sum(v[j]*q[i-j]for j in range(i)))/q[0])
    return Poly(v)

def pack(allowed=simple):
    groups=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
    count=Counter()
    ids=[]
    for src,i,col,e,M,tt,k,scale in connected():
        count[k]+=1
        if k not in allowed:continue
        ids.append((src,i,col,k))
        order=min(orbits(e,M).values())
        (e0,M0),p,rev=order
        # Reversing the canonical loop would change the shift. Use the true chain.
        key=col,e0,tuple(perm(m,p)for m in M)
        ee=[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
        tab=groups[key]
        for t in tt:
            w,d,s,E=unpack(t)
            h=[0]*6
            for j,l in enumerate(ee):h[l]=s[j]
            v=[0]*4
            for j,l in enumerate(p):v[l]=E[1+j]
            tab[(E[0],*v)][(*h,d)]+=w*scale
    return groups,count,ids

@lru_cache(None)
def arrangements(mask):
    ret=[]
    for p in permutations(range(4)):
        if perm(mask,p)!=(1<<mask.bit_count())-1:continue
        ix=[masks.index(perm(m,p))for m in masks]
        ret.append(tuple(ix.index(i)for i in range(10)))
    return ret

@lru_cache(None)
def canonical(mask,e):
    return min(tuple(e[j] for j in h)for h in arrangements(mask))

def reduce_rows(groups,loop_factor=factors,other=None):
    R=ctx.get(('p','q','r','v','w','x','D','a','b','c'))
    *s,D,a,b,c=R.gens()
    merged=defaultdict(Poly)
    for (col,ext,M),row in groups.items():
        n=len(M);k=tuple((x^y).bit_count()for x,y in zip(M,M[1:]))
        L=[sum((q for q,m in zip((a,b,c),M)if m>>i&1),R.constant(0)) for i in range(4)]
        U=sum(y*L[i]*L[j]for y,(i,j)in zip(s,edges))
        V=[-sum(y*L[i+j-l] for y,(i,j)in zip(s,edges) if l in (i,j))for l in range(4)]
        tab={G:R.from_dict({e+(0,0,0):w for e,w in vals.items()if w})for G,vals in row.items()}
        m=0
        while tab:
            new=defaultdict(lambda:R.constant(0))
            value=R.constant(0)
            for G,t in tab.items():
                e,*B=G
                value+=t*U**e*prod(x**j for x,j in zip(V,B))
                if e:new[(e-1,*B)]+=t*e*(e-1+D/2+sum(B))/(m+1)
                for y,(i,j)in zip(s,edges):
                    if B[i]*B[j]:
                        bb=B.copy();bb[i]-=1;bb[j]-=1
                        new[(e,*bb)]+=t*y*B[i]*B[j]/(m+1)
            for e,w in value.terms():
                exp=list(map(int,e))
                deg=exp[6];alpha=tuple(exp[7:7+n])
                P=[(exp[j]if j<6 else 0)-ext.count(h)for j,h in enumerate(masks)]
                if other is not None:
                    other(merged,col,k,M,m,alpha,deg,tuple(P),w)
                    continue
                P[masks.index(M[-1])]-=n-2-m
                assert sum(P)==-1,(P,col,ext,M)
                merged[col,k,canonical(M[-1],tuple(P))]-=loop_factor(n,m,alpha,deg)*w
            tab=new;m+=1
    return {key:tuple(v[i]for i in range(5))for key,v in merged.items()if v}

def read():
    with gzip.open(outpath,'rt',encoding='utf-8')as f:
        return {(c,tuple(k),tuple(e)):tuple(map(Q,x))for c,k,e,x in json.load(f)['terms']}

@lru_cache(None)
def powers():
    P=[]
    for (theta,outer),rev,chart in product(((0,0),(1,0),(1,1)),range(2),range(3)):
        if outer and chart==1:continue
        w,e,spin=powers4(theta,rev,outer,chart)
        for p in permutations(range(4)):
            z=e[[edges.index(tuple(sorted((p[i],p[j]))))for i,j in edges]]
            H=np.array([np.min(z[list(mass(m))],0)for m in masks])
            P.append((w,H))
    return np.stack([w for w,h in P]),np.stack([h for w,h in P])

def report(data):
    keys=sorted(data)
    W,H=powers()
    d=Counter()
    for key in keys:
        c,k,e=key
        low=tuple((W+np.array(e)@H).min(0))
        d[c,k,tuple(map(int,low))]+=1
    print(d,flush=True)
    print(Counter((c,k)for c,k,e in keys),flush=True)

if __name__=='__main__':
    start=time.time()
    groups,inventory,ids=pack()
    print('rows',len(ids),'groups',len(groups),'types',inventory,'sec',time.time()-start,flush=True)
    data=reduce_rows(groups)
    print('polys',len(data),time.time()-start,flush=True)
    with gzip.open(outpath,'wt',encoding='utf-8')as f:
        json.dump(dict(ids=ids,inventory={str(k):v for k,v in inventory.items()},
                       terms=[(c,k,e,list(map(str,v)))for (c,k,e),v in sorted(data.items())]),f)
    report(data)
