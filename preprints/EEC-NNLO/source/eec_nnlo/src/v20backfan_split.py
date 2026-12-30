"""Single-gap RR projection. Two spectators on the plus side and a third on the minus side."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(885)
from v20backrad_three import E,DD,mask,shift,L
from v20input import getlines,results
from itertools import combinations
from math import factorial
from functools import lru_cache
from collections import defaultdict,Counter
import time,sys,json,numpy as np
from flint import fmpq as Q,fmpq_poly as P,ctx
ctx.threads=1
# X,Y,Z,g12,g13,g23; l,r,1+l,1+lr,1+r,T,E,C,p,W.
N=16;O=(0,)*N
def at(i):return tuple(int(j==i)for j in range(N))
X,Y,Z,G,A,B,l,r,l1,l2,r1,T,E0,C,p,W=map(at,range(N))
def times(j,d):return tuple(j*x for x in d)
def add(*args):return tuple(map(sum,zip(*args)))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def neg(v):return tuple(-i for i in v)
edges={3:(1,sub(X,l)),5:(1,sub(Y,add(l,r))),9:(0,p),17:(0,O),
       6:(1,sub(C,r)),10:(0,add(l,p)),18:(0,l),
       12:(0,add(l,r,p)),20:(0,add(l,r)),24:(1,sub(Z,p))}
def lead(m):
    if m==32:return 0,T
    if m==33:return 0,W
    if m in edges:return edges[m]
    if m==7:return 1,sub(E0,add(l,r))
    return 0,add({1:O,2:l,3:l1,4:add(l,r),5:l2,6:add(l,r1),7:T}[m&7],{8:p,16:O,24:W}[m&24])
def expansion(m):
    if m==32:return {1:{sub(Z,p):1}}
    if m==33:return {1:{sub(X,l):1,sub(Y,add(l,r)):1}}
    if lead(m)[0]==1:return {}
    D=defaultdict(Counter)
    for e,(k,v) in edges.items():
        if m&e!=e:continue
        if k:D[k][v]+=1
        if e in (10,12):
            D[1][A if e==10 else B]-=1
            D[2][sub(add(X if e==10 else Y,Z),v)]+=1
    return D
@lru_cache(None)
def jets(mask,power,k):
    # T and W have the same b slope. Delta shift in W survives as eta.
    base=times(power,lead(mask)[1])
    u=P([power,-2])if mask>=32 else P([power])
    h=expansion(mask)
    ans=[(0,0,base,P([1]))]
    for t,F in h.items():
        for w,g in F.items():
            v=add(base,sub(w,lead(mask)[1]))
            ans.append((t,0,v,u*g))
            if mask==33:ans.append((t,1,v,P([-g])))
    for w,g in h.get(1,{}).items():
        for v,f in h.get(1,{}).items():
            vec=add(base,w,v,times(-2,lead(mask)[1]))
            ans.append((2,0,vec,u*(u-1)*(Q(g*f,2))))
            if mask==33:
                ans.append((2,1,vec,(1-2*u)*Q(g*f,2)))
                ans.append((2,2,vec,P([Q(g*f,2)])))
    return [(n,j,v,s)for n,j,v,s in ans if n<=k and s]
def tensor(f,m,order,rem):
    P0=Counter({mask(*e):int(t)for e,t in zip(E,m)if t})
    P0.subtract(f);P0.update({32:-order-1,33:-order-1})
    terms={(0,0,O):P([1])}
    for idx,u in P0.items():
        if not u:continue
        R=defaultdict(lambda:P([0]))
        for n,j,v,s in jets(idx,u,rem):
            for (n0,j0,v0),z in terms.items():
                if n+n0<=rem:R[n+n0,j+j0,add(v,v0)]+=z*s
        terms=R
    return [(j,v,z)for (n,j,v),z in terms.items()if n==rem and z]
def collect(cuts=(2,3),limit=0):
    start=time.time()
    Z=defaultdict(lambda:P([0]))
    ct=Counter();weights=Counter()
    for i,(e,R) in enumerate(getlines('RR')):
        terms=tuple(dict.fromkeys(row[2]for row in R))
        m=np.frombuffer(''.join(terms).encode(),dtype=np.uint8).reshape(-1,10).astype(np.int16)-48
        src=None
        for mirror in (False,True):
            for perm in L:
                if perm[0]>perm[1]:continue
                a,f=shift(e,perm,mirror)
                tab=m[:,a]
                value=sum(lead(q)[0]for q in f)-tab@DD[:,2]
                ids=np.flatnonzero(value>=min(cuts))
                if not len(ids):continue
                if src is None:
                    F=defaultdict(lambda:P([0]))
                    for col,j,t,num,den in R:F[t,col]+=P([0]*j+[Q(num,den)])
                    src=defaultdict(list)
                    for (t,col),w in F.items():
                        if w:src[t].append((col,w))
                for idx in ids:
                    for k in cuts:
                        rem=int(value[idx])-k
                        if rem<0:continue
                        assert rem<=2
                        ct[k,rem]+=1
                        for j,v,z in tensor(f,tab[idx],k,rem):
                            assert sum(v[:6])+v[12]+v[13]==-k,v
                            for col,w in src[terms[idx]]:
                                Z[k,int(mirror),col,j,v]+=w*z
        if (i+1)%150==0:print('source',i+1,len(Z),ct,round(time.time()-start,2),flush=True)
        if limit and i+1==limit:break
    out=[[k,t,c,j,v,list(map(str,P0.coeffs()))]for (k,t,c,j,v),P0 in sorted(Z.items())if P0]
    print('source done',len(out),ct,round(time.time()-start,2),flush=True)
    if not limit:
        from v20input import save_lines
        save_lines(results/'v20backfan_split.jsonl.gz',out)
    return out
if __name__=='__main__':collect(limit=int(sys.argv[1])if len(sys.argv)>1 else 0)
