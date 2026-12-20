"""Tensor product before the C integration, with disjoint x and S,U,V layers."""
from copy import copy
from collections import defaultdict
from functools import lru_cache
from math import prod
from time import perf_counter
import json
from v20rfamix_ang import G,H,b,blocks,clean,zero0,gaussian,target
from v20rfamix_fast import Layer
from v20endFAred import layers,Mat,Set,Q,pp,fkey,cap,ring,factors
from v20endFApoly import reducep

def components(c):
    V=defaultdict(zero0)
    for (k,J,l,X,D),v in blocks(c).items():
        if min(D[1],D[4])<0:
            for E,z in H.divide(D,int(D[4]<0)):V[k,J,l,X,E]+=v*z
        else:V[k,J,l,X,D]+=v
    V=clean(V)
    T=defaultdict(lambda:defaultdict(zero0))
    for (k,J,l,(x,y,r,s),D),v in V.items():
        for (i,K),z in gaussian(k,D).items():
            ex=list(K)
            ex[0]+=x+2
            ex[1]-=x+r+5
            ex[2]+=y+2
            ex[7]+=y+2
            ex[12]+=s+1
            ex[13]-=J.count(13)
            ex[14]-=J.count(7)
            ex[15]-=5+l
            T[tuple(ex[6:])][i,tuple(ex[:6])]+=v*z
    return T,len(V)

def order(K,X):
    A=Set(K)
    idx=[A.lookup[fkey(f)]for f in X]
    def call(key):
        u=[0]*A.n
        for h,p in zip(idx,key):u[h]+=p
        return tuple(u)
    return call

def compress(T,A,C):
    @lru_cache(None)
    def den(r):return prod((a**i for a,i in zip(A,r)if i),start=C.constant(1))
    out={}
    for j,W in T.items():
        base=tuple(min(e)for e in zip(*(d for d,p in W)))
        v=sum((den(tuple(i-k for i,k in zip(d,base)))*p for d,p in W),C.constant(0))
        if v:out[j]=reducep(v,base,A)
    return out

def run(c,show=False):
    tic=perf_counter()
    Z,L,angD,A0,E,B=layers(True)
    P=copy(L[0])
    F=factors()
    P.D={fkey(a):P.D[fkey(a)]for a in F[:6]}
    P.outconn={k:P.outconn[k]for k in E}
    left=Layer(P,(1,0))
    right=[Layer(st,(1,3,2,4)[:4-i])for i,st in enumerate(L[1:])]
    C,A,F0=left.output
    from v20rfamix_memo import Memo
    memo=Memo(C)
    assert right[-1].output[-1].keys==F0.keys
    assert len(A)==3
    Q0=Mat(cap,1);Q0[0,0]=1
    tr0=order(P.D,F[:6])
    tr1=order(L[1].D,F[6:])
    T,count=components(c)
    print('blocks',c,len(T),sum(map(len,T.values())),round(perf_counter()-tic,2),flush=True)
    V=defaultdict(list)
    BC=C.gens()[-1]**cap
    nblocks=len(T)
    for idx,key in enumerate(tuple(T)):
        rr=T.pop(key)
        W={}
        for (i,e),v in rr.items():
            if not v:continue
            a=tr0(e)
            if a not in W:W[a]=Mat(cap,4)
            assert v.prec>=cap
            for h,p in enumerate(v.coeffs()[:cap]):
                if p:W[a][h,i]+=p
        if not W:continue
        debug=show and idx==0
        X=left(left.collect(W),debug)
        if not X:continue
        def evaluate_right():
            Y=right[0].collect({tr1(key):Q0})
            for op in right:Y=op(Y,debug)
            return Y
        Y=memo(key,evaluate_right,debug)
        for j,(u,p) in X.items():
            for i,(v,q) in Y.items():
                g=(p*q)%BC
                if g:V[j,i].append((tuple(m+n for m,n in zip(u,v)),g))
        if (idx+1)%32==0:
            V=defaultdict(list,{j:[w]for j,w in compress(V,A,C).items()})
            print('core',c,idx+1,nblocks,len(V),round(perf_counter()-tic,2),flush=True)
    memo.close()
    V=compress(V,A,C)
    rows=[]
    for (j,i),(u,p) in V.items():
        for (l,h),q in p.terms():
            rows.append([j,[u[0]+int(l),u[1],u[2]],int(h),i,str(q)])
    data=dict(index=62,color=c,records=count,rows=rows)
    print('save',len(rows),round(perf_counter()-tic,2),flush=True)
    path=target/f'v20endFAred_62_{c}.json'
    path.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')

def evaluate(c,show=False):
    import v20endFAtransport as T
    T.results=target
    if not (target/f'v20endFAred_62_{c}.json').exists():run(c,show)
    return T.integrate(62,c)

if __name__=='__main__':
    import sys
    for c in map(int,sys.argv[1:]):evaluate(c,True)
