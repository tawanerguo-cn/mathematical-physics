"""Resolved physical Mellin face; retain k^2 small chart and complete eikonal simplex."""
from v20rvjet_scalar import get,Q,results
from v20sector import Pull,bits
from v20fan import rays
from v16geom import supp
import numpy as np
from itertools import combinations
from collections import defaultdict,Counter
from flint import fmpq_mpoly_ctx as Ctx
from functools import lru_cache
import json,time,sys
perm=((0,1,2),(1,0,2),(0,2,1))
pairs=((0,1),(0,2),(1,2))
@lru_cache(None)
def chart(N,order):
    m=sum(t<8 for t in N)
    C=Ctx.get(tuple('xyt')+tuple('a'+str(j)for j in range(m-1))+('z',))
    X,Y,t,*u,z=C.gens()
    one=C.constant(1)
    a=[one,*u]
    x=[None]*3
    for i,h in zip(order,(X,Y,one)):x[i]=h
    edge=[]
    for i,j in pairs:edge.append(x[i]*x[j]*(t if order[1] not in (i,j)else z if order[0] not in (i,j)else 1))
    def inv(B):
        return sum((s for (i,j),s in zip(pairs,edge)if B>>i&1 and B>>j&1),0*X)
    G=sum((a[i]*a[j]*inv(N[i]^N[j])for i,j in combinations(range(m),2)),0*X)
    H=sum(a)
    L=[sum((a[i]*x[j]for i in range(m)for j in range(3)if (w^N[i])>>j&1),0*X)for w in N[m:]]
    F=sum(edge)
    P=[sum(x),*[sum(x)-h for h in x],F,G,H,*L,1+t]
    B=np.array([[int(j) for j in next(iter(q.terms()))[0][:-1]] for q in [*x,*edge]])
    V=rays(P)
    V=np.array(V,dtype=np.int64)
    M=np.stack([(V@np.array(supp(g)).T).min(1)for g in P],axis=1)
    C=Pull(V,P)
    y=C.matrix()
    y=y[(V[y,2]>=0).all(1)]
    slope=V@np.array([2,2,1]+[0]*(m-1))-8*M[:,0]+M[:,5]-2*M[:,6]
    return P,B,V,M,y,slope

def rows(c='FFF'):
    D=defaultdict(list)
    for color,N,key,poly in get([c]):
        vals=poly(type(poly)([4,2])).coeffs()
        val=next(j for j,v in enumerate(vals)if v)
        u,k,v,w,A,l,e=key
        D[N].append(([u,k,v,w,A,l,e],int(A<=0)-val,poly))
    return D
def powers(T):
    m=len(T[0][0][5])
    X=np.array([[*v,*u]for (u,k,v,w,A,l,e),g,z in T])
    U=np.array([[2,2,1]+[1+x for x in l[1:]]for (u,k,v,w,A,l,e),g,z in T])
    W=np.array([[-5,*[-a for a in w],-k,-A,-m-sum(l)+2*A+len(e)+sum(e),*[-1-a for a in e],0]for (u,k,v,w,A,l,e),g,z in T])
    d=np.array([g for _,g,z in T])
    return X,U,W,d
def profile(c='FFF'):
    D=rows(c); st=time.time();all_=Counter()
    for N,T in sorted(D.items(),key=lambda q:len(q[0])):
        X,U,W,d=powers(T)
        for order in perm:
            P,B,V,M,y,slope=chart(N,order)
            R=(X@B+U)@V.T+W@M.T
            Z=(R<=0).astype(np.int8)
            for i in range(3):
                L=R+((B[i]+B[(i+1)%3])@V.T)
                J=(L<=0).astype(np.int8)
                for k,q in enumerate(y):
                    pp=J[:,q].sum(1)+d
                    ip=np.flatnonzero(pp>=4)
                    if not len(ip):continue
                    for u in ip:
                        f=q[L[u,q]<=0]
                        neg=min(L[u,f]);rad=np.any(V[f,2]>0)
                        bad=np.any(slope[f]==3*V[f,2]*int({i,(i+1)%3}=={order[0],order[2]}))
                        all_[int(pp[u]),int(neg),bool(rad),bool(bad)]+=1
            print(N,order,len(V),len(y),round(time.time()-st,1),flush=True)
    print(all_,flush=True)
if __name__=='__main__':profile(sys.argv[1]if len(sys.argv)>1 else 'FFF')
