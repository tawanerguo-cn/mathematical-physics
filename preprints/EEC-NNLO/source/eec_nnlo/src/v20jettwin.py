"""Two transverse triangles in K3q;4.  Projective Schwinger kernels."""
from v20jetr import *
from v20fan import rays
from v20sector import Pull
from flint import fmpz_mat
import numpy as np

def table():
    out=defaultdict(list)
    for idx,(I,J,P) in enumerate(series()):
        if I!=[13,14]:continue
        for c,b,X,D,num,den in P:
            O=[]
            for p in orbits4:
                im=[ang.index(tuple(sorted((p[i],p[j])))) for i,j in ang]
                d=tuple(D[i]for i in im)
                j=tuple(sorted(sum(1<<i for i in range(4)if m>>p[i]&1) for m in J))
                blocks=tuple(i for i,v in enumerate(d)if v<0)
                O.append((blocks,j,d,tuple(X[i]for i in p)))
            blocks,j,d,x=min(O)
            out[blocks].append((idx,j,d,x,c,b,Q(num,den)))
    return out

def common(blocks):
    R=ring();x,y,r,s,t=R.gens()[:5]
    ids=[0,1,2,4]+[i+7 for i in blocks]
    C=Ctx.get(tuple('v'+str(j)for j in range(len(ids))))
    proj=[C.gen(ids.index(j))if j in ids else C.constant(1)for j in range(12)]
    U,F,_=make([13,14],blocks)
    S=[v.compose(*proj)for v in (U,F,x+y+r+s,x+r+s,y+r+s)]
    derivatives={}
    for i in range(5):
        if i not in blocks:
            u,f,_=make([13,14],blocks+(i,))
            derivatives[i]=[v.derivative(7+i).compose(*proj)for v in (u,f)]
    # S=(U,F,sum,x+r+s,y+r+s)
    return S,derivatives

def collect(blocks,rows):
    S,diff=common(blocks);U,F,M,H,L=S
    C=U.context()
    x,y,r,t=C.gens()[:4]
    terms=defaultdict(Counter)
    @lru_cache(None)
    def weight(d,J):
        a=3+sum(d)
        assert a in (1,2)
        B=(H if 13 not in J else 1)*(L if 14 not in J else 1)
        if any(k>0 for k in d):
            assert a==2 and sum(k for k in d if k>0)==1
            u,f=diff[d.index(1)]
            return [U*f*B,(3*u*F-2*U*f)*B]
        if a==2:return [U*F*B]
        return [U**2*B,-2*U**2*B]
    for idx,J,d,X,c,b,v in rows:
        # Base dlog exponents x,y,r,t,edge parameters; s=x3 fixed to one.
        a=3+sum(d)
        W=[3+X[0]+a-3,3+X[1]+a-3,1+X[2],1]+[-d[i] for i in blocks]
        for (i,j),k in zip(ang,d):
            if i!=3:W[i]-=k
            if j!=3:W[j]-=k
        terms[(idx,c,tuple(W),d,J)][b]+=v
    raw=defaultdict(Counter)
    for (idx,c,W,d,J),T in terms.items():
        for shift,N in enumerate(weight(d,J)):
            if not N:continue
            for m,q in N.terms():
                key=tuple(v+int(l)for v,l in zip(W,m))
                for b,v in T.items():raw[idx,c,b+shift][key]+=v*q
    return S,{k:{m:a for m,a in P.items()if a} for k,P in raw.items()if any(P.values())}

def data(blocks,rows):
    S,N=collect(blocks,rows)
    C=Ctx.get(tuple('d'+str(i)for i in range(len(blocks)+5)))
    S0=[p.compose(*C.gens()[:-1])for p in S]
    V=rays(S0)
    G=Pull(V,S0).matrix()
    B=np.stack([np.min(V@np.array(list(P.monoms()),np.int64).T,axis=1)for P in S],axis=1)
    shifts=B@np.array([1,2,5,1,1])
    slopes=V@np.array([4,4,1,0]+[0]*len(blocks))-B@np.array([3,-2,8,0,0])
    A=np.array(sorted(set.union(*(set(v)for v in N.values()))),dtype=np.int64)
    low=np.min(V@A.T,axis=1)-shifts
    return S,N,V,G,B,shifts,slopes,low

if __name__=='__main__':
    for blocks,rows in table().items():
        S,N,V,G,B,M,L,E=data(blocks,rows)
        print(blocks,len(rows),len(V),len(G),len(N),sum(map(len,N.values())),Counter(zip(E.tolist(),L.tolist())),Counter(np.sum(E[G]<=0,axis=1).tolist()))
        for i in np.flatnonzero(E<0):print('power',E[i],V[i],L[i])
