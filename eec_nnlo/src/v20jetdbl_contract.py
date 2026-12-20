"""Contract the scalar functional against the seven-letter terminal connection.
The indices in the output refer to the polynomial dlog forms in alphabet().
"""
from v20jetdbl_sboundary import load1,scratch,N,Q,gzip,json
from math import lcm
from collections import defaultdict,Counter
import numpy as np
from scipy.sparse import csr_matrix
from flint import fmpz_mat
from itertools import product
def path(k):
    return (scratch.parent/'results' if k=='words'else scratch)/f'v20jetdbl_{k}.json.gz'
def read(k):
    with gzip.open(path(k),'rt')as f:return json.load(f)
def alphabet():return ['r','r - 1','r + 1','2*r + 1','r^2 + 1','r^2 - r - 1','r^2 + r + 1']
def build():
    L=read('mats')
    assert [k for k,d in L]==alphabet()
    mats=[]
    for k,S in L:
        W=np.zeros((720,720),dtype=np.int64)
        for i,row in enumerate(S):
            for j,n,d in row:
                assert 18%d==0
                W[i,j]=n*(18//d)
        mats.append(csr_matrix(W))
    H,V=load1();assert H==(-5,-1,-2,0,0,0,0)
    A={}
    for i in range(1,7):
        W=np.zeros((10,720),dtype=np.int64)
        D=lcm(*(int(c.q)for (k,j),P in V.items()if i==k for m,c in P.terms()))
        for (k,j),P in V.items():
            if i!=k:continue
            for (yp,t),v in P.terms():
                assert not yp and t<10
                W[int(t),j]=int(v*D)
        A[i]=W,D
    S=read('endpoint')
    B={}
    for k,V in enumerate(S[:6]):
        D=lcm(*(d for row in V for m,n,d in row))
        W=sorted({tuple(m)for row in V for m,n,d in row})
        G=np.zeros((720,len(W)),dtype=np.int64)
        for j,row in enumerate(V):
            for m,n,d in row:G[j,W.index(tuple(m))]=n*(D//d)
        B[k]=G,D,W
    return mats,A,B

def big(H):return int(np.abs(H).max())
def act(U,M):
    assert big(U)*int(np.abs(M).sum(axis=1).max())<2**63
    return M@U
def matrix(H,G):
    if big(H)*big(G)*720<2**63:return (H@G).tolist()
    return (fmpz_mat(H.tolist())*fmpz_mat(G.tolist())).tolist()
def contract():
    mats,A,B=build()
    out=defaultdict(lambda:defaultdict(Q))
    for i,(U,d)in A.items():
        H=U
        for l in range((6-i)//2+1):
            if l:H=np.vstack([act(H.T,M.T).T for M in mats])
            for j,(V,f,keys)in B.items():
                if i+j+l*2>6:continue
                G=V
                for m in range(l+2):
                    if m:G=np.hstack([act(G,M)for M in mats])
                    if m<l or i+j+l+m>6:continue
                    W=matrix(H,G)
                    for r,row in enumerate(W):
                        for c,v in enumerate(row):
                            if not v:continue
                            def letters(a,k):
                                for _ in range(k):
                                    a,x=divmod(a,7);yield x
                            word=tuple(letters(r//10,l))+tuple(letters(c//len(keys),m))[::-1]
                            k=i+j+l+m
                            out[k,word,keys[c%len(keys)]][r%10]+=Q(int(v),d*f*(18**(l+m)))
        print('completed',i,len(out),flush=True)
    packed=[]
    for (k,w,p),row in out.items():
        q=[(j,int(c.p),int(c.q))for j,c in row.items()if c]
        if q:packed.append((k,w,p,q))
    print('distribution',Counter((k,len(w))for k,w,p,q in packed))
    print('letters',Counter(t for k,w,p,q in packed for t in w))
    with gzip.open(path('words'),'wt',encoding='utf8')as f:json.dump(packed,f)
if __name__=='__main__':contract()
