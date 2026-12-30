"""Signed y-ray, originally P Q/(1-P Q), after rational compression."""
from v20jetdbl_poly import *
def assemble_y(L,h,W):
    K=Set(L.D)
    y=K.lookup[fkey(ring().gens()[1])]
    q=K.lookup[fkey(ring().gens()[2])]
    A={}
    for (i,j),S in W.items():
        for (r,t),v in S.terms():
            p=list(h);p[y]+=int(r);p[q]+=int(t);a=tuple(p)
            if a not in A:A[a]=Mat(N+1,L.n)
            A[a][i,j]+=v
    L.E=eye(L.dim);L.out=zero(L.dim,1)
    D=L.connection()
    L.outconn=D
    print('before',len(A),L.dim,[(str(pp(f)),M.rank())for f,M in D.items()],flush=True)
    B=forward(A,L,True)
    print('after',len(B),min(i for M in B.values()for i,row in enumerate(M.tolist())if any(row)),flush=True)
    U=Set(D)
    print([(str(pp(f)),min(v),max(v))for f,v in zip(U.keys,zip(*B))],flush=True)
    return B

def main():
    X,C,_=ready()
    L=Stage(X.outconn,(1,2))
    B=assemble_y(L,*load())
    f=[(j,v[-1])for j,v in enumerate(sorted(L.outconn))]
    h=list(map(min,zip(*B)))
    g=[pol(k,2)for k in sorted(L.outconn)]
    W={}
    for key,U in B.items():
        P=prod((q**(j-i)for i,j,q in zip(h,key,g)if i!=j),start=Y.constant(1))
        for i,row in enumerate(U.tolist()):
            for j,v in enumerate(row):
                if v:W[i,j]=W.get((i,j),0)+P*v
    h,W=compress([(h,W)],g)
    print(h,len(W),max(v.degrees()for v in W.values()),min(i for i,j in W))
    def row(v):return [(list(map(int,m)),int(c.p),int(c.q))for m,c in v.terms()]
    path=scratch/'v20jetdbl_p1.json.gz'
    with gzip.open(path,'wt',encoding='utf8')as f:json.dump([h,[(i,j,row(v))for (i,j),v in W.items()]],f)
if __name__=='__main__':main()
