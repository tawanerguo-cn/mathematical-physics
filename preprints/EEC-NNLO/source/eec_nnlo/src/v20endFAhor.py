"""Last ray. Keep independent transverse endpoint constants throughout IBP."""
from v20endFAvert import *
from v20stage import split as decompose
from math import prod
def matrixadd(mats,n):
    rows=[defaultdict(Q) for _ in range(n)]
    for M,h in mats:
        if not h:continue
        for row,v in zip(rows,M):
            for j,c in v:row[j]+=c*h
    return [tuple((i,c)for i,c in row.items()if c)for row in rows]
def transcript(P):
    return tuple((int(j),str(v))for j,v in P.items())
class Horizontal(Vertical):
    def __init__(self,L):
        self.L=L
        d=L.n
        self.n=n=(L.s+2)*d
        self.case=L.case
        self.ext=L.ext
        A={}
        for i in range(len(L.ykeys)):
            G={}
            for a,k in enumerate(L.active):
                z=L.leading(i,a) if hasattr(L,'leading') else L.lead[a][1][i]
                if z:G[a]=z
            h=L.D.get(L.ykeys[i])
            W=[(L.M[k],v) for k,v in G.items()]
            if h:W.append((h,1))
            Y=matrixadd(W,d)
            D=[defaultdict(Q)for j in range(n)]
            def block(row,col,M,s):
                if not s:return
                for u,Z in enumerate(M):
                    V=D[row*d+u]
                    for j,c in Z:V[col*d+j]+=c*s
            for j in range(L.s+2):block(j,j,Y,1)
            I=[((i,Q(1)),)for i in range(d)]
            for j in range(L.s):
                if j:
                    m=L.delta[j,0][1][i]
                    block(j,L.baseL,I,-m)
                    block(L.baseL,L.baseL,L.M[j],m)
                for k in range(L.s):
                    if j==k:continue
                    m=L.delta[j,k][1][i]
                    block(j,j,L.M[k],m)
                    block(j,k,L.M[k],-m)
            if any(any(r.values())for r in D):
                A[i]=[tuple((u,v)for u,v in r.items()if v)for r in D]
        self.ids=list(A)
        self.M=list(A.values())
        self.right=matrixadd([(p,1)for p in self.M],n)
        self.s=len(self.M)
        self.baseL=self.s
        self.baseR=self.s+1
        self.roots=[Q(0),Q(1),Q(-1),Q(-2),Q(-1,2)]
        self.delta={(i,j):(self.roots[a]-self.roots[c],unit[1])
                    for i,a in enumerate(self.ids)for j,c in enumerate(self.ids)if i!=j}
        self.pos=tuple(range(self.s))
        self.keys=tuple(L.ykeys[i]for i in self.ids)
        self.passive=[]
        self.lead=[(Q(2),unit[1])if j==4 else unit for j in self.ids]

    def input(self,data):
        T=[]
        d=self.L.n
        for j,u,R in data:
            u=tuple(u)+(0,)*(5-len(u))
            assert all(k in self.ids or not p for k,p in enumerate(u))
            ex=[u[i]for i in self.ids]
            for i,P in R:
                T.append((j*d+i,ex,[((0,m,k),c)for (m,k),c in P]))
        return {'rows':T}
def coefs(H):
    W=[]
    for i,(d,V)in sorted(H.items()):
        assert not any(d)
        for j,P in V.items():
            for (m,n),p in P.terms():
                assert not m
                W.append([i,j,int(n),str(p)])
    return sorted(W)
def runh(idx,case,color=4,show=False):
    tic=perf_counter()
    X=Horizontal(Vertical(case,idx in (62,763)))
    print('built',idx,case,X.n,X.ids,round(perf_counter()-tic,2),flush=True)
    data=json.loads((results/f'v20endFAvert_{idx}_{case}_{color}.json').read_text(encoding='utf8'))
    W=X.apart(X.input(data))
    print('apart',summary(W),round(perf_counter()-tic,2),flush=True)
    H=X.reduce(W,show)
    R=coefs(H)
    print('done',summary(H),sorted(Counter((i,n)for i,j,n,v in R).items())[:15],
          'lowest',min(n for i,j,n,v in R),round(perf_counter()-tic,2),flush=True)
    (results/f'v20endFAhor_{idx}_{case}_{color}.json').write_text(json.dumps(R,separators=(',',':'))+'\n',encoding='utf8')
    return R
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):
        for c in (0,1):runh(idx,c)
