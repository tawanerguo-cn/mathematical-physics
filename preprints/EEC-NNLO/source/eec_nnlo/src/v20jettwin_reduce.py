"""Simple-pole reduction of the x,r,q system, including the apparent
collision at r=q.  x has range (0,infinity); r and q are in (0,1).
"""
import json,gzip
from collections import defaultdict
from itertools import combinations,product
from math import comb
from time import perf_counter
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx,fmpq as Q,fmpq_series as Rat,ctx
from v20jettwin_conn import systems,DX,DR,DQ
from v20jetsquare_reduce import Reduction,mat
from v20jettwin_rational import cancel
from v20input import results

D=(DX,DR,DQ)
length=(7,3,0)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def times(a,n):return tuple(i*n for i in a)
def diff(m,i,j):
    if i<j:return D[m][i,j]
    v,w=D[m][j,i];return -v,w
def signed(c,p):return Q(c)**p
@lru_cache(None)
def apart(m,key):
    # Partial fraction at all finite roots plus the expansion at infinity.
    z=(0,)*length[m];out=defaultdict(Q)
    a=key[0]
    roots=[(i,-n) for i,n in enumerate(key)if n<0]
    pos=[(i,n) for i,n in enumerate(key)if n>0]
    for i,k in roots:
        R={(0,z):Q(1)}
        for j,t in enumerate(key):
            if i==j or not t:continue
            c,w=diff(m,i,j)
            S=defaultdict(Q)
            for n in range(k if t<0 else min(k,t+1)):
                b=(comb(t,n)if t>=0 else (-1)**n*comb(n-t-1,n))*signed(c,t-n)
                shift=times(w,t-n)
                for (l,p),v in R.items():
                    if n+l<k:S[n+l,add(shift,p)]+=b*v
            R=S
        for (l,p),v in R.items():out[i,l-k,p]+=v
    k=sum(key)
    if k>=0:
        R={(0,z):Q(1)}
        for j,t in enumerate(key):
            if j==0 or not t:continue
            c,w=diff(m,0,j)
            S=defaultdict(Q)
            for n in range(k+1 if t<0 else min(k,t)+1):
                b=(comb(t,n)if t>=0 else (-1)**n*comb(n-t-1,n))*signed(c,n)
                shift=times(w,n)
                for (l,p),v in R.items():
                    if n+l<=k:S[n+l,add(shift,p)]+=b*v
            R=S
        for (l,p),v in R.items():out[0,k-l,p]+=v
    return {k:v for k,v in out.items()if v}

def canonical(m,data,R):
    # In r the fourth root is 1/q. Convert it to qr-1 to clear powers.
    C=Ctx.get(('r','q','b')if m==1 else ('q','b'))
    if m==1:
        r,q,b=C.gens();atoms=[r,r-1,r-q,r*q-1,q,q-1,q+1]
        mid=(0,4)
    else:
        q,b=C.gens();atoms=[q,q-1,q+1];mid=(0,)
    rows={}
    for d,v in data.items():
        if not R.nonzero(v):continue
        p=list(d)
        if m==1:p[4]-=p[3]
        rows[tuple(p)]=v
    if not rows:return None,None
    base=[min(0,min(t)) for t in zip(*rows)]
    parts=defaultdict(dict)
    for p,v in rows.items():
        u=tuple(k-l for k,l in zip(p,base))
        a=tuple(u[i] for i in mid)
        D=parts[tuple(0 if i in mid else q for i,q in enumerate(u))]
        for j,c in enumerate(v.coeffs()):
            if c:D[a+(j,)]=c
    P=C.constant(0)
    for d,n in parts.items():
        u=C.from_dict(n)
        for a,p in zip(atoms,d):
            if p:u*=a**p
        P+=u
    if not P:return None,None
    for i,a in enumerate(atoms):P,base[i]=cancel(P,base[i],a)
    if m==1:base[4]+=base[3]
    return base,P

def read(index):
    with gzip.open(results/f'v20jettwin_{index}_angular.jsonl.gz','rt',encoding='utf-8')as f:
        for line in f:
            c,g,l,P,z=json.loads(line)
            yield (c,g,l),P,[(tuple(k),Q(v))for k,v in z]

class Reduce(Reduction):
    def __init__(self,cap=6,idx=105):
        super().__init__(cap)
        if idx==105:X,R,A,V=systems()
        else:
            from v20jettwin_beam import systems as extended
            X,R,V=extended()
        self.width=X[0].rows
        self.Y=[[mat(a)for a in M]for M in (X,R,V)]
    @lru_cache(None)
    def rec(self,mode,i,n,k):
        if n==-1:return {(i,k,(0,)*length[mode]):self.one}
        out=defaultdict(self.zero)
        for j,l,coef in self.partial(mode,i,n)[k]:
            p=[0]*len(self.Y[mode]);p[i]=n+1;p[j]-=1
            for (m,deg,r),w in apart(mode,tuple(p)).items():
                if m==i and deg==n:
                    assert n>=0 and w==1 and not any(r)
                    continue
                for (h,b,v),z in self.rec(mode,m,deg,l).items():
                    out[h,b,add(r,v)]+=z*coef*w
        return {key:t for key,t in out.items()if self.nonzero(t)}
    def process(self,m,rows):
        size=self.Y[m][0].nrows()
        out=defaultdict(lambda:defaultdict(self.zero))
        for (c,g,k),base,Z in rows:
            if m==2:k+=36*g;g=0
            n=len(self.Y[m])
            T=defaultdict(self.zero)
            for tup,v in Z:
                j=tup[-1];powers=tup[:-1]
                p=list(base)
                for i,t in zip(((0,5,9),(0,4),(0,))[m],powers):p[i]+=int(t)
                T[tuple(p)]+=Rat([0]*int(j)+[v],prec=self.cap)
            stage=defaultdict(self.zero)
            for key,v in T.items():
                for (i,p,t),w in apart(m,key[:n]).items():
                    stage[i,p,add(key[n:],t)]+=v*w
            for (i,p,t),v in stage.items():
                if not self.nonzero(v):continue
                for (h,l,u),w in self.rec(m,i,p,k).items():out[c,g,h*size+l][add(u,t)]+=w*v
        return out
    def pack_level(self,m,P):
        out=[]
        for key,d in P.items():
            base,z=canonical(m,d,self)
            if base is not None:out.append((key,base,[(tuple(map(int,j)),v)for j,v in z.terms()]))
        return out
    def project(self,H):
        test=defaultdict(lambda:defaultdict(self.zero));K=defaultdict(lambda:defaultdict(self.zero))
        for (c,g,k),d in H.items():
            width=self.width
            if k<10*width:
                K[c,g,k]=d
                continue
            j,l=divmod(k-10*width,5*width)
            i,a=divmod(l,width)
            if i==1+2*j:K[c,g,10*width+width*j+a]=d
            for u,v in d.items():test[c,g,j,i if i not in (1+2*j,2+2*j)else -1,a][u]+=v
        for key,d in test.items():
            base,z=canonical(2,d,self)
            assert base is None,(key,base,str(z)[:70])
        return K

def run(index=105,cap=6):
    started=perf_counter()
    R=Reduce(cap,index);size=R.Y[-1][0].nrows()
    table=[]
    for c in sorted({key[0]for key,v,z in read(index)}):
        rows=[v for v in read(index)if v[0][0]==c]
        for m in range(3):
            H=R.process(m,rows)
            print('stage',m,c,len(H),sum(map(len,H.values())),round(perf_counter()-started,3),flush=True)
            if m==1:H=R.project(H)
            if m<2:
                rows=R.pack_level(m+1,H)
                print('pack',len(rows),sum(len(v[2])for v in rows),round(perf_counter()-started,3),flush=True)
            else:
                for (a,g,k),T in sorted(H.items()):
                    assert g==0 and set(T)=={()}
                    v=T[()]
                    if R.nonzero(v):table.append([c,k//size,k%size,list(map(str,v.coeffs()))])
    (results/f'v20jettwin_{index}_rows.json').write_text(json.dumps(dict(cap=cap,rows=table),separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':
    import sys
    if sys.argv[1:]:run(int(sys.argv[1]),7)
    else:run()
