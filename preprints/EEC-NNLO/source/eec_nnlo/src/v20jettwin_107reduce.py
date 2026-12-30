"""Sparse fibration on X,h,t. Exact rational arithmetic through b^6."""
from functools import lru_cache
from collections import defaultdict,Counter
from time import perf_counter
import json,gzip,sys
from math import comb
from flint import fmpq as Q,fmpq_mpoly_ctx as Ctx,fmpq_series as Rat,ctx
from v20jettwin_alphabet import angular,diffs,check_flatness
from v20jettwin_reduce import read
from v20input import results

def union(*vectors):
    out=defaultdict(Counter)
    for c,M in vectors:
        for i,row in M.items():
            for j,v in row.items():out[i][j]+=c*v
    return {i:{j:v for j,v in row.items()if v}for i,row in out.items()if any(row.values())}
def push(M,R,D,d):
    n=len(M);out=[defaultdict(Counter)for _ in R]
    for l,T in enumerate(R):
        for k in range(n):
            for i,row in T.items():
                for j,v in row.items():out[l][i+k*d][j+k*d]+=v
    for (i,j),(_,omega)in D.items():
        for l,w in enumerate(omega):
            if not w:continue
            for a,b in ((i,j),(j,i)):
                for r,row in M[b].items():
                    for c,v in row.items():
                        out[l][a*d+r][a*d+c]+=v*w
                        out[l][a*d+r][b*d+c]-=v*w
    return [union((1,m))for m in out]
@lru_cache(None)
def connection():
    path=results/'v20jettwin_107_matrices.json'
    if path.is_file():
        A=json.loads(path.read_text(encoding='utf8'))
        M=[{int(i):{int(j):int(v)for j,v in m.items()}for i,m in q.items()}for q in A]
    else:
        A=angular();check_flatness(A)
        M=[{i:{j:int(x)for j,x in enumerate(row)if x}for i,row in enumerate(a.tolist())}for a in A]
        path.write_text(json.dumps(M,separators=(',',':'))+'\n',encoding='utf-8')
    H=push(M[:7],M[7:],diffs(0),21)
    T=push(H[:6],H[6:],diffs(1),147)
    return M[:7],H[:6],T
def dsum(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(p,c):return tuple(x*c for x in p)

class Level:
    def __init__(self,m,cap=7):
        self.m=m;self.cap=cap
        self.M=connection()[m];self.width=(21,147)[m]
        self.sum=union(*((1,a)for a in self.M))
        self.ring=Ctx.get(('h','t','b')if m==0 else ('t','b'))
        t,b=self.ring.gens()[-2:];self.b=b;self.mod=b**cap
        v=t**2+t+1
        self.atoms=[t,t-1,t+1,v,t**2+1]
        if not m:
            h=self.ring.gen(0)
            self.atoms=[h,h-1,h*t-(1+t)**2,h-1-t,h*t-1-t,h*v-(1+t)**2]+self.atoms
        self.base=(0,)*len(self.atoms)
        self.D={k:(z,self.convert(p))for k,(z,p)in diffs(m).items()}
        self.first=self.ring.constant(1)
    def convert(self,p,sgn=1):
        v=list(p)
        if self.m==0:
            v[6]-=(v[2]+v[4])*sgn
            v[9]-=v[5]*sgn
        return tuple(v)
    def delta(self,i,j):
        if i<j:return self.D[i,j]
        v,w=self.D[j,i];return -v,w
    @lru_cache(maxsize=4096)
    def raised(self,i,j):return self.atoms[i]**j
    def expand(self,P,d,base):
        for i,(k,l)in enumerate(zip(d,base)):
            if k>l:P=P*self.raised(i,k-l)
        return P
    def collect(self,terms,clean=False):
        if not terms:return None
        if len(terms)==1:d,P=terms[0]
        else:
            d=tuple(map(min,zip(*(d for d,P in terms))))
            P=sum((self.expand(A,k,d)for k,A in terms),self.ring.constant(0))
        if not P:return None
        if clean:
            r=list(d)
            for i,a in enumerate(self.atoms):
                while r[i]<0:
                    h,v=divmod(P,a)
                    if v:break
                    P=h;r[i]+=1
            d=tuple(r)
        return d,P
    def component(self,Z):
        V=defaultdict(dict)
        for m,c in Z:V[m[0]][m[1:]]=c
        return {i:self.ring.from_dict(v)for i,v in V.items()}
    def apart(self,p,Z):
        P=self.component(Z)
        degree=max(P);n=len(self.M)
        base=self.convert(p[n:])
        exp=p[:n]
        assert max(exp)<=0
        # Local Taylor expansion of the numerator followed by powers of
        # the distances to the other marked points.
        for i,k in enumerate(exp):
            if not k:continue
            if i:c,d=self.delta(i,0)
            else:c,d=0,self.base
            H=[]
            for j in range(-k):
                H.append(self.collect([(dsum(base,scale(d,a-j)),w*(comb(a,j)*c**(a-j)))
                          for a,w in P.items()if a>=j and (i or a==j)]))
            for u,y in enumerate(exp):
                if u==i or not y:continue
                c,d=self.delta(i,u)
                h=[]
                for j in range(-k):
                    terms=[]
                    for l in range(j+1):
                        if H[j-l] is None:continue
                        r,v=H[j-l]
                        z=comb(-y+l-1,l)*(-1)**l*c**(l-y)
                        terms.append((dsum(r,scale(d,y-l)),z*v))
                    h.append(self.collect(terms))
                H=h
            for j,w in enumerate(H):
                if w is not None:yield i,k+j,w
        deg=degree+sum(exp)
        if deg>=0:
            W=[(base,P.get(degree-j))if degree-j in P else None for j in range(deg+1)]
            for u,y in enumerate(exp):
                if not u or not y:continue
                c,d=self.delta(0,u)
                h=[]
                for j in range(deg+1):
                    terms=[]
                    for l in range(j+1):
                        if W[j-l] is None:continue
                        r,v=W[j-l]
                        terms.append((dsum(r,scale(d,l)),comb(-y+l-1,l)*(-c)**l*v))
                    h.append(self.collect(terms))
                W=h
            for j,w in enumerate(W):
                if w is not None:yield 0,deg-j,w
    def act(self,C,M):
        W={}
        for i,u in C.items():
            for j,k in M.get(i,{}).items():
                v=u if k==1 else -u if k==-1 else u*k
                W[j]=W[j]+v if j in W else v
        return {j:v for j,v in W.items()if v}
    def ibp(self,C,root,n):
        P=self.M[root]if n<0 else self.sum
        W={};factor=self.b*Q(-1,n+1)
        for k in range(1,self.cap):
            if k>1:C=self.act(C,P)
            C={j:(v*factor)%self.mod for j,v in C.items()}
            C={j:v for j,v in C.items()if v}
            if not C:break
            for j,v in C.items():W[j]=W[j]+v if j in W else v
        return W
    def run(self,rows):
        data=defaultdict(lambda:defaultdict(list))
        for i,p,z in rows:
            for j,n,v in self.apart(p,z):data[j,n][i].append(v)
        # Include any intermediate powers that have not appeared yet.
        tasks=sorted({(j,k)for j,n in data for k in (range(n,-1)if n<-1 else range(n+1))},
                     key=lambda k:-k[1]if k[1]>=0 else 100+k[1])
        for j,n in tasks:
            D={k:self.collect(d)for k,d in data.pop((j,n),{}).items()}
            D={k:t for k,t in D.items()if t}
            if not D:continue
            base=tuple(map(min,zip(*(d for d,v in D.values()))))
            C={k:self.expand(P,d,base)for k,(d,P)in D.items()}
            W=self.ibp(C,j,n)
            for i,M in enumerate(self.M):
                if i==j:continue
                A=self.act(W,M)
                if not A:continue
                c,d=self.delta(j,i)
                if n<-1:
                    # z^(n+1)/(z+c): local terms through z^-1 and the
                    # simple pole at the other point.
                    pairs=[(j,n+1+l,-1-l,(-1)**l*c**(1+l))for l in range(-n-1)]
                    pairs.append((i,-1,n+1,(-c)**(-n-1)))
                else:
                    pairs=[(j,l,n-l,(-c)**(n-l))for l in range(n)]
                    pairs.append((i,-1,n+1,(-c)**(n+1)))
                for u,l,t,a in pairs:
                    e=dsum(base,scale(d,t))
                    for k,v in A.items():data[u,l][k].append((e,v if a==1 else -v))
        for (i,n),T in data.items():
            assert n==-1
            for j,L in T.items():
                T0=self.collect(L,clean=True)
                if T0:
                    d,P=T0;k=tuple(min(0,x)for x in d)
                    yield i*self.width+j,self.convert(k,-1),self.expand(P,d,k)

def stage(index,ci):
    tic=perf_counter()
    for m in range(2):
        H=Level(m)
        if m==0:inputs=[(l,p,z)for (c,g,l),p,z in read(index)if c==ci]
        else:inputs=[(l,p,[(tuple(map(int,i)),v)for i,v in z.terms()])for l,p,z in outputs]
        print('start',ci,m,len(inputs),round(perf_counter()-tic,2),flush=True)
        outputs=list(H.run(inputs))
        print('finish',ci,m,len(outputs),sum(len(z)for l,p,z in outputs),round(perf_counter()-tic,2),flush=True)
        print('low',list(map(min,zip(*(p for l,p,z in outputs)))),'deg',list(map(max,zip(*(z.degrees()for l,p,z in outputs)))),flush=True)
    with gzip.open(results/f'v20jettwin_107_t{ci}.jsonl.gz','wt',encoding='utf8')as f:
        for i,p,z in outputs:
            f.write(json.dumps([i,p,[[list(map(int,d)),str(v)]for d,v in z.terms()]],separators=(',',':'))+'\n')
if __name__=='__main__':
    for j in sys.argv[1:]or ('0','1','2'):stage(107,int(j))
