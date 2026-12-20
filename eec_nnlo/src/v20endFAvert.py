"""Sparse rational reduction on the t ray of the harmonic coordinates."""
from v20endFApolered import systems,Mat,Q,results,cap,perf_counter,fkey,ring,pp
from v20rayform import Set,delta0,power,mul,add,plus
from v20stage import split as decompose,deg
from flint import fmpq_mpoly_ctx as Ring
from math import prod,comb
from collections import defaultdict,Counter
from functools import lru_cache
import json

K=Ring.get(('y','b'))
y,b=K.gens()
BC=b**cap
one=K.constant(1)
zero=K.constant(0)
letters=(y,y-1,y+1,y+2,2*y+1)
unit=Q(1),(0,0,0,0,0)
def plus0(g,h):return tuple(a+c for a,c in zip(g,h))
@lru_cache(None)
def monom(q):return prod((a**n for a,n in zip(letters,q)if n),start=one)
def shift(c):return (c*b)%BC if c else c
def shrink(V):
    return {i:c for i,c in V.items()if c}
def merge(A,B,scale=1):
    c,x=A
    d,y=B
    if not y or not scale:return A
    if not x:return (d,y if scale==1 else {i:z*scale for i,z in y.items()})
    u=tuple(min(i,j) for i,j in zip(c,d))
    l=monom(tuple(i-j for i,j in zip(c,u)))
    r=monom(tuple(i-j for i,j in zip(d,u)))*scale
    W=x.copy() if l==1 else {i:p*l for i,p in x.items()}
    for i,z in y.items():W[i]=W.get(i,zero)+z*r
    return u,shrink(W)
def multiply(V,g=None,s=1):
    if g is None:g=unit
    u,P=V
    a,v=g
    a*=s
    return plus0(u,v),(P if a==1 else {i:c*a for i,c in P.items()})
def compress(V):
    u,P=V
    u=list(u)
    for j,a in enumerate(letters):
        while u[j]<0 and P:
            W={}
            for i,v in P.items():
                q,r=divmod(v,a)
                if r:break
                W[i]=q
            if len(W)<len(P):break
            P=W
            u[j]+=1
    return tuple(u),P
empty=(unit[1],{})
def update(D,key,V,scale=1):
    D[key]=merge(D.get(key,empty),V,scale)
def action(V,A,raise_b=True):
    d,P=V
    W=defaultdict(lambda:zero)
    for i,z in P.items():
        t=shift(z)if raise_b else z
        if t:
            for j,m in A[i]:W[j]+=m*t
    return d,shrink(W)
def raised(V):
    return V[0],shrink({i:shift(c)for i,c in V[1].items()})
def inverse(V,A,n,sign=-1):
    G=Y=multiply(V,s=Q(1,n))
    for _ in range(1,cap):
        Y=action(Y,A)
        if not Y[1]:break
        Y=multiply(Y,s=Q(sign,n))
        G=merge(G,Y)
    return G
def sparse(R):
    return [tuple((j,v)for j,v in enumerate(row) if v)for row in R.tolist()]
def tensor(A,B,n,m):
    L=sparse(A) if A is not None else [()]*n
    R=sparse(B) if B is not None else [()]*m
    out=[]
    for i in range(n):
        for j in range(m):
            row=defaultdict(Q)
            for h,w in L[i]:row[h*m+j]+=w
            for h,w in R[j]:row[i*m+h]+=w
            out.append(tuple((k,z)for k,z in row.items() if z))
    return out
def summary(W):
    return (len(W),sum(len(v)for u,v in W.values()),sum(len(p) for u,v in W.values()for p in v.values()))

class Vertical:
    def __init__(self,case,ext,S=None,keys=None):
        if S is None:self.Z,S,keys=systems(case,ext)
        self.case=case
        self.ext=ext
        self.keys=keys
        self.S=S
        (_,A,C),(_,B,E)=S
        n=C.nrows()
        m=E.nrows()
        self.n=n*m
        self.D={k:tensor(A.get(k),B.get(k),n,m) for k in keys}
        self.active=tuple(k for k in keys if deg(k)[4])
        assert str(pp(self.active[0]))=='u'
        self.M=[self.D[k]for k in self.active]
        self.right=tensor(sum((A[k] for k in self.active if k in A),Mat(n,n)),
                        sum((B[k] for k in self.active if k in B),Mat(m,m)),n,m)
        Y=ring().gen(1)
        self.ykeys=tuple(fkey(f)for f in (Y,Y-1,Y+1,Y+2,2*Y+1))
        def factor(p):
            a,P=p.factor()
            u=[0]*5
            for g,l in P:
                if g.leading_coefficient()<0:g=-g;a*=(-1)**int(l)
                u[self.ykeys.index(fkey(g))]+=int(l)
            return a,tuple(u)
        self.pos=[keys.index(k)for k in self.active]
        self.passive=[(keys.index(k),self.ykeys.index(k))for k in keys if not deg(k)[4]]
        F=[decompose(k,4)for k in self.active]
        self.lead=[factor(a)for a,b0 in F]
        self.delta={}
        for i,f in enumerate(F):
            for j,g in enumerate(F):
                if i!=j:
                    den=mul(self.lead[i],self.lead[j])
                    self.delta[i,j]=mul(factor(-delta0(f,g)),power(den,-1))
        self.s=len(F)
        self.baseL=self.s
        self.baseR=self.s+1

    def apart(self,data):
        # Each scalar row starts as P(t,y,b) times powers of monic t roots.
        W={}
        for k,ds,pol in data['rows']:
            if isinstance(pol,dict):
                P=pol
            else:
                T=defaultdict(dict)
                for (i,j,h),c in pol:T[j][i,h]=Q(c)
                P={j:K.from_dict(row)for j,row in T.items()}
            u=[0]*len(unit[1])
            for i,j in self.passive:u[j]=ds[i]
            pref=(Q(1),tuple(u))
            D=[ds[i]for i in self.pos]
            for x,d in zip(self.lead,D):
                if d:pref=mul(pref,power(x,d))
            for i,r in enumerate(D):
                if r>=0:continue
                a=self.delta.get((i,0))
                F=[]
                for h in range(-r):
                    E=empty
                    for j,p in P.items():
                        if j<h or (i==0 and j>h):continue
                        m=power(a,j-h)if j>h else unit
                        E=merge(E,multiply((unit[1],{k:p}),m,comb(j,h)))
                    F.append(E)
                for j,d in enumerate(D):
                    if i==j or not d:continue
                    z=self.delta[i,j]
                    L=[empty]*(-r)
                    for h in range(-r):
                        n=comb(d,h)if d>=0 else (-1)**h*comb(h-d-1,h)
                        if n:
                            m=power(z,d-h)
                            for t in range(-r-h):L[h+t]=merge(L[h+t],multiply(F[t],m,n))
                    F=L
                for j,z in enumerate(F):update(W,(i,r+j),multiply(z,pref))
            d=max(P)+sum(D)
            if d<0:continue
            F=[(unit[1],{k:P.get(max(P)-j,zero)})for j in range(d+1)]
            for j,e in enumerate(D):
                if not j or not e:continue
                z=self.delta[0,j]
                L=[empty]*(d+1)
                for h in range(d+1):
                    n=comb(e,h)if e>=0 else (-1)**h*comb(h-e-1,h)
                    if n:
                        m=power(z,h)
                        for t in range(d+1-h):L[h+t]=merge(L[h+t],multiply(F[t],m,n))
                F=L
            for j,z in enumerate(F):update(W,(0,d-j),multiply(z,pref))
        return {k:compress(v)for k,v in W.items()if v[1]}

    def reduce(self,W,verbose=False):
        # Boundary entries remain independent H0,Hinf until the final y ray.
        out={}
        ends={}
        while True:
            todo=[(i,n)for i,n in W if n!=-1]
            if not todo:break
            i,n=max(todo,key=lambda a:abs(a[1]+1))
            m=n+1
            G=raised(W.pop((i,n)))
            if not G[1]:continue
            G=inverse(G,self.right if m>0 else self.M[i],m)
            if i:update(out,self.baseL,multiply(G,power(self.delta[0,i],m)),-1)
            else:update(ends,(m>0,abs(m),0),G,1 if m>0 else -1)
            for j,M in enumerate(self.M):
                if j==i:continue
                P=action(G,M,False)
                if not P[1]:continue
                if m>0:
                    d=self.delta[j,0]
                    for k in range(m-1):update(W,(0,m-2-k),multiply(P,power(d,k+1)),-1)
                    update(W,(j,-1),multiply(P,power(d,m)),-1)
                else:
                    d=self.delta[i,j]
                    for k in range(-m):update(W,(i,m+k),multiply(P,power(d,-1-k)),-(-1)**k)
                    update(W,(j,-1),multiply(P,power(self.delta[j,i],m)),-1)
            if verbose:print('reduce',i,n,summary(W),flush=True)
        for (i,n),z in W.items():update(out,i,z)
        # Nilpotent logarithms above degree cap cannot enter the output order.
        while ends:
            side,d,r=max(ends,key=lambda a:(a[1],-a[2]))
            G=ends.pop((side,d,r))
            if not G[1]:continue
            M=self.right if side else self.M[0]
            sign=-1 if side else 1
            if not d:
                for _ in range(r):G=action(G,M,True)
                update(out,self.baseR if side else self.baseL,G,sign**r)
                continue
            G=inverse(G,M,d,sign=sign)
            if r<cap-1:update(ends,(side,d,r+1),G,-1)
            for j in range(1,self.s):
                P=action(G,self.M[j])
                for k in range(1,d+1):
                    T=multiply(P,power(self.delta[j,0],k if side else -k))
                    update(ends,(side,d-k,r),T,-1)
        return {k:compress(v)for k,v in out.items()if v[1]}

def run(idx,case,color=4,verbose=False):
    start=perf_counter()
    L=Vertical(case,idx in (62,763))
    D=json.loads((results/f'v20endFApole_{idx}_{case}_{color}.json').read_text(encoding='utf8'))
    assert D['keys']==[str(pp(k))for k in L.keys]
    W=L.apart(D)
    print('apart',idx,case,summary(W),round(perf_counter()-start,2),flush=True)
    H=L.reduce(W,verbose)
    print('done',idx,case,summary(H),round(perf_counter()-start,2),flush=True)
    data=[]
    for i,(u,V)in sorted(H.items()):
        entries=[[k,[[list(map(int,m)),str(v)]for m,v in P.terms()]]for k,P in V.items()]
        data.append([i,u,entries])
    (results/f'v20endFAvert_{idx}_{case}_{color}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    return H

def set_polynomial_ring(ctx,atoms):
    """Set the passive polynomial algebra in a private instance of this module."""
    global K,b,BC,one,zero,letters,unit
    K=ctx
    b=K.gens()[-1]
    BC=b**cap
    one=K.constant(1)
    zero=K.constant(0)
    letters=atoms
    unit=Q(1),(0,)*len(atoms)
    monom.cache_clear()
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):
        for c in [0,1]:run(idx,c)
