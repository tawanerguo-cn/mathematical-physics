"""Last half-line integration on the rational letters 0,-1,1 with true endpoint constants."""
from collections import defaultdict
from functools import lru_cache
import sympy as s
from flint import fmpq as Q,fmpq_mat as Mat
from v20rvjet_push import P,ident
from v20jpent_seed import terminal,split,clean,column
from v20jric_rend import recombine
roots=(Q(0),Q(-1),Q(1),Q(-1,2))
@lru_cache(None)
def partial(p):
    neg=[i for i,v in enumerate(p)if v<0]
    pos=[i for i,v in enumerate(p)if v>0]
    if len(neg)+len(pos)<=1 and (not pos or pos[0]==0):
        k=neg[0]if neg else 0
        return {(k,p[k]):Q(1)}
    out=defaultdict(Q)
    def recur(v,z=1):
        for k,a in partial(tuple(v)).items():out[k]+=a*z
    t=list(p)
    if len(neg)>1:
        i,j=neg[:2];d=Q(1)/(roots[i]-roots[j])
        t[j]+=1;recur(t,d)
        t[i]+=1;t[j]-=1;recur(t,-d)
    else:
        i=neg[0]if neg else 0
        j=next(m for m in pos if m!=i)
        t[j]-=1
        recur(t,roots[i]-roots[j]);t[i]+=1;recur(t)
    return {k:v for k,v in out.items()if v}
def plus(D,H,c=1):
    for a,v in H.items():
        if v:D[a]+=v*c
def apply(D,M,H,c=1):
    for a,v in H.items():
        if v:D[a]+=(M*v)*c
class Integrals:
    def __init__(self,G,Y):
        if any(str(P[k])=='2*a + 1'for k in G[-1].next):
            from v20jpent_te0 import terminal0
            poles,W,left,right=terminal0(G,Y)
        else:poles,W,left,right=terminal(G,Y)
        self.n=G[-1].d
        self.cap=len(left)-1
        self.zero=Mat(self.n,self.n)
        self.M=[self.zero]*4
        self.left,self.right=map(lambda z:tuple(map(split,z)),(left,right))
        self.names={'a':0,'a + 1':1,'a - 1':2,'2*a + 1':3}
        self.W={}
        for pol,V in zip(poles,W):
            i=self.names[str(pol)]
            self.W[i]=tuple(map(split,V))
            self.M[i]=G[-1].next[ident(pol)]
        self.sum=sum(self.M,self.zero)
    @lru_cache(None)
    def edge(self,inf,n):
        if n==0:return self.right if inf else self.left
        A=-self.sum if inf else self.M[0]
        T=[column(self.n)for _ in range(self.cap+1)]
        for k in range(1,len(T)):
            temp=column(self.n)
            apply(temp,A,T[k-1])
            for j in range(1,4):
                for m in range(n):
                    apply(temp,self.M[j],self.edge(inf,m)[k-1],-roots[j]**((n-m)if inf else (m-n)))
            plus(T[k],temp,Q(1,n))
        return tuple(map(clean,T))
    @lru_cache(None)
    def moment(self,i,n):
        if n==-1:return self.W[i]
        assert n<0 or i==0
        T=[column(self.n)for _ in range(self.cap+1)]
        for k in range(1,len(T)):
            temp=column(self.n)
            if n>=0:plus(temp,self.edge(True,n+1)[k-1])
            elif i==0:plus(temp,self.edge(False,-n-1)[k-1],-1)
            else:plus(temp,self.left[k-1],-(-roots[i])**(n+1))
            for j,M in enumerate(self.M):
                if not M:continue
                p=[0]*4;p[i]+=n+1;p[j]-=1
                for (l,m),v in partial(tuple(p)).items():
                    w=T if (l,m)==(i,n)else self.moment(l,m)
                    apply(temp,M,w[k-1],-v)
            plus(T[k],temp,Q(1,n+1))
        return tuple(map(clean,T))
    def contract(self,T):
        table=defaultdict(lambda:Mat(8,self.n))
        for (powers,k),v in T.items():
            p=[0]*4
            pref=Q(1)
            for ix,n in powers:
                if n:
                    z=self.names[str(P[ix])]
                    p[z]+=n
                    if z==3:pref*=Q(2)**n
            for ij,g in partial(tuple(p)).items():
                for h,x in enumerate(v.coeffs()):
                    if x and h<8:table[ij][h,k]+=x*g*pref
        out=[[]for k in range(8)]
        for (i,j),U in table.items():
            if not U:continue
            vals=self.moment(i,j)
            assert self.cap==7 or not any(U[0,k]for k in range(self.n)),('seventh weight',i,j)
            for m,V in enumerate(vals):
                for c,w in V.items():
                    q=U*w
                    for k in range(8-m):
                        if q[k,0]:out[m+k].append(c*s.Rational(str(q[k,0])))
        return {j-6:s.expand(s.Add(*row))for j,row in enumerate(out)}
def final(G,T,Y=None):
    I=Integrals(G,Y)
    return I.contract(T)


