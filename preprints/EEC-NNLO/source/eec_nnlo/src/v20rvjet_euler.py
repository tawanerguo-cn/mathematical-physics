"""Euler reduction with moving roots and an optional one-sided finite boundary."""
from v20rvjet_push import *
from v20rvjet_aweight import cv,Series,R,b,NQ
from math import comb,prod
from v20rvjet_ibp import addterm
import time
def pack(T,shift):
    out={}
    for L,k,c0 in T:
        p=()
        for F,w in L:
            if not w:continue
            u,v=factor(F)
            p=monadd(p,monscale(v,w))
            if u!=1:c0*=u**w
        addterm(out,(p,k),cv(c0*b**(shift-3)))
    return {k:v for k,v in out.items()if v.length()}
def shape(T):
    return len(T),min((v.valuation()for v in T.values()if v.length()),default=-1)
class Euler:
    def __init__(self,P0):
        self.E=P0
        self.M=P0.M
        self.n=P0.n
        self.total=sum(P0.M,Mat(P0.n,P0.n))
    @lru_cache(None)
    def partial(self,t):
        # Taylor coefficients at each pole avoid spurious resultants of unrelated roots.
        Z={}
        for i,n in enumerate(t):
            if n>=0:continue
            W=self.expand_at(i,t,-n-1)
            for (s,p),v in W.items():
                if v:Z[i,n+s,p]=v
        n=sum(t)
        if n>=0:
            W=self.expand_at(-1,t,n)
            for (k,p),v in W.items():
                if v:Z[0,n-k,p]=v
        return Z
    def expand_at(self,i,t,m):
        W={(0,()):Q(1)}
        for j,f in enumerate(t):
            if not f or i==j or (i<0 and j==0):continue
            c,U=self.E.diff(max(i,0),j)
            R0=defaultdict(Q)
            a=Q(1)
            for r in range(min(f,m)+1 if f>=0 else m+1):
                l=f-r if i>=0 else r
                p=monscale(U,l);v=c**l*a
                for (k,g),q in W.items():
                    if k+r<=m:R0[k+r,monadd(p,g)]+=q*v
                a=a*Q(f-r,r+1)
            W=R0
        return W

    @lru_cache(None)
    def decompose(self,p):
        E=self.E
        t=[0]*len(self.M)
        y=Q(1);g=()
        for k,n in p:
            if not degrees[k][E.var]:
                g=monadd(g,((k,n),));continue
            if k not in E.ids:
                if n<0:raise ValueError(('extra pole',P[k]))
                V=P[k];a=V.derivative(E.var);c=V-C.gens()[E.var]*a
                assert not a.derivative(E.var)
                out=defaultdict(Q)
                for j in range(n+1):
                    v,L=factor((a*C.gens()[E.var])**j*c**(n-j))
                    P0=monadd(p,((k,-n),),L)
                    for key,w in self.decompose(P0).items():out[key]+=v*comb(n,j)*w
                return dict(out)
            i=E.ids.index(k)
            t[i]+=n
            u,v=E.coef[i][2:]
            y*=u**n
            g=monadd(g,monscale(v,n))
        return {(i,n,monadd(g,x)):v*y for (i,n,x),v in self.partial(tuple(t)).items()}
    @lru_cache(None)
    def coeff(self,i,n):
        W=self.M[i]if n<0 else self.total
        tab=defaultdict(lambda:[Q(0)]*NQ)
        D=eye(self.n)
        G=[(l,v)for l,v in enumerate(self.M)if l!=i]
        if self.E.endpoint is not None:G.append((-1,-eye(self.n)))
        for j in range(1,NQ):
            D=D*Q(-1,n+1)
            for l,V in G:
                for a,row in enumerate((D*V).tolist()):
                    for k,v in enumerate(row):
                        if v:tab[a,l,k][j]=v
            D=D*W
        out=defaultdict(list)
        for (a,l,k),v in tab.items():out[a].append((l,k,Series(v,prec=NQ)))
        return out
    @lru_cache(None)
    def edge(self,i,m,k):
        # Taylor coefficient of the true zero-mode boundary at r_i.
        if not m:return {((),k):Series([Q(1)],prec=NQ)}
        W={}
        for j,a,c in self.coeff(i,-m-1)[k]:
            if j<0:continue
            u,L=self.E.diff(i,j)
            for n in range(m):
                power=monscale(L,n-m)
                factor0=Q((-1)**(m-1-n))*u**(n-m)
                for (r,t),v in self.edge(i,n,a).items():
                    addterm(W,(monadd(power,r),t),c*v*factor0)
        return {key:v for key,v in W.items()if v.length()}
    def run(self,T,check=True):
        t=time.time()
        work=defaultdict(dict)
        for (p,k),x in T.items():
            if not x.length():continue
            for (i,n,y),v in self.decompose(p).items():addterm(work[i,n],(y,k),v*x)
        print('partial',sum(map(len,work.values())),time.time()-t,flush=True)
        W=defaultdict(dict)
        while work:
            i,n=max(work,key=lambda p:abs(p[1]+1))
            R=work.pop((i,n))
            if len(R)>700:R=compress(R)
            print('bucket',i,n,len(R),round(time.time()-t,1),flush=True)
            if n==-1:
                W[i]=R;continue
            D=self.coeff(i,n)
            pair={}
            for (p,k),x in R.items():
                if x.length():
                    for l,a,v in D[k]:addterm(pair,(p,l,a),x*v)
            for (p,l,k),x in pair.items():
                if not x.length():continue
                if l==-1:
                    u,v,z,L=self.E.coef[i]
                    F=v+u*self.E.endpoint
                    if not F:
                        if n<0:
                            for (r,slot),v0 in self.edge(i,-n-1,k).items():
                                addterm(W[-1],(monadd(p,r),slot),x*v0)
                        continue
                    c,m=factor(F)
                    m=monadd(m,monscale(L,-1))
                    addterm(W[-1],(monadd(p,monscale(m,n+1)),k),x*(c/z)**(n+1))
                    continue
                t0=[0]*len(self.M);t0[i]=n+1;t0[l]=-1
                for (h,m,r),v in self.partial(tuple(t0)).items():
                    if h==i and m==n:continue
                    assert abs(m+1)<abs(n+1)
                    addterm(work[h,m],(monadd(p,r),k),x*v)
        print('simple',sum(map(len,W.values())),time.time()-t,flush=True)
        self.raw=W
        return self.project(check)
    def project(self,check=True):
        E=self.E
        T={};miss={}
        for i,R in self.raw.items():
            A=E.bound if i==-1 else E.Y[i]
            D=E.J[i]*E.B[i]-eye(self.n)if i!=-1 and i!=E.pivot else Mat(self.n,self.n)
            row=lambda B:[[(j,a)for j,a in enumerate(v)if a]for v in B.tolist()]
            M,N=row(A),row(D)
            for (p,k),v in R.items():
                if v.length():
                    for a,c in M[k]:addterm(T,(p,a),v*c)
                    for a,c in N[k]:addterm(miss,(p,(i,a)),v*c)
        if check:
            bad=compress(miss)
            if bad:
                self.bad=bad
                raise ValueError(('inactive rows',[(str(E.poles[i]),k)for i,k in sorted(set(t for p,t in bad))]))
        return compress(T)
from flint import fmpq_mpoly_ctx as Ring
pool=Ring.get(tuple(names)+('eps',))
@lru_cache(None)
def mon(k,n):
    return pool.from_dict({tuple(map(int,p))+(0,):Q(v) for p,v in P[k].terms()})**n
def compress(T):
    W=defaultdict(list)
    for (p,k),v in T.items():
        if v.length():W[k].append((p,v))
    out={}
    B=(0,)*len(names)
    for k,t in W.items():
        lo=defaultdict(int)
        for p,v in t:
            for i,n in p:lo[i]=min(lo[i],n)
        mult=tuple((i,-n)for i,n in sorted(lo.items())if n)
        # Group monomials before multiplying the composite denominators.
        blocks=defaultdict(dict)
        for p,v in t:
            ex=[0]*len(names)
            rest=[]
            for j,n in monadd(p,mult):
                if len(P[j])==1:
                    for u,m in enumerate(degrees[j]):ex[u]+=m*n
                else:rest.append((j,n))
            out0=blocks[tuple(rest)];e=tuple(ex)
            for i,c in enumerate(v.coeffs()):
                if c:out0[e+(i,)]=c
        Qs=[]
        for f0,u0 in blocks.items():
            u=pool.from_dict(u0)
            for j,n in f0:u*=mon(j,n)
            Qs.append(u)
            z=len(Qs)
            while z>1 and len(Qs[-2])<=len(Qs[-1])*2:
                right=Qs.pop();Qs[-1]+=right;z-=1
        A=sum(Qs,pool.constant(0))
        if not A:continue
        for i,n in mult:
            for _ in range(n):
                G,D=divmod(A,mon(i,1))
                if D:break
                A=G;lo[i]+=1
        common=tuple(sorted((i,n)for i,n in lo.items()if n))
        Z=defaultdict(lambda:[Q(0)]*NQ)
        for p,w in A.terms():Z[tuple(map(int,p[:-1]))][int(p[-1])]=w
        for p,row in Z.items():
            u=tuple((ident(x),w)for x,w in zip(C.gens(),p)if w)
            out[monadd(common,u),k]=Series(row,prec=NQ)
    return out

