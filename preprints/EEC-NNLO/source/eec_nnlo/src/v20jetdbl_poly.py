"""Bivariate exact common-denominator reduction after the G ray."""
from v20jetdbl_walk import *
from flint import fmpq_mpoly_ctx as Ctx
from functools import lru_cache
from math import comb,prod
import gzip
from pathlib import Path
scratch=Path(__file__).resolve().parents[1]/'build'
X=Ctx.get(('x','y','q'));Y=Ctx.get(('y','q'));N=7
def pol(v,n=3):
    return (X if n==3 else Y).from_dict({m[3-n:3]:c for m,c in v})
def cols(M):
    return [[(i,c)for i,c in enumerate(r)if c]for r in M.tolist()]
def right(data,M,k=0,c=1):
    W=cols(M)
    out=defaultdict(lambda:Y.constant(0))
    for (i,j),v in data.items():
        if i+k>N:continue
        for t,p in W[j]:out[i+k,t].iadd(v*(p*c))
    return {a:v for a,v in out.items()if v}
def plusmat(T,U,p=1):
    if not U:return
    for key,v in U.items():
        if key in T:T[key].iadd(v*p)
        else:T[key]=v*p
def summ(T):
    return sum(map(len,T.values()))
def factorsplit(K,S,x,y):
    return S.product([(x,1),(y,-1)])
def ready():
    D,A=initial();Z=mzv(N);C=Z.base
    order=(4,5,3,0,1,2)
    for i,j in enumerate(order[:3]):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        A=forward(A,L)
    L=Stage(D,order[3:])
    D,C=L.advance(C,Z,True)
    return L,C,A
def compress(T,fs):
    h=list(map(min,zip(*(e for e,V in T))))
    out={}
    for e,V in T:
        a=prod((f**(u-v)for u,v,f in zip(e,h,fs)if u!=v),start=Y.constant(1))
        plusmat(out,V,a)
    out={a:v for a,v in out.items()if v}
    if out:
        j=min(out,key=lambda i:len(out[i]))
        for i,F in enumerate(fs):
            while True:
                if out[j]%F:break
                V={k:divmod(w,F)for k,w in out.items()}
                if any(r for q,r in V.values()):break
                out={k:q for k,(q,r)in V.items()};h[i]+=1
    return tuple(h),out

def rational(L,A):
    K=Set(L.D)
    fs=[pol(k)for k in K.keys]
    h=list(map(min,zip(*A)))
    # No positive x-dependent exponents need to be factored.
    for i,f in enumerate(fs):
        if f.degrees()[0]:h[i]=min(h[i],0)
    V=defaultdict(lambda:X.constant(0))
    for e,B in A.items():
        f=prod((s**(a-b)for s,a,b in zip(fs,e,h)if a>b),start=X.constant(1))
        for i,row in enumerate(B.tolist()):
            for j,q in enumerate(row):
                if q:V[i,j].iadd(f*q)
    for i,f in enumerate(fs):
        while True:
            if any(v%f for v in V.values()):break
            V={k:v//f for k,v in V.items()};h[i]+=1
    V={k:v for k,v in V.items()if v}
    M=max(j.degrees()[0] for j in V.values())
    print('common',h,'degree',M,'len',summ(V),flush=True)
    a=[]
    for j in range(M+1):
        t={}
        for key,f in V.items():
            g=f.subs({'x':0})
            if g:t[key]=g.project_to_context(Y)
            V[key]=f.derivative(0)/(j+1)
        a.append(t)
    return K,h,a
def classes(L,A):
    K,h,P=rational(L,A)
    R=Reduction(L,N)
    fs=[pol(k,2)for k in R.y.keys]
    u=[-h[j]if j is not None else 0 for j in R.act]
    assert all(w>=0 for w in u) and sum(u)>=len(P),(u,len(P))
    v=[0]*R.y.n
    for i,k in R.hold:v[k]=h[i]
    H=Q(1),tuple(v)
    a=[pol(fkey(p),2)for p,q in L.F]
    b=[pol(fkey(q),2)for p,q in L.F]
    B=defaultdict(list)
    for i,m in enumerate(u):
        if not m:continue
        C=[{}for _ in range(m)]
        for j,W in enumerate(P):
            for t in range(min(m,j+1)):
                w=comb(j,t)*(-b[i])**(j-t)*a[i]**(len(P)-1-j)
                plusmat(C[t],W,w)
        terms=[]
        for j,n in enumerate(u):
            if j==i or n==0:continue
            d=a[i]*b[j]-a[j]*b[i]
            f=R.y.product([(L.F[i][0]*L.F[j][1]-L.F[j][0]*L.F[i][1],1)])
            terms.append((j,n,d,f))
        V=mul(H,power(R.powers[i],sum(u)-2*m-len(P)+1))
        for j,n,d,f in terms:V=mul(V,power(f,-n))
        # Taylor coefficients with a common denominator prod(d)^k.
        sums=[Y.constant(1)]+[Y.constant(0)for _ in range(m-1)]
        D=Y.constant(1);G=R.one
        for j,n,d,f in terms:
            G=mul(G,f)
            sums=[sum((sums[t-k]*D**k*d**(t-k)*(-a[j])**k*comb(n+k-1,k)
                       for k in range(t+1)),start=Y.constant(0))for t in range(m)]
            D*=d
        for k in range(m):
            T={}
            for j in range(k+1):plusmat(T,C[j],sums[k-j]*D**j)
            c,e=mul(V,mul(power(G,-k),power(R.powers[i],k)))
            h,W=compress([(e,T)],fs)
            print('trial',i,k-m,h,summ(W),flush=True)
            B[i,k-m].append((h,{r:v*c for r,v in W.items()}))
    return R,fs,B
def reduce(L,A):
    R,fs,B=classes(L,A)
    # Weighted vector rows; all higher poles are off the origin.
    out=[]
    for n in range(min(k for i,k in B),-1):
        for i in range(R.s):
            if (i,n)not in B:continue
            assert i>0
            h,V=compress(B.pop((i,n)),fs)
            if not V:continue
            d=-n-1
            T=right(V,eye(L.n),1,Q(-1,d))
            Z=T.copy()
            # Keep independent coefficient rings to avoid mutable aliases.
            T={k:w*1 for k,w in T.items()}
            for _ in range(N-1):
                T=right(T,L.M[i],1,Q(1,d))
                if not T:break
                plusmat(Z,T)
            def put(x,y,scale,M):
                c,e=scale
                W=right(Z,M,0,-c)
                if not W:return
                key=plus(h,e)
                if x<0:out.append((key,W))
                else:B[x,y].append((key,W))
            put(-1,0,power(R.delta[0,i],-d),R.H0)
            for j,M in enumerate(L.M):
                if j==i or iszero(M):continue
                Vj=right(Z,M,0,-1)
                for k in range(d):
                    c,e=power(R.delta[i,j],-k-1)
                    B[i,-d+k].append((plus(h,e),{a:z*(c*(-1)**k)for a,z in Vj.items()}))
                c,e=power(R.delta[j,i],-d)
                B[j,-1].append((plus(h,e),{a:z*c for a,z in Vj.items()}))
            print('reduced',i,n,summ(Z),flush=True)
    for (i,n),Q0 in B.items():
        assert n==-1
        h,V=compress(Q0,fs)
        print('last',i,n,summ(V),h,flush=True)
        out.append((h,right(V,R.E[i])))
    h,W=compress(out,fs)
    print('final',h,summ(W),flush=True)
    return h,W

def save(h,W):
    def row(v):return [(list(map(int,m)),int(c.p),int(c.q))for m,c in v.terms()]
    path=scratch/'v20jetdbl_p2.json.gz'
    with gzip.open(path,'wt',encoding='utf8')as f:json.dump([h,[(i,j,row(v))for (i,j),v in W.items()]],f)
def load():
    with gzip.open(scratch/'v20jetdbl_p2.json.gz','rt',encoding='utf8')as f:h,M=json.load(f)
    return tuple(h),{(i,j):Y.from_dict({tuple(m):Q(c,d)for m,c,d in w})for i,j,w in M}

if __name__=='__main__':
    L,C,A=ready()
    h,W=reduce(L,A)
    save(h,W)
