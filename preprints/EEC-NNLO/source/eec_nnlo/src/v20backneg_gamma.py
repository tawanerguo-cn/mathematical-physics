"""Exact Dirichlet candidates for the negative-twist double and triple faces."""
from v20backneg_build import *
if __name__=='__main__':install(865)
from v20backbeta import beta_chain,Ctx
from v20backgamma import matrix
from flint import fmpq_mat
def sv(v,k):return tuple(t*k for t in v)
def minus(a,b):return tuple(i-j for i,j in zip(a,b))
@cache
def split(tag):
    n,S,A=tag
    H=[(*eps(n,i),0,0,0)for i in S]
    H+=[(*plus(eps(n,i),eps(n,j)),-1,-r,-s)for i,j,r,s in A]
    D,r=fmpq_mat([a[:n+1]for a in H]).transpose().rref()
    assert r==n+1
    t=[next(i for i,q in enumerate(a)if q)for a in D.tolist()]
    X=fmpq_mat([H[i][:n+1]for i in t]).solve(fmpq_mat([H[i][-2:]for i in t])).tolist()
    assert all(q==int(q)for a in X for q in a)
    X=tuple(tuple(map(int,a))for a in X)
    F=tuple((i,j,*minus(plus((r,s),X[i],X[j]),X[n]))for i,j,r,s in A)
    return X,F
@cache
def geometry(u,tag):
    N,S,A=tag
    X,F=split(tag)
    d=N-int(u==3)
    R=Ctx.get(tuple('w'+str(i)for i in range(d)))
    g=R.gens()
    v=list(g[:N-1])
    v.insert(S[0],R.constant(1))
    H=sum(v[i]for i in S)
    if u==3:r=h=R.constant(1)
    else:r=g[-1];h=1+r
    # Remaining axis x=r/(1+r), 1-x=1/(1+r).
    a=min(t for i,j,t,w in F)
    c=min(-t-w for i,j,t,w in F)
    G=sum(v[i]*v[j]*r**(t-a)*h**(-t-w-c)for i,j,t,w in F)
    return v,H,G,r,h,X,a,c
@cache
def chain(u,tag):
    v,H,G,r,h,X,a,c=geometry(u,tag)
    polys=[H,G]if u==3 else [H,G,h]
    for order in (1,2):
        A=beta_chain(polys,order)
        if A is not None:break
    if not A:return None
    V,sgn=matrix(*A)
    assert A[0]==1
    return tuple(tuple(map(int,w))for w in V.tolist()),sgn
def show(live=False):
    tags=Counter()
    if live:
        for u in (1,2,3):
            for tag,*_ in data(u):tags[u,tag]+=1
    else:
        for e,M,T in getlines('RV'):
            for u,o,ext,H,U,S,F,r in plans(e,M):tags[u,(len(H),S,labels(u,F))]+=1
    ct=Counter()
    for k,((u,tag),h)in enumerate(sorted(tags.items())):
        v,H,G,r,q,X,a,c=geometry(u,tag)
        B=chain(u,tag)
        cat='beta'if B else 'fail'
        ct[u,cat]+=h
        print(k,u,cat,h,'H=',H,'G=',G,'shifts',X[-1],tag[0:2],flush=True)
    print(ct)
def shifts(u,tag,nu,l,ex):
    N,S,A=tag
    v,H,G,r,h,X,a,c=geometry(u,tag)
    Q0=sum(t+1 for t in nu)
    vals=[(t+1,0,0)for i,t in enumerate(nu)if i!=S[0]]
    if u!=3:
        B=2 if u==1 else 1
        i,j=plus(ex,*(sv(t,p+1)for t,p in zip(X,nu)),sv(X[-1],-l))
        # Axes exponents x^(i-b+eta) (1-x)^(j-Bb+B eta). eta = q*b.
        r0=(i+1-a*l,-1+X[-1][0]+a,1)
        h0=(-i-j-2-c*l,1+B-sum(X[-1])+c,-1-B)
        vals.append(r0)
    vals+=[(2*l-Q0,-2,0),(-l,1,0)]
    if u!=3:vals.append(h0)
    return tuple(vals)
@lru_cache(80000)
def gamma_args(u,tag,nu,l,ex):
    chain0=chain(u,tag)
    if not chain0:return
    W,s=chain0
    vals=shifts(u,tag,nu,l,ex)
    G=Counter({(l,-1,0):1})
    for row,t in zip(W,s):
        G[tuple(sum(a*b for a,b in zip(row,x))for x in zip(*vals))]+=t
    return tuple((i,j,k,n)for (i,j,k),n in sorted(G.items())if n)
if __name__=='__main__':show(bool(sys.argv[1:]))

