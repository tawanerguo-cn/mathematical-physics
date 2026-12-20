"""The reflected 012 graph with external fraction J=6."""
from v20jetF13_direct import *

def transformed(tri,T):
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    # d_old=a*d
    B=a*d
    X=1+x;A=1+a;L=1+B
    V=1+s+r
    F=[x,r,s,u,a,B,X,A,L,V,1+s*A*L,V*X*L+u*B,1+u,
        (1+s)*X*A*L+u*B*A-x*a*L]
    order=(2,4,0,3,7,8)
    H={fkey(ring().gens()[k]):zero(1)for k in order}
    lookup={fkey(f):g for f,g in zip(tri.F,F)}
    for g,m in tri.D.items():add(H,lookup[g],m)
    S=Set(H)
    seq=[S.product([(lookup[z],1)])for z in tri.K.keys]
    pre=S.product([(a,1)])[1]
    V0=defaultdict(Rat)
    for key,c in T.items():
        v=list(pre)
        for n,(_,z) in zip(key,seq):
            if n:
                for k,l in enumerate(z):
                    if l:v[k]+=l*n
        V0[tuple(v)]+=c
    return H,{k:v for k,v in V0.items()if v},order

def test(col=0,limit=0):
    R=Triangle((13,15),(6,))
    T=R.expression(col)
    H,V,order=transformed(R,T)
    from v20rayaudit import audit
    audit(H,V,order)
    A=vectors(dict(list(V.items())[:limit]),8)if limit else {}
    Z=mzv(6)
    C=Z.base
    for k,m in enumerate(order[:3]):
        if k==2 and A:A=project(A,H)
        L=Stage(H,order[k:])
        H,C=L.advance(C,Z,k>0)
        if A:
            print('before',m,len(A),sum(len(Reduction(L,8).split(v))for v in list(A)[:2]),flush=True)
            if len(A)>10000:return
            A=forward(A,L,True)
        print('dim',C.nrows(),flush=True)
    for f,M in H.items():
        print(str(pp(f)),M.rank(),flush=True)
    P=next(M for f,M in H.items()if len(f)>4 and any(v==2 for _,v in f)and pp(f).degrees()[7]==1)
    D,U,E=subspace(H,P)
    print('reachable of apparent root',E.ncols(),E.nrows(),flush=True)
    if A:
        print('outputs',len(A),'bad',sum(not iszero(v*E)for v in A.values()))
        vals=[Q(2**sum(0 for p,c in f)) *sum(c*Q(2)**p[3]*Q(3)**p[7]*Q(5)**p[8]for p,c in f)for f in Set(H).keys]
        W=sum(((v*E)*prod(x**n for x,n in zip(vals,k))for k,v in A.items()),zero(9,E.ncols()))
        print('sample',W.rank(),W[5,0])

if __name__=='__main__':test()
