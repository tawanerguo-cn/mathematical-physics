"""Hermite reduction and formal GPL expansion of the terminal box ray."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_boxpush import *
from v20raypush import jump
from v20ray import rows
from flint import fmpq_poly as Poly
Y=Poly([0,1])
F=(Y,Y-1,Y+1,Y-2,Y-Q(1,2),Y*Y-Y+1)
raw=(X,QX,2*X+1,X+2,X-1,X*X+X+1)
coords={fkey(x):i for i,x in enumerate(raw)}
def scale(X,a):return X*a if a!=1 else X
@cache
def decompose(exps):
    # Polynomial and proper fractions at the five rational factors and one quadratic.
    A=prod((f**i for i,f in zip(exps,F)if i>0),start=Poly([1]))
    D=prod((f**(-i)for i,f in zip(exps,F)if i<0),start=Poly([1]))
    P,U=divmod(A,D)
    terms=[(-1,0,j,v)for j,v in enumerate(P.coeffs())if v]
    for i,(f,e)in enumerate(zip(F,exps)):
        if e>=0:continue
        V=f**(-e)
        h,r,a=(D//V).xgcd(V)
        assert h==1
        R=U*r%V
        for k in range(-e,0,-1):
            R,a=divmod(R,f)
            terms.extend((i,k,j,w)for j,w in enumerate(a.coeffs())if w)
    return tuple(terms)
@cache
def primitive(i,k,j):
    # R = P' + sum simple. Return simple form terms and the primitive in factors F.
    if i<0:return (),((Q(1,j+1),(j+1,0,0,0,0,0)),)
    if k==1:return ((i,j,Q(1)),),()
    U=Y**j;f=F[i];terms=[]
    for n in range(k,1,-1):
        h,g,_=f.derivative().xgcd(f)
        assert h==1
        P=(U*g*Q(-1,n-1))%f
        for j,v in enumerate(P.coeffs()):
            if v:
                p=[0]*6;p[i]=1-n;p[0]+=j
                terms.append((v,tuple(p)))
        U=(U-f*P.derivative()+(n-1)*f.derivative()*P)//f
    return tuple((i,j,c)for j,c in enumerate(U.coeffs())if c),tuple(terms)
@cache
def primitive_connection(i,k,j,l):
    t=Counter()
    for v,a in primitive(i,k,j)[1]:
        f=F[l].derivative()
        for w,r in enumerate(f.coeffs()):
            if not r:continue
            p=list(a);p[0]+=w;p[l]-=1
            for aa,h,m,c in decompose(tuple(p)):t[aa,h,m]-=v*r*c
    return [(g,v)for g,v in t.items()if v]
def coords_in(E,A,U):
    n=next(iter(E.values())).ncols()
    M=[zero(n)for _ in F]
    for key,m in E.items():
        i=coords[key]
        if i!=1:M[i]+=m
        M[1]-=m*deg(key)[1]
    inp={}
    for ex,V in U.items():
        a=[0]*6;c=Q(1);a[1]=-2
        for e,key in zip(ex,A.keys):
            i=coords[key]
            if i!=1:a[i]+=e
            a[1]-=e*deg(key)[1]
            if i==4:c*=Q(2)**e
            if i==3:c*=(-1)**abs(e)
        c*=(-1)**abs(a[1])
        for i,k,j,v in decompose(tuple(a)):acc(inp,(i,k,j),V*(c*v))
    return M,inp
def hermite(M,inp,N):
    out={}
    for _ in range(N+1):
        nxt={}
        for (i,k,j),W in inp.items():
            if iszero(W):continue
            for a,h,c in primitive(i,k,j)[0]:
                if a==5:
                    # Y/Q = (dlog Q + dY/Q)/2.
                    if h:acc(out,5,W*(c/2))
                    acc(out,6,W*(c/2 if h else c))
                else:acc(out,a,W*c)
            if k==1:continue
            v=jump(1,N+1)*W
            if iszero(v):continue
            for l,D in enumerate(M):
                t=v*D
                if not iszero(t):
                    for g,c in primitive_connection(i,k,j,l):acc(nxt,g,t*c)
        inp=nxt
        if not inp:break
    assert not inp
    return out
def laurent(D,M,C,opposite,N):
    Z=mz(N)
    ans=defaultdict(Q)
    for a,V in enumerate((C,opposite)):
        proj,inv,r=projector(M[a]);assert iszero(proj*V)
        if a in D:
            X=D[a]*inv*V
            for i,row in enumerate(X.tolist()):
                for l,v in enumerate(row):
                    if v and i+Z.w[l]<=N:ans[i+Z.w[l],l,()]+=v*(1-2*a)
    def expand(W,w):
        r=len(w)
        for i,row in enumerate((W*C).tolist()):
            if i+r>N:break
            for l,v in enumerate(row):
                if v and i+r+Z.w[l]<=N:ans[i+r+Z.w[l],l,w]+=v
        if r<N:
            t=rows(W,range(N-r))
            for i,A in enumerate(M):
                V=t*A
                if not iszero(V):expand(V,w+(i,))
    for i,V in D.items():
        W=rows(V,range(N))
        if not iszero(W):expand(W,(i,))
    return {k:v for k,v in ans.items()if v}
def output(tab,q,N=5,verbose=False):
    L0=None
    all=defaultdict(Q)
    for i,c,E,V,A,U,L in first(tab,q,N):
        if not U:continue
        M,inp=coords_in(E,A,U)
        D=hermite(M,inp,N)
        if L is not L0:
            C=other(L,i,q,N);L0=L
        R=laurent(D,M,V,C,N)
        if verbose:
            print('out',i,c,len(inp),len(D),len(R),Counter(j for j,l,w in R if not set(w).issubset((0,1))),usage(),flush=True)
        for k,v in R.items():all[c,*k]+=v
    return {k:v for k,v in all.items()if v}
if __name__=='__main__':
    import sys
    tab=prep(inputs(sys.argv[1]if len(sys.argv)>1 else ''))
    t0=time.monotonic();T0=output(tab,4,verbose=True)
    print('rows',len(T0),round(time.monotonic()-t0,3),Counter((c,j)for c,j,l,w in T0))
    for (c,j,l,w),v in sorted(T0.items()):
        if j<=3 and c==1:print(c,j,l,w,v)
