"""Independent q -> 3 tree projection onto the leading small-angle residue.
x,y,r=1-x-y. D=|u|^2, E=|u-e|^2, F=xy+xrD+yrE. b=-epsilon.
"""
from v20input import *
from math import factorial
from flint import fmpq_poly as Poly
def split_records(raw=None):
    rows=defaultdict(Poly)
    if raw is None:raw=getlines('UV')
    for j,(E,R) in enumerate(raw):
        for h in (2,3):
            p=(0,1,h,5-h)
            masks=Counter(sum(1<<p[i] for i in range(4)if (m>>i)&1) for m in E)
            z=[edges.index(tuple(sorted((p[i],p[k]))))for i,k in combinations(range(4),2)]
            for c,b,m,t,g in R:
                a,d,x,e,y,r=[int(m[i])for i in z]
                if masks[3]+masks[5]+masks[6]+masks[7]-a-d-e<2:continue
                assert masks[3]+masks[5]+masks[6]+masks[7]-a-d-e==2
                a-=masks[3];d-=masks[5];e-=masks[6]
                x+=a+d-masks[9];y+=a+e-masks[10];r+=d+e-masks[12]
                k=masks[7];u=masks[14];v=masks[13];w=masks[11]
                key=min((x,y,r,d,e,k,u,v,w),(y,x,r,e,d,k,v,u,w))
                rows[c,key]+=Poly([0]*b+[Q(t,g)])
    return {k:q for k,q in rows.items()if q}
def reduce_ang(rec=None):
    # First resolve D,E,F, then eliminate nonnegative E powers.
    if rec is None:rec=split_records()
    rows=defaultdict(Poly)
    def put(c,q,x,y,r,d,e,k,u,v,w):
        if not k:
            if d<0 and e<0:
                key=min((x,y,r,d,e,k,u,v,w),(y,x,r,e,d,k,v,u,w))
                rows[c,key]+=q
            return
        if e<0 and d<0:
            put(c,q,x-1,y-1,r,d,e,k-1,u,v,w)
            put(c,-q,x,y-1,r+1,d+1,e,k,u,v,w)
            put(c,-q,x-1,y,r+1,d,e+1,k,u,v,w)
        elif e<0:
            put(c,q,y,x,r,e,d,k,v,u,w)
        elif e>0:
            put(c,q,x,y-1,r-1,d,e-1,k-1,u,v,w)
            put(c,-q,x+1,y,r-1,d,e-1,k,u,v,w)
            put(c,-q,x+1,y-1,r,d+1,e-1,k,u,v,w)
        else:
            rows[c,(x,y,r,d,e,k,u,v,w)]+=q
    for (c,key),q in rec.items():put(c,q,*key)
    return {k:q for k,q in rows.items()if q}

from functools import lru_cache
from collections import defaultdict
from flint import fmpq_series as Rat,ctx
# Monomial order x,y,r,1-x,1-y,1-r
nil=(0,)*6
def shift(a,b):return tuple(i+j for i,j in zip(a,b))
def times(a,k):return tuple(i*k for i in a)
def mom(*factors):
    out={}
    for obj in factors:
        for k,t in obj.items():out[k]=out.get(k,0)+t
    return {k:t for k,t in out.items()if t}
def sc(F,X=nil,t=1):
    return {(j,shift(Y,X)):u*t for (j,Y),u in F.items()if u*t}
def angular(rec=None):
    # B,P,G stand for the three horizontal solutions below. The common
    # Gamma(b)Gamma(1-b) is not included. We strip 2*Gamma(h)^2/Gamma(1+2b)
    # from the B part only. Multiply every rational function by h once.
    if rec is None:rec=reduce_ang()
    b=Poly([0,1]);h=1+b;one=Poly([1])
    lam=(0,0,1,0,0,1);C=(0,1,-1,0,1,-1)
    mu=(1,1,-1,0,0,-2);P2=(0,2,0,0,0,-2)
    @lru_cache(None)
    def I(m,k,scale=True):
        if k<=0:return {}
        if m==0:
            if k==1:return {(1,nil):-h if scale else -one}
            assert k==2
            return sc(I(m,1,scale),times(mu,-1),-b)
        if m==-1:
            return mom(I(0,k-1,scale),sc(I(0,k,scale),C),sc(I(0,k,scale),mu,-2))
        if m==-2:
            assert scale
            return mom(I(-1,k-1),sc(I(-1,k),C),sc(I(-1,k),mu,-2),
                       sc(I(0,k-1,False),P2,2),sc(I(0,k,False),shift(P2,mu),-2))
        assert scale and m in (1,2)
        if k==2:
            return sc(mom(I(m-1,2),sc(I(m,1),t=1+2*m-2*h)),times(C,-1))
        if m==1:return {(2,times(C,-1)):h}
        return sc(mom(sc(I(1,1),t=3-2*h),sc(I(1,2),mu,-2)),times(C,-1))
    groups=defaultdict(Poly)
    for (c,(x,y,r,d,e,k,u,v,w)),q in rec.items():
        M=shift((x+2,y+2,r+1,-u,-v,-w),times(lam,-k))
        if k:
            assert not e
            for (j,l),coeff in I(-d,k).items():
                groups[c,j,shift(M,l)]+=coeff*q
        else:
            assert d==e==-1
            groups[c,0,M]+=h*q
    return {k:p for k,p in groups.items()if p}

def connection():
    import sympy as s
    def A(d,t=0):
        M=s.diag(*d);M[2,1]=t;return M
    return (A((2,1,0),1),A((2,3,2),-1),A((0,-2,0)),s.zeros(3)),A((2,3,2),1),A((0,0,2))

def second_conn():
    """Push the logarithmic system from r to y."""
    import sympy as s
    M,Y,T=connection()
    N=[s.diag(*(4*[u])) for u in (Y,T,s.zeros(3))]
    for i in range(4):
        for j in range(4):
            if i==j:continue
            a,u=delta(0,i,j)
            for k,e in enumerate(u):
                if not e:continue
                N[k][3*i:3*i+3,3*i:3*i+3]+=M[j]*e
                N[k][3*i:3*i+3,3*j:3*j+3]-=M[j]*e
    return N

def delta(mode,i,j):
    """Differences of roots as rational units times powers of y,1-y,1+y."""
    z=(0,0,0)
    if mode:return (0,1,-1)[i]-(0,1,-1)[j],z
    if i>j:
        q,r=delta(mode,j,i)
        return -q,r
    return {(0,1):(-1,(0,1,0)),(0,2):(-1,z),(0,3):(1,(1,0,0)),
            (1,2):(-1,(1,0,0)),(1,3):(1,z),(2,3):(1,(0,0,1))}[i,j]

@lru_cache(None)
def apart(mode,t):
    """Return {(index, power, y-powers): rational}, polynomial at root 0."""
    m=[i for i,n in enumerate(t)if n<0]
    p=[i for i,n in enumerate(t)if n>0]
    if len(m)+len(p)<=1 and (not p or p[0]==0):
        i=m[0]if m else 0
        return {(i,t[i],(0,0,0)):Q(1)}
    res=defaultdict(Q)
    def add(T,u=(0,0,0),c=1):
        for (i,j,l),v in apart(mode,tuple(T)).items():
            res[i,j,shift(l,u)]+=c*v
    if len(m)>=2:
        i,j=m[:2];c,u=delta(mode,i,j)
        w=list(t);w[j]+=1;add(w,times(u,-1),Q(1,c))
        w[j]-=1;w[i]+=1;add(w,times(u,-1),Q(-1,c))
    else:
        j=m[0] if m else 0
        i=next(i for i in p if i!=j)
        c,u=delta(mode,j,i)
        w=list(t);w[i]-=1;add(w,u,c);w[j]+=1;add(w)
    return {k:v for k,v in res.items()if v}

def reduce_both(reg=None,cap=6):
    """All IBPs are Taylor-regular near b=0. Simplify exactly in Q[b]/(b^cap)."""
    from sympy import zeros,eye
    if reg is None:reg=angular()
    MM=connection()[0],second_conn()
    ctx.cap=max(ctx.cap,cap)
    def blank():return Rat([],prec=cap)
    one=Rat([1],prec=cap)
    @lru_cache(None)
    def matrix(mode,i,n):
        M=MM[mode];size=M[0].rows
        W=M[i]if n<0 else sum(M,zeros(size))
        T=-eye(size)/(n+1);D=[]
        for j in range(cap-1):
            D.append(T);T=-T*W/(n+1)
        out={}
        for l,E in enumerate(M):
            if i==l:continue
            G=[d*E for d in D]
            for a in range(size):
                for b in range(size):
                    h=[e[a,b] for e in G]
                    if any(h):out[a,l,b]=Rat([0]+[Q(str(u))for u in h],prec=cap)
        return out
    @lru_cache(None)
    def rec(mode,i,n,k):
        if n==-1:return {(i,k,(0,0,0)):one}
        out=defaultdict(blank)
        for (a,j,l),coef in matrix(mode,i,n).items():
            if a!=k:continue
            p=[0]*len(MM[mode]);p[i]=n+1;p[j]-=1
            for (m,deg,r),w in apart(mode,tuple(p)).items():
                if m==i and deg==n:
                    assert n>=0 and w==1 and not any(r)
                    continue
                for (h,b,v),z in rec(mode,m,deg,l).items():
                    out[h,b,shift(r,v)]+=z*coef*w
        return {key:t for key,t in out.items()if len(t.coeffs())}
    def sign(n):return -1 if n%2 else 1
    stage1=defaultdict(blank)
    for (c,k,(x,y,r,u,v,w)),pol in reg.items():
        V=Rat(pol.coeffs(),prec=cap)*sign(x+w)
        for (i,n,Y),weight in apart(0,(r,x,w,u)).items():
            for (h,l,T),coef in rec(0,i,n,k).items():
                stage1[c,3*h+l,shift(shift(Y,T),(y,v,0))]+=V*weight*coef
    ans=defaultdict(blank)
    for (c,k,t),V in stage1.items():
        if not V.coeffs():continue
        for (i,n,Y),weight in apart(1,t).items():
            for (h,l,T),coef in rec(1,i,n,k).items():
                assert not any(Y) and not any(T)
                ans[c,h,l]+=V*weight*coef*sign(t[1])
    return {key:v for key,v in ans.items()if v.coeffs()}

def periods(n):
    from moments_euler import generate,shuffle
    from sympy import log,S
    table={():S.One,(0,):S.Zero,(1,):S.Zero,(-1,):log(2)}
    for j in range(2,n+1):generate(j,table)
    @lru_cache(None)
    def G(w):
        if w in table:return table[w]
        if w[0]==1:D=shuffle((1,),w[1:])
        elif w[-1]==0:D=shuffle(w[:-1],(0,))
        else:raise KeyError(w)
        return -sum(t*G(v)for v,t in D.items()if v!=w)/D[w]
    return G

def expgen(f,n):
    import sympy as s
    a=[s.S.One]
    for i in range(1,n+1):
        a.append(s.expand(sum(a[i-j]*f(j)*s.zeta(j)for j in range(2,i+1))/s.Integer(i)))
    return a

def boundary(G,n):
    """Coefficients of b*(1-y)^(-4b) A(y) at y -> 1."""
    import sympy as s
    from itertools import product
    U=expgen(lambda j:(-2)**j+(-2)**j-(-4)**j,n)
    V=expgen(lambda j:(-1)**j+(-3)**j-(-4)**j,n)
    T=(s.Matrix([[1,0],[1,0]]),s.Matrix([[3,0],[-1,2]]))
    L=second_conn()[1]
    out=[]
    for k in range(n+1):
        g=s.S.One if k==0 else s.S.Zero
        if k:
            for w in product((0,1),repeat=k-1):
                v=s.Matrix([1,1])
                for j in reversed(w):v=T[j]*v
                if v[1]:g+=v[1]*G((0,)+w)
        v=s.Matrix([U[k]/2,V[k],s.expand(g),-U[k]/2,-V[k]/3,-2*V[k]/3]+[0]*6)
        assert all(s.expand(z)==0 for z in L*v-4*v)
        out.append(v)
    return out

def transport(n,G):
    """K[i][n] in b^2 int_0^1 A/(y-k_i). Letters 0,1,-1."""
    import sympy as s
    from itertools import product
    A=second_conn();C=boundary(G,n)
    R=[[s.zeros(12,1) for _ in range(n+1)] for i in range(3)]
    R[1]=[-v/4 for v in C]
    cache={():s.eye(12)}
    for j in range(n):
        for w in product((0,1,2),repeat=j):
            if w:cache[w]=A[w[0]]*cache[w[1:]]
            if cache[w].is_zero_matrix:continue
            for i in (1,2):
                g=(-1)**j*G(tuple((0,1,-1)[v]for v in w[::-1]+(i,)))
                if g:
                    for k in range(n-j):R[i][j+k+1]+=g*(cache[w]*C[k])
    for k in range(n+1):
        for i in (1,2):R[i][k]=R[i][k].applyfunc(s.expand)
        R[0][k]=(-A[0].inv()*(A[1]*R[1][k]+A[2]*R[2][k])).applyfunc(s.expand)
    return R

def final(W=None,maxpower=2):
    import sympy as s
    N=maxpower+3
    if W is None:W=reduce_both(cap=N+1)
    G=periods(N);R=transport(N,G)
    pref=expgen(lambda j:1-(-1)**j,N)
    bub=expgen(lambda j:2*(-1)**j-(-2)**j,N)
    h2=[(-1)**j*(j+1)for j in range(N+1)]
    def mult(a,b):return [s.expand(sum(a[i]*b[j-i]for i in range(j+1)))for j in range(N+1)]
    P=mult(pref,h2);B=[2*v for v in mult(P,bub)]
    total=defaultdict(lambda:[s.S.Zero]*(N+1))
    for (c,i,k),v in W.items():
        V=[s.Rational(str(v[t]))for t in range(N+1)]
        series=mult(V,[r[k]for r in R[i]])
        a=total[c,int(k%3==0)]
        for j,t in enumerate(series):a[j]+=t
    out={}
    for c in range(3):
        k=mult(total[c,0],P);l=mult(total[c,1],B)
        out[c]={j-3:s.expand(4*(u+v))for j,(u,v) in enumerate(zip(k,l))}
    return out
if __name__=='__main__':
    vals=final()
    for c,row in vals.items():
        print(c)
        for j,z in row.items():print(j,z,z.evalf(14),flush=True)
