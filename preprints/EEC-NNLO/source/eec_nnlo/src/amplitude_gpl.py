"""Finite GPL reduction of the ggg cut. No adjustable constants or phase-space quadrature."""
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from math import comb
import json
import itertools
import mpmath as m

INPUT=json.loads((Path(__file__).resolve().parents[1]/'results'/'amplitude_rational.json').read_text())
# Multiplicative monomials in (log x, log y, log w, D_xy, D_yw, D_wx)
BASIS=sorted([()]+[(i,) for i in range(6)]+list(itertools.combinations_with_replacement(range(3),2))
       +[(i,i+3) for i in range(3)]+[((i+1)%3,i+3) for i in range(3)]
       +[(i,i) for i in range(3,6)],key=lambda v:sum(1+(q>=3) for q in v))
L=len(BASIS)
# Orders of x, y, w, (1-x), (1-y), (1-w) at 0,1,r,p+,p-
FACT=((1,1,-1,0,0),(1,0,-1,0,0),(0,1,0,0,0),(0,0,-1,1,1),(0,1,-1,0,0),(1,0,0,0,0))


def connection():
    out=defaultdict(int)
    for i,mon in enumerate(BASIS):
        for k,q in enumerate(mon):
            tail=mon[:k]+mon[k+1:]
            if q<3:
                for a,o in enumerate(FACT[q]):out[i,BASIS.index(tail),a]+=o
            else:
                u,v=q-3,(q-2)%3
                for h,b in ((u,v),(v,u)):
                    j=BASIS.index(tuple(sorted(tail+(h,))))
                    for a in range(5): out[i,j,a]+=FACT[b][a]-FACT[h+3][a]
    return [(i,j,a,c) for (i,j,a),c in out.items() if c]


A=connection()
assert all(i>j for i,j,a,c in A)


def initial(z):
    vals=[m.log(z),m.log(1-z),0,m.log(z)*m.log(1-z)+m.zeta(2),0,0]
    return [m.fprod(vals[i] for i in mon) for mon in BASIS]


def choose(n,k):
    return comb(n,k) if n>=0 else (-1)**k*comb(k-n-1,k)


def partial_factory(poles):
    """f=prod (t-p[a])^e[a]. Keys (a,-j) mean (t-p[a])^-j. (-1,j) means t^j."""
    @lru_cache(None)
    def partial(e):
        terms={}
        for a in range(-1,len(poles)):
            n=sum(e)+1 if a==-1 else -e[a]
            if n<=0:continue
            cs=[1]
            for b,r in enumerate(e):
                if b==a or not r: continue
                if a==-1:
                    factor=lambda k:choose(r,k)*(-poles[b])**k
                else:
                    factor=lambda k:choose(r,k)*(poles[a]-poles[b])**(r-k)
                ks=[factor(k) for k in range(n)]
                cs=[sum(cs[l]*ks[k-l] for l in range(min(len(cs),k+1))) for k in range(n)]
            for j,v in enumerate(cs):
                terms[(a, n-j-1 if a==-1 else j-n)]=v
        return terms
    return partial


def axpy(dst,src,c):
    for j,v in src.items(): dst[j]+=c*v


def rational_ode(z):
    """Return p,P,Q in R F = d(P F)/dt + sum_a Q[a] F/(t-p[a])."""
    r=1/z
    p=(m.mpf(0),m.mpf(1),r,1+1j*m.sqrt(r-1),1-1j*m.sqrt(r-1))
    fac=(1,1-r,-1,-1,r,1)
    partial=partial_factory(p)
    def rational(exp):
        scale=-r**3/16*m.fprod(c**n for c,n in zip(fac,exp))
        e=tuple(b+sum(q*f[k] for q,f in zip(exp,FACT)) for k,b in enumerate((2,2,-3,0,0)))
        return scale,partial(e)
    R=[defaultdict(int) for _ in range(L)]
    c,v=rational((0,)*6)
    axpy(R[0],v,c*4)
    for j in range(3):
        x,y,w=j,(j+1)%3,(j+2)%3
        for term in INPUT:
            h,i,k=term['powers']
            idx=BASIS.index(tuple(sorted((x,)*h+(y,)*i+(j+3,)*k)))
            exps=[0]*6
            a,b,d=term['denominators']
            exps[x+3],exps[y+3],exps[w]=-a,-b,-d
            for coef,nx,ny in term['numerator']:
                exps[x],exps[y]=nx,ny
                c,v=rational(exps)
                axpy(R[idx],v,2*coef*c)
    P=[{} for _ in range(L)]
    Q=[[m.mpf(0) for _ in range(L)] for _ in p]
    for k in reversed(range(L)):
        for (a,n),c in R[k].items():
            if n==-1: Q[a][k]=c
            elif c!=0:
                P[k][a,n+1]=c/(n+1)
        for i,j,b,o in A:
            if i!=k: continue
            for (a,n),c in P[i].items():
                e=[0]*len(p)
                e[b]-=1
                e[max(0,a)]+=n
                axpy(R[j],partial(tuple(e)),-c*o)
    return p,P,Q


def initial_fp(p,P):
    return [[(j,c) for (a,n),c in row.items() for j in [(-n if a==0 else 0)] if a==0]
            +[(0,sum(c*(-p[a])**n for (a,n),c in row.items() if a>0))]
            for row in P]


def boundary(z,p,P,Q):
    """P(T) F(T), initial data of the pure basis, and Laurent boundary counterterms."""
    T=1/(1+m.sqrt(1-z))
    x=z*T*(1-T)/(1-z*T)
    y=(1-z)*T/(1-z*T)
    w=1-T
    args=[x,y,w]
    lv=list(map(m.log,args))
    D=[m.polylog(2,1-a)+m.polylog(2,1-b)+m.log(a)*m.log(b)-m.zeta(2)
       for a,b in ((x,y),(y,w),(w,x))]
    FT=[m.fprod((lv+D)[k] for k in mon) for mon in BASIS]
    PT=[sum(c*(T-(p[a] if a>=0 else 0))**n for (a,n),c in row.items()) for row in P]
    return T,sum(x*y for x,y in zip(PT,FT)),initial(z),initial_fp(p,P)


def letter_matrices(Q):
    return [[(i,j,c) for i,j,b,c in A if b==a]+[(L,j,c) for j,c in enumerate(row) if c!=0]
            for a,row in enumerate(Q)]


def pure_series(z,nmax,patches=True):
    """Evaluate the finite GPL polynomial by Frobenius at t=0, with exact n=0 boundary."""
    p,P,Q=rational_ode(z)
    T,high,f0,fp=boundary(z,p,P,Q)
    low=0
    mats=letter_matrices(Q)
    zero_rows=[[(j,c) for b,j,c in mats[0] if i==b] for i in range(L+1)]
    # K=6: D_xy ~ log^2 t, D_xw,D_yw -> 0. Products D_xy^2 can include log^4(t).
    K=6
    N=L+1
    cur=[[m.mpf(0)]*N for k in range(K)]
    cur[0]=f0+[m.mpf(0)]
    for k in range(1,K):
        for i,j,c in mats[0]:cur[k][i]+=c*cur[k-1][j]/k
    accum={n:[(i,c) for i,row in enumerate(fp) for k,c in row if k==n]
           for n in {k for row in fp for k,c in row}}
    Tfinal=T
    T=m.mpf("0.5") if patches else T
    logT=m.log(T)
    logpow=[logT**k for k in range(K)]
    inverse=[0]+[1/a for a in p[1:]]
    geo=[None]+[[[m.mpf(0)]*L for _ in range(K)] for _ in p[1:]]
    values=[0]*N
    tn=1
    for n in range(nmax+1):
        if n in accum:
            low+=sum(cur[0][i]*c for i,c in accum[n])
        for j in range(N):
            values[j]+=tn*sum(logpow[k]*cur[k][j] for k in range(K))
        if n==nmax: break
        rhs=[[m.mpf(0)]*N for _ in range(K)]
        for a in range(1,len(p)):
            for k in range(K):
                gs=geo[a][k]
                for j in range(L):
                    gs[j]=(gs[j]+cur[k][j])*inverse[a]
                for i,j,c in mats[a]:
                    rhs[k][i]-=c*gs[j]
        for k in reversed(range(K)):
            if k+1<K:
                for i in range(N):rhs[k][i]-=(k+1)*rhs[k+1][i]
            row=rhs[k]
            # (n+1-A0)^{-1}, forward substitution by increasing weight
            for i in range(N):
                for j,c in zero_rows[i]:
                    row[i]+=c*row[j]
                row[i]/=n+1
        cur=rhs
        tn*=T
    while T<Tfinal:
        delta=min(Tfinal-T,(1-T)/2)
        vs=values.copy()
        inv=[delta/(a-T) for a in p]
        cumulative=[[0]*L for _ in p]
        for n in range(1,nmax+1):
            rhs=[m.mpf(0)]*N
            for a,row in enumerate(mats):
                gs=cumulative[a]
                for j in range(L):
                    gs[j]=(gs[j]+vs[j])*inv[a]
                for i,j,c in row:
                    rhs[i]-=c*gs[j]
            vs=[v/n for v in rhs]
            values=[v+w for v,w in zip(values,vs)]
        T+=delta
    return high-low+values[-1]


def stripped(z,digits=18):
    """C_ggg(z) stripped of singlet_factor. digits sets a numerical target, not an interval bound."""
    if not isinstance(digits,int) or digits<5: raise ValueError('choose digits >= 5')
    with m.workdps(max(m.mp.dps,digits+18,len(str(z))+10)):
        z=m.mpf(z)
        if not 0<z<1: raise ValueError('open interval required')
        guard=int(m.ceil(-m.log10(min(z,1-z))))
    dps=digits+20+10*guard
    nmax=int(m.ceil((digits+10+7*guard)*m.log(10)/m.log(2)))
    with m.workdps(dps):
        val=pure_series(z,nmax)
        if abs(val.imag)>m.mpf(10)**(-digits):raise ArithmeticError('Excessive imaginary remainder')
        return val.real


def Cggg(z,nc=3,charges=(2,-1,-1,2,-1),digits=18):
    """Pure ggg cut only, including electric charge and SU(Nc) factors."""
    try:
        from .amplitude_ggg import singlet_factor
    except ImportError:
        from amplitude_ggg import singlet_factor
    with m.workdps(max(m.mp.dps,digits+12)):
        return singlet_factor(nc,charges)*stripped(z,digits)
