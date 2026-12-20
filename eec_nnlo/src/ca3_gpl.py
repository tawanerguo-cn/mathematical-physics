"""Weight-three GPL representation of the angular square-root term in ca3.
Pure basis 1, L=-log(w), D=Li2(w)-L log(1-w). See derivations/ca3.md.
"""
from collections import defaultdict
from mpmath import mp

try:
    from .amplitude_gpl import partial_factory
except ImportError:
    from amplitude_gpl import partial_factory

# On t=0,1,1/s,1+1/s,p0,p+,p-, where s=sqrt(z),
# W=-t(t-1)/((t-1/s)(t-1-1/s)), 1-W=(t-p+)(t-p-)/((t-1/s)(t-1-1/s)).
A=((1,0,0,-1),(1,0,1,-1),(1,0,2,1),(1,0,3,1),
   (2,1,2,1),(2,1,3,1),(2,1,5,-1),(2,1,6,-1))

def rows():
    return [
       {-1:2,0:mp.mpf(5)/2,1:-2+2*mp.zeta(2),2:-mp.mpf(5)/2+2*mp.zeta(2)},
       {-1:2,0:3,1:mp.mpf(23)/12,2:mp.mpf(7)/6,3:mp.mpf(1)/4},
       {-1:-2,-2:-2}]

def factors(z):
    s,c=mp.sqrt(z),mp.sqrt(1-z)
    p=(1+s)/(2*s)
    return (mp.zero,mp.one,1/s,1+1/s,p,p+mp.j*c/(2*s),p-mp.j*c/(2*s)),(1+s-c)/(2*s)

def reduce(z):
    """Exact IBP by partial fractions. P,Q solve R*F = d(P*F)/dt + sum Q_a*F/(t-p_a)."""
    p,T=factors(z)
    partial=partial_factory(p)
    R=[defaultdict(int) for _ in range(3)]
    P=[{} for _ in range(3)]
    Q=[[mp.zero]*3 for _ in p]
    for i,row in enumerate(rows()):
        for n,c in row.items():
            for k,d in partial((n,n,-n,-n,-1,0,0)).items():
                R[i][k]-=c*d*((-1)**(n%2))
    for i in (2,1,0):
        for (a,n),c in R[i].items():
            if n==-1:Q[a][i]+=c
            elif c!=0:P[i][a,n+1]=c/(n+1)
        for b,j,h,o in A:
            if i!=b:continue
            for (a,n),c in P[i].items():
                e=[0]*7
                e[max(a,0)]+=n
                e[h]-=1
                for k,d in partial(tuple(e)).items():
                    R[j][k]-=o*c*d
    return p,T,P,Q

def pure(z,nmax):
    """Reduced GPL primitive by a logarithmic Frobenius series then Taylor patches."""
    p,T,P,Q=reduce(z)
    M=[[(i,j,o) for i,j,b,o in A if b==a]+[(3,j,c) for j,c in enumerate(row) if c!=0]
       for a,row in enumerate(Q)]
    init=[1,mp.log((1+mp.sqrt(z))/z),0,0]
    K=4
    coeff=[init]+[[mp.zero]*4 for _ in range(K-1)]
    for k in range(1,K):
        for i,j,o in M[0]:coeff[k][i]+=o*coeff[k-1][j]/k
    # Constant part of P*F at lower endpoint, including negative powers.
    low=sum(init[i]*c*(-p[a])**n for i,row in enumerate(P) for (a,n),c in row.items() if a>0)
    t=mp.mpf('0.5')
    S=[0]*4
    power=1
    inv=[0]+[1/a for a in p[1:]]
    gs=[[[mp.zero]*3 for k in range(K)] for _ in p]
    logs=[mp.log(t)**k for k in range(K)]
    for n in range(nmax+1):
        low+=sum(c*coeff[0][i] for i,row in enumerate(P) for (a,j),c in row.items() if a==0 and j==-n)
        for i in range(4):S[i]+=power*sum(logs[k]*coeff[k][i] for k in range(K))
        rhs=[[mp.zero]*4 for _ in range(K)]
        for a in range(1,len(p)):
            for k in range(K):
                for j in range(3):gs[a][k][j]=(gs[a][k][j]+coeff[k][j])*inv[a]
                for i,j,o in M[a]:rhs[k][i]-=o*gs[a][k][j]
        for k in reversed(range(K)):
            for i in range(4):
                if k+1<K:rhs[k][i]-=(k+1)*rhs[k+1][i]
                for l,j,o in M[0]:
                    if l==i:rhs[k][i]+=o*rhs[k][j]
                rhs[k][i]/=n+1
        coeff=rhs
        power*=t
    while t<T:
        h=min((1-t)/2,T-t)
        ratio=[h/(a-t) for a in p]
        g=[[mp.zero]*3 for _ in p]
        C=S[:]
        for n in range(1,nmax+1):
            B=[mp.zero]*4
            for a,row in enumerate(M):
                for j in range(3):g[a][j]=(g[a][j]+C[j])*ratio[a]
                for i,j,o in row:B[i]-=o*g[a][j]
            C=[b/n for b in B]
            S=[x+y for x,y in zip(S,C)]
        t+=h
    high=sum(c*S[i]*(T-(p[a] if a>=0 else 0))**n for i,row in enumerate(P) for (a,n),c in row.items())
    return (high-low+S[3])/(12*z*z*mp.sqrt(z))

def radial(h,z):
    """Independent one-dimensional check of the rational IBP + GPL step."""
    r=mp.sqrt(1-z*(1-h*h))
    w=z*(1-h*h)/(1+r)**2
    L=-mp.log(w)
    D=mp.polylog(2,w)-L*mp.log1p(-w)
    return sum(value*c*w**n for value,row in zip((1,L,D),rows()) for n,c in row.items())/(12*z*z*r)
