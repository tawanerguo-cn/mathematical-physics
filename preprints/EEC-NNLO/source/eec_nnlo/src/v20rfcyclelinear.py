"""All integer shifts of the irreducible RR chain after subtracting adjacent edges."""
from v20rfcycleall import *
from v20cycle import Expr
from v20rfringjob import chosen,select,fname
from v20jfull_linear import lower
from math import factorial as fact
def parameters(S):
    """Covariance is given in half-variance units before contracting the measured D."""
    if isinstance(S,TCycle):
        X,Y=S.k+S.ell*S.p,S.ell*S.q
        U,V=S.p,S.q
        aa=S.w+S.ell**2*S.v
        ab=S.ell*S.v;bb=S.v
    else:
        X,Y,U,V=S.A0,S.A1,S.B0,S.B1
        aa,ab,bb=S.AA,S.AB,S.BB
    r=S.r-X-Y;s=S.z-U-V
    T=S.eta-S.xi
    mu=X-Y-T*r;nu=V-U+T*s
    return mu,nu,aa+r**2,-ab-r*s,bb+s**2
def pairings(m,l):
    for q in range(min(m,l)+1):
        for a in range((m-q)//2+1):
            for c in range((l-q)//2+1):
                i=m-q-2*a;j=l-q-2*c
                t=fact(m)*fact(l)//(fact(i)*fact(j)*fact(a)*fact(c)*fact(q))
                yield i,j,a,c,q,t*2**q
def moment(S,m,l):
    mu,nu,C,D,E=parameters(S)
    ans=Expr({})
    for i,j,a,c,q,r in pairings(m,l):
        k=a+c+q
        term=mu**i*nu**j*C**a*E**c*D**q*S.Det**(k-S.n-1)
        ans+=term*(gam(3+S.n-k)*r)
    return ans

def chain(S,data):
    """Terms still carrying E,F,Z; tree descendants are returned by lower(data)."""
    I,J=S.n,S.J
    C=defaultdict(Poly);cache={}
    for (X,D),p in reduce_rows(data).items():
        if not p:continue
        m,l=D[2],D[1]
        assert D==(-1,l,m,-1,-1)and m>=0 and l>=0
        r=X[2]+2-m;s=X[3]+2-l
        assert r>=0 and s>=0
        extra=sum(X)+5-2*I-len(J)
        if (m,l) not in cache:cache[m,l]=moment(S,m,l)
        u=S.x**(X[0]+2)*S.y**(X[1]+2)*S.r**r*S.z**s
        if isinstance(S,TCycle):
            u=u*S.keep**(X[3]+1)*S.U**(3-I+X[1])*S.S**(1-I)*S.E**(-5-extra)*S.W**(-len(J))
        else:
            u=u*S.H**(-X[3]-2)*S.S**(-4-I-extra)
            for W in S.W:u=u/W
        for k,v in (u*S.jac*cache[m,l]).D.items():
            C[k]+=(p*Poly(v.coeffs())).truncate(ctx.cap)
    return {k:v for k,v in C.items()if v}
