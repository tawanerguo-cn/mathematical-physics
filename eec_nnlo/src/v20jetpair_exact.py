"""Exact MZV expansion through b^1, in the convention b=-epsilon."""
import sympy as s
from itertools import product
from math import comb
from collections import defaultdict,Counter
from functools import lru_cache
from v20jetpair import read,split
from v20input import results,colors
import json,time

N=6
zero=[s.S.Zero]*(N+1)
def mul(*args):
    x=[s.S.One]+zero[1:]
    for y in args:
        x=[s.expand(sum(x[j]*y[i-j]for j in range(i+1)))for i in range(N+1)]
    return x

def add(x,y,f=1):
    return [s.expand(a+f*b) for a,b in zip(x,y)]
@lru_cache(None)
def gamma_ratio(A,B):
    """Product Gamma(1+x b) for x in A divided by B, Euler linear part suppressed."""
    q=[0,0]+[(-1)**i*s.zeta(i)*(sum(x**i for x in A)-sum(x**i for x in B)) for i in range(2,N+1)]
    z=[s.S.One]
    for i in range(1,N+1):z.append(s.expand(sum(z[i-j]*q[j] for j in range(1,i+1))/i))
    return z

@lru_cache(None)
def rfshift(P,i,Q,j):
    """(Pb)_i (Qb)_j/((P+Q)b)_{i+j}; no uncancelled negative powers."""
    assert i>=0 and j>=0
    if i+j==0:return mul()
    z=[s.Rational((P if i else 1)*(Q if j else 1),P+Q)]+zero[1:]
    if i*j:z=zero[:1]+z[:-1]
    for r,n in ((P,i),(Q,j)):
        for k in range(1,n):z=mul(z,[k,r]+zero[2:])
    for k in range(1,i+j):z=mul(z,[s.Rational(-(P+Q),k)**m/k for m in range(N+1)])
    return z

@lru_cache(None)
def beta(A,B):
    """b times B(A,B)."""
    a,p=A;b,q=B
    return [t*s.Rational(p+q,p*q)for t in mul(gamma_ratio((p,q),(p+q,)),rfshift(p,a,q,b))]

@lru_cache(None)
def mzv():
    from moments_euler import indices,letters,stuff,shuffle
    known={():s.S.One,(0,):s.S.Zero,(1,):s.S.Zero}
    for n in range(2,N+1):
        W=[(0,)+w+(1,)for w in product((0,1),repeat=n-2)]
        mat=[]
        def row(d,v=0):
            assert all(w in W or not z for w,z in d.items())
            mat.append([d.get(w,0)for w in W]+[v])
        for i in range(2,n//2+1):
            for u in product((0,1),repeat=i-2):
                u=(0,)+u+(1,)
                for v in product((0,1),repeat=n-i-2):
                    v=(0,)+v+(1,)
                    rhs=known[u]*known[v]
                    row(shuffle(u,v),rhs)
                    row({letters(t):k for t,k in stuff(indices(u),indices(v)).items()},rhs)
        if n>2:
            for u in product((0,1),repeat=n-3):
                u=(0,)+u+(1,)
                d=Counter(shuffle((1,),u))
                d.subtract({letters(t):k for t,k in stuff(indices(u),((1,1),)).items()})
                row(d)
        for u in W:
            v=tuple(1-x for x in u[::-1])
            d=Counter({u:1});d[v]-=(-1)**n
            row(d)
        row({(0,)*(n-1)+(1,):1},-s.zeta(n))
        R,piv=s.Matrix(mat).rref()
        assert tuple(piv)==tuple(range(len(W))),(n,piv,len(W))
        for j,w in enumerate(W):known[w]=s.expand(R[j,-1])
    @lru_cache(None)
    def G(w):
        if w in known:return known[w]
        assert w[-1]==0
        D=shuffle((0,),w[:-1])
        return -sum(d*G(v)for v,d in D.items()if v!=w)/D[w]
    return G

@lru_cache(None)
def shifted(i,P,j,Q):
    """G_{Pb+i,Qb+j}(y) divided by B(Pb,1+Qb), as two Euler basis elements."""
    assert i>=0 and j>=1
    out=defaultdict(lambda:zero)
    for k in range(j):
        c=(-1)**k*comb(j-1,k)
        r=i+k
        out[1,-r]=add(out[1,-r],mul(),c)
        for l in range(r):
            # ratio B(Pb+l,1+Qb)/B(Pb,1+Qb)
            v=[w*s.Rational(P+Q,Q)for w in rfshift(P,l,Q,1)]
            out[0,l-r]=add(out[0,l-r],v,-c)
    return dict(out)

@lru_cache(None)
def basis(T,S,A):
    M=s.zeros(1);B=s.zeros(1)
    for P,Q in A:
        D=s.Matrix([[0,0],[P+Q,-P-Q]])
        E=s.Matrix([[0,0],[-P-Q,Q]])
        M=s.kronecker_product(M,s.eye(2))+s.kronecker_product(s.eye(len(M[:,0])),D)
        B=s.kronecker_product(B,s.eye(2))+s.kronecker_product(s.eye(len(B[:,0])),E)
    m=M.rows
    return M+T*s.eye(m),B+S*s.eye(m)
@lru_cache(None)
def integ(T,S,A,j):
    M,B=basis(T,S,A)
    if j==-1:
        G=mzv()
        u=s.ones(M.rows,1)
        assert M*u==T*u
        out=[u/T]
        for k in range(1,N+1):
            v=s.zeros(M.rows,1)
            for w in product((0,1),repeat=k-1):
                z=G((0,)+w)
                if not z:continue
                p=u
                for i in w[::-1]:p=(M,B)[i]*p
                v+=p*z
            out.append(v.applyfunc(s.expand))
        return out
    if j>=0:
        source=integ(T,S,A,j-1)
        a,C,d,D=j,M,j+1,M+B
    else:
        source=integ(T,S,A,j+1)
        a,C,d,D=j+2,M+B,j+1,M
    out=[]
    for i,r in enumerate(source):
        v=r*a
        if i:v+=C*source[i-1]-D*out[-1]
        out.append((v/d).applyfunc(s.expand))
    return out

@lru_cache(None)
def energy(J,t):
    """Coefficient list for b^3 times the energy integral."""
    F,u,v,G=split(J,t)
    pref=mul(*(beta(a,b)for a,b in F))
    if not G:return pref
    a,T=u;d,S=v
    A=tuple((p[1],q[1])for p,q in G)
    pref=mul(pref,*(beta((0,P),(1,Q))for P,Q in A))
    phi={(0,0):mul()}
    for (i,P),(j,Q) in G:
        H=defaultdict(lambda:zero)
        for (t,l),V in phi.items():
            for (s0,r),W in shifted(i,P,j,Q).items():
                H[2*t+s0,l+r]=add(H[2*t+s0,l+r],mul(V,W))
        phi=H
    total=zero
    for (i,m),V in phi.items():
        for l in range(d):
            val=[z[i]for z in integ(T,S,A,a-1+m+l)]
            total=add(total,mul(val,V),(-1)**l*comb(d-1,l))
    return mul(total,pref)

def angular(typ):
    r=(gamma_ratio((1,1,-2),(3,)) if typ==3 else gamma_ratio((1,1,1,-1,-1),(2,2)))
    return [8*typ*x for x in mul(r,[(-1)**i for i in range(N+1)])]

def evaluate():
    tab,recs,graphs=read()
    grouped=defaultdict(lambda:zero)
    for (J,typ,X,c),v in tab.items():
        ans=mul(energy(J,X),[s.Rational(str(v[i]))for i in range(N+1)])
        grouped[J,typ,c]=add(grouped[J,typ,c],ans)
    sums=defaultdict(lambda:zero)
    for (J,typ,c),row in grouped.items():
        sums[c]=add(sums[c],mul(row,angular(typ)))
    return sums,grouped,recs,graphs

def planar(vals):
    # In the ratio CA/CF=2 the nonnested groups cancel before integrating x.
    from v20jetpair import Poly,add as affine
    tab,_,_=read()
    D=defaultdict(Poly)
    for (J,k,X,c),v in tab.items():D[J,k,X]+=v*2**c
    b=s.Symbol('b')
    def lift(T):return s.rf(1+T[1]*b,T[0]-1)
    r=0
    for (J,k,X),v in D.items():
        if not v:continue
        assert J==(5,13)and k==3
        F=split(J,X)[0]
        r+=s.prod(lift(a)*lift(d)/lift(affine(a,d))for a,d in F)*sum(s.Rational(str(x))*b**j for j,x in enumerate(v.coeffs()))
    pref=s.factor(24*r/((1+b)*b**2))
    # Cross-check all orders shown by the closed ratio, after removing poles.
    gamma=gamma_ratio((1,1,-2,2,2,2,2),(3,8))
    num,den=s.fraction(s.cancel(pref*b**3))
    P=s.Poly(num,b);Q=s.Poly(den,b)
    rr=[]
    for i in range(N-1):
        rr.append((P.nth(i)-sum(Q.nth(j)*rr[i-j] for j in range(1,i+1)))/Q.nth(0))
    series=mul(gamma,zero[:2]+rr)
    assert all(s.expand(x-sum(2**c*y[j] for c,y in vals.items()))==0 for j,x in enumerate(series))
    return dict(combination='FFF + 2 FFA + 4 FAA',nested_only=True,prefactor=str(pref),gamma_numerator=[1,1,-2,2,2,2,2],gamma_denominator=[3,8],gamma_definition='Gamma(1+j*b)',exponential='exp(-3*EulerGamma*b)',values=list(map(str,series)))

def dump():
    t=time.time()
    sums,grouped,recs,graphs=evaluate()
    print('seconds',time.time()-t,flush=True)
    for c,L in sorted(sums.items()):print(colors[c],L)
    out=dict(scope='K3q;4, I empty only, b=-epsilon. 8 exp(-3 gamma b)/(h Gamma(h)^3), angular measure (Gamma(h)/pi^h)^2.',powers=list(range(-5,N-4)),values={colors[c]:list(map(str,v))for c,v in sorted(sums.items())},numeric={colors[c]:[str(x.evalf(46))for x in v]for c,v in sorted(sums.items())},records=[(J,k,n)for (J,k),n in sorted(recs.items())],angular=[(D,k,n)for (D,k),n in sorted(graphs.items())],terms=[(J,k,colors[c],list(map(str,mul(v,angular(k)))))for (J,k,c),v in sorted(grouped.items())])
    out['planar']=planar(sums)
    (results/'v20jetpair.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':dump()
