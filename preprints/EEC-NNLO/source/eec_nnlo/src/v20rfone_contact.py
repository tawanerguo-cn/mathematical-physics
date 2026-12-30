"""Direct energy-face residue for the nominally scaleless A=012 sector.
Keep W^-rho and take the x2^-1+rho coefficient before rho -> 0.
"""
from v20rfone_data import *
from v20input import colors
from flint import fmpq_series as Rat,ctx
from math import prod,comb,factorial
import sympy as sy
from v20kq import expgen
from v20jetone_exact import mult

from v20rfone_gauss import R,Z,b,choose,betashift,rising,expand,terms
@lru_cache(None)
def wick(r,t):
    """<(-2 U.e)^r (-2 V.e)^t> = sum_i weight_i (U^2)^i (V^2)^(n-i).
    Quotient by (U-V)^2, because cancelling this edge leaves V scaleless.
    """
    assert (r+t)%2==0
    n=(r+t)//2
    res=defaultdict(Z)
    for j in range(r%2,1+min(r,t),2):
        i=(r-j)//2;l=(t-j)//2
        # isotropic moment, 2 U.V -> U^2+V^2.
        v=Q(factorial(r)*factorial(t),factorial(i)*factorial(l)*factorial(j))
        for k in range(j+1):res[i+k]+=v*comb(j,k)/rising(1+b,n)
    return dict(res)

@lru_cache(None)
def tensor(i,j,N):
    # z=sqrt(x2). z^(2N) coefficient in (-2z U.e+z^2)^i (-2z V.e+z^2)^j
    h=i+j-N
    if h<0 or 2*h>i+j:return {}
    out=defaultdict(Z)
    for r in range(max(0,2*h-j),min(i,2*h)+1):
        for u,v in wick(r,2*h-r).items():
            out[u,h-u]+=v*comb(i,r)*comb(j,2*h-r)
    return dict(out)

@lru_cache(None)
def bubble(m,L):
    # K^(-rho) generates (rho)_m. Strip G=Gamma(h)^2 Gamma(b) Gamma(-b)/Gamma(1+2b).
    if m==0:
        assert L<=0
        return factorial(-L)/rising(1+2*b,-L)
    if L<=0:return R()
    return -2*b*rising(1-2*b,L-1)/factorial(L-1)
@lru_cache(None)
def radial(m,K):
    # B(m+2b,K-m-2b) / B(1+2b,-2b).
    return (-1)**((m-1)%2)*rising(1-m-2*b,K-1)/factorial(K-1)

@lru_cache(None)
def angles(D,k,N):
    # t^N residual angular coefficient, excluding the common Gamma factors.
    U,V,E,F,M=D
    assert M==-1 and F>=0 and V>=0
    A=defaultdict(Z)
    for j in range(min(k,N+1)):
        # j is a power of t*A/s from the regulated mass. j>=k is scaleless.
        n=N-j
        for ell in range(2*n+1):
            m=ell+j
            fc=Q((-1)**m*factorial(m-1) if m else 1,factorial(ell)*factorial(j))
            for f in range(min(F,2*n-ell)+1):
                for e in range(2*n-ell-f+1):
                    if not choose(E,e):continue
                    for a in range(2*n-ell-f-e+1):
                        h=fc*choose(E,e)*choose(F,f)*choose(j-k,a)
                        K=k+a-j
                        for (r,t),v in tensor(a+e,f+ell,n).items():
                            L=m-V-F+f-t
                            g=bubble(m,L)
                            if not g:continue
                            l=1+U+E-e+r-L
                            A[l-K,a+ell,j]+=g*v*h*radial(l,K)
    return {key:v for key,v in A.items()if v}

@lru_cache(None)
def kernel(I,J,X,D):
    x,y,t,s=X
    N=sum(D)-t
    if D[4]>=0 or N<0:return {}
    assert set(J)<={3,7,12,13},J
    k=len(I);d=degree(I,J,X)
    a=J.count(7);c=J.count(12);g=J.count(13)
    out=defaultdict(Z)
    for n in range(N+1):
        for (h,w,j),v in angles(D,k,n).items():
            t0,t1=3+x+h,3+y+h+w
            for z in range(N-n+1):
                for l in range(N-n-z+1):
                    for r in range(N-n-z-l+1):
                        a13=N-n-z-l-r
                        q=choose(-a,z)*choose(-c,l)*choose(-g,a13)
                        if not q:continue
                        m=2+s-c-l-j
                        coeff=q*(-1)**r*rising(5-d+8*b,r)/factorial(r)
                        rest=5-d+r+g+a13-m
                        if g:
                            for key,tv in expand(t1,4,t0,4,((rest,6,m,2,g+a13),)).items():
                                out[key]+=3*coeff*tv*v
                        else:out[None]+=coeff*betashift(t0,4,t1,4)*betashift(m,2,rest,6)*v
    return {key:v for key,v in out.items()if v}

def pref(n,outer=False):
    return mult(expgen(lambda j:1+2**j+(0 if outer else 2*(-4)**j)+(-2)**j+(-6)**j-(1 if outer else 2)*(-8)**j,n),
                [sy.Rational(4,3)*(-1)**k for k in range(n+1)])
def evaluate(inputs,n=5,by_edges=True):
    G=defaultdict(lambda:defaultdict(Z))
    count=Counter()
    for i,I,J,P in inputs:
        if I not in ((7,),(7,7)):continue
        for c,k,X,D,m,d in P:
            assert sum(D[j]<0 for j in (1,3,4))<=1
            count[c]+=1
            if D[4]>=0 or sum(D)<X[2]:continue
            key=i,tuple(j for j,e in enumerate(D)if e<0) if by_edges else (),c
            for w,z in kernel(I,J,tuple(X),tuple(D)).items():G[key][w]+=z*Q(m,d)*b**k
    norm=pref(n);other=pref(n,True)
    A={key:mult(terms(v,n),norm if None in v else other)for key,v in G.items()}
    A={key:v for key,v in A.items()if any(v)}
    S={c:[sy.expand(sum((w[l]for (i,p,col),w in A.items() if col==c),sy.S.Zero))for l in range(n+1)]for c in range(len(colors))}
    return A,S,count
def reference():
    from v20jet4 import series
    def base():
        for i,(I,J,P) in enumerate(series()):
            yield i,tuple(I),tuple(J),P
    A,U,count=evaluate(base(),6)
    H=json.loads((results/'v20jthirteen_contact.json').read_text(encoding='utf8'))
    B={(d['id'],tuple(d['edges']),d['color']):[sy.sympify(d['b'].get(str(k),'0'))for k in range(-5,2)]for d in H['rows']}
    for key in sorted(set(A)|set(B)):
        diff=[sy.expand(x-y)for x,y in zip(A.get(key,[0]*7),B.get(key,[0]*7))]
        if any(diff):print(key,'got',A.get(key),'expected',B.get(key),'diff',diff,flush=True)
        assert not any(diff)
    return dict(groups=len(B),exact=True,counts=dict(count))
if __name__=='__main__':
    ref=reference()
    print(ref,flush=True)
    A,U,count=evaluate(source())
    print(U)
    (results/'v20rfone_contact.json').write_text(json.dumps(dict(N=1,reference=ref,counts=dict(count),powers=list(range(-5,1)),b=U,
        by_group=[[i,p,c,v]for (i,p,c),v in A.items()]),default=str,indent=1)+'\n',encoding='utf8')



