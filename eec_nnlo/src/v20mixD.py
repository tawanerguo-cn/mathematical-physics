"""Connected double-soft angular moment for the mixed FFA 4D regulator."""
from v20edgeB2 import z as w,X,Y,P,Q,U,S,Z2,Z3,Z4,integrate
import sympy as s
from pathlib import Path
from functools import lru_cache
import json
ROOT=Path(__file__).resolve().parents[1]
v=s.Symbol('nu')
def coeff(f,n=5):
    return [s.expand(f).coeff(v,j)for j in range(n)]
def gammaexp(logs,n):
    out=[s.S.One]
    for k in range(1,n+1):out.append(s.expand(sum(i*logs.get(i,0)*out[k-i] for i in range(1,k+1))/k))
    return sum(t*v**j for j,t in enumerate(out))
def endpoint():
    # nu T(w=1,nu). The finite-part prescription contributes T(1,nu)/nu.
    a=2*v
    f=2-2*a/(1+2*a)+a*(1+a)*(1-2*v)/(2*(1+2*a)*(3+2*a)*(1-v))
    G=gammaexp({k:(2**k-2)*(1-(-2)**k)*s.zeta(k)/k for k in [2,3,4]},4)
    return coeff(G*s.series(f,v,0,5).removeO())
def mul(a,b,n=4):
    return [sum(a[j]*b[k-j]for j in range(k+1))for k in range(n)]
def regular():
    h=1-w
    D=Z2-P-X*Y
    R=Z3+Z2*Y-Y*D-Y**2*X/2-Q
    # Taylor rows of nu M_j, a=2nu.
    M=[1,-X,-4*Z2,4*(4*Z3+Z2*X-X*P-2*S)]
    L=[0,-X/h,-4*P/h,4*(Z2*X-X*P-2*S+4*Q)/h]
    N=[((1+w)*(L[j]+4*L[j-1])-2*M[j-1])/h**2 if j else 0 for j in range(4)]
    N=mul(N,[1,-2,4,-8])
    # F_1 and F_2 have had (1-w)^(-1+2nu) taken out.
    F=[1,0,D,-2*R]
    G=[1,0,D,2*R]
    K=[1+w,-2*w,(1+w)*D-2*w-2*h*Y,0]
    A=[m-(1+w)*l/2 for m,l in zip(M,L)]
    B=[(1+w)*a-2*w*l for a,l in zip(A,L)]
    C=[q+w*r for q,r in zip(mul(B,G),mul(N,K))]
    exp=lambda t:[t**k/s.factorial(k)for k in range(4)]
    a=mul(C,exp(X/2+2*Y))
    b=mul(mul(A,F),exp(X/2))
    return [2*(x/h-y)/w for x,y in zip(a,b)]
@lru_cache(None)
def solve():
    B=[0]+[integrate(f)for f in regular()]
    end=endpoint()
    tot=[s.factor(b+e)for b,e in zip(B,end)]
    g2=coeff(gammaexp({k:2*(-2)**k*s.zeta(k)/k for k in [2,3,4]},4))
    D=[s.expand(y/4) for y in mul(tot,g2,5)]
    return dict(fp=B,endpoint=end,angular=tot,D=D)
if __name__=='__main__':
    ans={k:list(map(str,p))for k,p in solve().items()}
    print(ans,flush=True)
    (ROOT/'results/v20mixD.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
