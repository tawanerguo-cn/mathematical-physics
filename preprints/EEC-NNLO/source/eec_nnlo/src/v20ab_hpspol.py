"""Eliminate the ring analytically before changing the three parent variables."""
from flint import fmpq_mpoly_ctx,fmpq
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
R=fmpq_mpoly_ctx.get(('a','b','u','z'))
a,b,u,z=R.gens()
one=R.constant(1);zero=R.constant(0)
def polynomial(terms):
    return R.from_dict({(i,j,k,0):fmpq(n,d) for i,j,k,n,d in terms})
def data(p):
    return [[int(i),int(j),int(k),int(l),int(c.numerator),int(c.denominator)] for (i,j,k,l),c in p.terms()]
def moments():
    x=1-b
    L=z*x*(a+b)-(a-u)
    N=L*L+4*x*x*u*z*(1-z)
    K=2*x*z*(1-z)*(a+b)+(2*z-1)*L
    V=4*z*(1-z)*(1-a-b+u)*(a*b-u)
    m2=N*N*(K*K+V/2)
    m3=u*x*N*(K*K+3*V/2)*K
    m4=u*u*x*x*(K**4+3*K*K*V+3*V*V/8)
    q=2*z*x;r=2-q;c=u-a;d=-b-u
    return [m2,c*c*m2+2*q*c*m3+q*q*m4,c*d*m2+(q*d+r*c)*m3+q*r*m4,d*d*m2+2*d*r*m3+r*r*m4]
def project():
    raw=json.loads((ROOT/'data/v20ab_hspin.json').read_text(encoding='utf-8'))
    W=moments()
    output=[]
    for col in range(8):
        n=zero;d=one
        for i,f in enumerate(W):
            p,q=map(polynomial,raw[i][col])
            c=d.gcd(q)
            n=n*(q//c)+p*f*(d//c)
            d=d*(q//c)
        g=n.gcd(d)
        n=n//g;d=d//g
        print(col,len(n),d.factor(),flush=True)
        output.append([n,d])
    return output
if __name__=='__main__':
    p=project()
    (ROOT/'data/v20ab_hpspol.json').write_text(json.dumps([[data(n),data(d)] for n,d in p],separators=(',',':'))+'\n',encoding='utf-8')
