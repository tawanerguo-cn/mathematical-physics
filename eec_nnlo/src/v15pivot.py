"""Eliminate any two-body Schwinger parameter at fixed Euler angle.
One-dimensional polynomial reconstruction of source coefficients (exact Q).
"""
from v15kernel import *
from flint import fmpq_poly
from scipy.special import roots_jacobi
from collections import Counter
def build(pair,r,u,N,edge):
    assert edge.bit_count()==2
    n=max(sum(e)for e,q in N.terms())
    def sample(k):
        return jets(pair,r,{**u,edge:Q(k)},N)
    tab=[sample(k) for k in range(n+2)]
    base=tab[0][0];slope=tuple(x-y for x,y in zip(tab[1][0],base))
    assert all(tuple(a+l*b for a,b in zip(base,slope))==row[0]for l,row in enumerate(tab))
    x=fmpq_poly([0,1])
    L=[prod((x-j)/(k-j)for j in range(n+1)if k!=j) for k in range(n+1)]
    out={}
    for key in set().union(*(row[1] for row in tab)):
        P=sum(p*row[1].get(key,0) for p,row in zip(L,tab))
        assert P.degree()<=sum(key) and P(n+1)==tab[-1][1].get(key,0)
        for l,b in enumerate(P.coeffs()):
            if b:out[key+(l,)]=b
    return base,slope,out,tab
def integral(data,d,t,h):
    base,slope,out,_=data
    def line(v):
        D,T,V=map(val,v)
        return D,(1-t)*T+t*V
    D,K=line(base);A,B=line(slope)
    n=2*h+1
    @lru_cache(None)
    def f(i,m,l):
        p=h+1-i;q=n+m;w=d+l
        g=D**p/K**q*(K/B)**w/mp.gamma(d)
        if A==0:return g*mp.beta(w,q-w)
        return g*mp.beta(w,q-p-w)*mp.hyp2f1(-p,w,q-p,1-A*K/(D*B))
    return mp.fsum(val(b)*mp.binomial(h+1,i)*(-1)**(j+k)*mp.rf(n,j+k)/factorial(j)/factorial(k)*(1-t)**j*t**k*f(i,j+k,l)for (i,j,k,l),b in out.items())
def run():
    mp.dps=32
    c,w,E,N=next(rrblocks('RRg'))
    r=[Q(2,9),Q(1,3),Q(4,9)]
    u={m:Q(i+1,3) for i,m in enumerate(sorted(set(E)))}
    rows=[]
    for pair,edge in [((0,1),5),((0,2),5),((0,2),18),((1,3),5)]:
        tab=build(pair,r,u,N,edge)
        h=mp.mpf('3.35');t=mp.mpf('.42')
        d=E.count(edge);ans=integral(tab,d,t,h)
        # Numerical integration in u itself, using exact polynomial coefficients.
        def raw(x):
            D,T,V=[val(a)+val(b)*x for a,b in zip(tab[0],tab[1])]
            K=(1-t)*T+t*V
            return x**(d-1)/mp.gamma(d)*mp.fsum(y*x**l*D**(h+1-i)/K**(2*h+1+m)for (i,m,l),y in terms.items())
        terms=Counter()
        for (i,j,k,l),b in tab[2].items():
            terms[i,j+k,l]+=val(b)*mp.binomial(h+1,i)*(-1)**(j+k)*mp.rf(2*h+1,j+k)/factorial(j)/factorial(k)*(1-t)**j*t**k
        ref=mp.quad(raw,[0,1,mp.inf])
        err=abs(ref/ans-1)
        print(pair,edge,ans,err,flush=True)
        assert err<1e-24
        rows.append(dict(pair=pair,edge=edge,value=str(ans),relative=float(err)))
    Path('results/v15pivot.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
