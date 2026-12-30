"""Positive Newton charts for the PG sphere masters."""
from v20ab_rrfan import F,standard,refine,order,dot,det,Fraction,prod
from itertools import product
from functools import lru_cache
def atlas(swap,b,c):
    I,T,H=[F((x,)) for x in standard(3)]
    e=F(((0,0,0),))
    t,sm=(e,T)if b else(T,e)
    h,r=(e,H)if c else(H,e)
    A,B,W,m=I*t,t,I*t*t,sm
    if swap:A,B=B,A
    high=h+r*(A+B+W)
    u=h*m
    mu=A+u
    d=h*(A+m)*mu
    D=h*high+r*W
    C=(h*B*(A+m+mu)+r*r*m*W)
    E=C+h*B*B+W*B
    roots=[None,u,W]
    chi=[d/(mu*mu),D/(high*high)]
    for j,v in enumerate(roots):
        a,b0=(h*B+v,B+v)if v else(h*B,B)
        chi.append(a/b0)
        if v:
            chi.extend([d*a*b0/((C+mu*v)**2),D*a*b0/((E+high*v)**2)])
        else:chi.extend([d*a*b0/(C*C),D*a*b0/(E*E)])
    args=list(chi)+[u,A,B,W,m,A+m,B+m,B+W,mu,high,C,D,E]
    groups=sorted({a for f in args for a in (f.num,f.den)if len(a)>1},key=lambda x:(len(x),x))
    charts=[standard(3)]
    for f in groups:charts=[c0 for M in charts for c0 in refine(f,M)]
    assert sum(Fraction(det(M),prod(sum(a)for a in M))for M in charts)==1
    for M in charts:
        for f in groups:
            os=[order(f,v)for v in M]
            assert any(all(dot(k,v)==a for v,a in zip(M,os))for k in f)
        rates=[[g.val(v)for v in M]for g in chi]
        assert min(min(x)for x in rates)>=0
        yield dict(swap=swap,bits=[0,b,c],M=M,mass=[u.val(v)for v in M],chi=rates)
@lru_cache(None)
def charts():
    return [e for j in product(range(2),repeat=3)for e in atlas(*j)]
if __name__=='__main__':
    print(len(charts()))
    for i,e in enumerate(charts()):print(i,e['swap'],e['bits'][1:],e['M'],e['mass'])

