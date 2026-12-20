"""Exact shared-leg parameter elimination followed by a Lauricella function.
All pairs are zero-based. No regulator besides h. Interior convergence tests.
"""
from v15pivot import *
from math import comb
def star(pair,r,u,N,edges):
    assert all(e.bit_count()==2 and e&(1<<pair[0]) for e in edges)
    n=max(sum(e)for e,q in N.terms());b=len(edges)
    def sample(v):
        return jets(pair,r,{**u,**dict(zip(edges,map(Q,v)))},N)
    # Tensor Newton basis on the simplex of total degree <=n.
    tab={x:sample(x) for x in product(range(n+1),repeat=b)if sum(x)<=n}
    base=tab[(0,)*b][0]
    slopes=[tuple(x-y for x,y in zip(tab[tuple(int(i==j)for j in range(b))][0],base)) for i in range(b)]
    x=fmpq_poly([0,1])
    basis=[(prod((x-i)for i in range(k))/factorial(k) if k else fmpq_poly([1]))for k in range(n+1)]
    out={}
    for a in tab:
        diff={}
        for e in product(*(range(i+1)for i in a)):
            sign=prod((-1)**(i-j)*comb(i,j) for i,j in zip(a,e))
            for t,v in tab[e][1].items():diff[t]=diff.get(t,0)+v*sign
        for l in product(*(range(i+1)for i in a)):
            fac=prod(basis[i][j]for i,j in zip(a,l))
            if not fac:continue
            for t,v in diff.items():
                if not v:continue
                assert sum(a)<=t[1]+t[2]
                out[t,l]=out.get((t,l),0)+v*fac
    test=tuple(range(2,2+b));p,ref=sample(test)
    assert tuple(v+sum(t*y[j] for t,y in zip(test,slopes))for j,v in enumerate(base))==p
    assert not any(y[0] for y in slopes)
    for (t,l),v in out.items():ref[t]=ref.get(t,0)-v*prod(x**i for x,i in zip(test,l))
    assert not any(ref.values())
    return base,slopes,{k:v for k,v in out.items()if v}
def FD(a,c,B,X):
    # Real arguments <1. A Mobius transformation maps even negative ones to [0,1).
    a=mp.convert(a);c=mp.convert(c)
    m=min([mp.zero]+list(X));scale=1-m
    xx=[(x-m)/scale for x in X]+[-m/scale]
    bb=list(B)+[c-sum(B)]
    # H=prod(1-x_i t)^(-b_i). D H'=R H. Coefficients require bounded memory.
    D=[mp.one];R=[]
    for x,b in zip(xx,bb):
        if not x:continue
        R=[(R[j] if j<len(R)else 0)-(x*R[j-1] if j else 0)+x*b*d for j,d in enumerate(D)]
        D=[y-x*z for y,z in zip(D+[0],[0]+D)]
    if not R:return scale**(-a)
    y=[mp.one];w=mp.one;v=mp.one
    for n in range(1,100001):
        g=sum((R[j]-(n-j-1)*D[j+1])*y[j]for j in range(len(y)))/n
        y=([g]+y)[:len(R)]
        w*=(a+n-1)/(c+n-1)
        v+=g*w
        if n>15 and max(map(abs,y))*abs(w)<mp.eps*abs(v)*(1-max(xx)):return scale**(-a)*v
    raise ArithmeticError('Lauricella series slow: use higher precision and Euler quadrature')
def total(data,d,z,h,angular=False):
    base,slopes,out=data
    n=2*h+1
    D,T,V=map(val,base)
    @lru_cache(None)
    def part(j,k,l):
        q=n+j+k
        a=[i+x for i,x in zip(d,l)];s=sum(a)
        f=mp.gamma(q-s)/mp.gamma(q)*mp.fprod(mp.rf(i,x)for i,x in zip(d,l))
        B=[q-s];X=[z*(1-V/T)];power=0;f*=T**(s-q)
        for t,v in zip(slopes,a):
            _,A,U=map(val,t)
            if A:
                B.append(v);X.append(z*(1-U/A));f*=A**(-v)
            else:
                power+=v;f*=(z*U)**(-v)
        if angular:
            def fun(x):
                return x**(n-1+k-power)*(1-x)**(4*h-2)*(1-z*x)**j*mp.fprod((1-y*x)**(-b)for y,b in zip(X,B))
            return f*z**k*mp.quad(fun,[0,1])/mp.beta(n,4*h-1)
        return f*sum((-1)**l0*comb(j,l0)*z**(k+l0)*mp.beta(n+k+l0-power,4*h-1)/mp.beta(n,4*h-1)*FD(n+k+l0-power,6*h+k+l0-power,B,X) for l0 in range(j+1))
    factor=(mp.gamma(2*h)/mp.gamma(h))**3*mp.gamma(n)**2/(2*mp.gamma(h)*mp.gamma(6*h))*(z*(1-z))**(h-1)
    return factor*mp.fsum(val(v)*mp.binomial(h+1,i)*D**(h+1-i)*(-1)**(j+k)*mp.rf(n,j+k)/factorial(j)/factorial(k)*part(j,k,l)for ((i,j,k),l),v in out.items())
def run():
    mp.dps=31
    _,_,E,N=next(rrblocks('RRg'))
    r=[Q(2,9),Q(1,3),Q(4,9)]
    h=mp.mpf('3.35');z=mp.mpf('.53')
    u={m:Q(i+1,3)for i,m in enumerate(sorted(set(E)))}
    # Two physical RRg traces, including a two-edge interference.
    rows=[]
    for pair,es in [((0,2),[5]),((0,3),[5]),((0,2),[5,9]),((0,1),[5,9])]:
        if len(es)==2:
            _,_,E,N=next(v for v in rrblocks("RRg") if v[2]==(5,9,13,13,18,18))
            u={m:Q(i+1,3) for i,m in enumerate(sorted(set(E)))}
        a=star(pair,r,u,N,es);d=[E.count(m) for m in es]
        value=total(a,d,z,h)
        diff=abs(total(a,d,z,h,True)/value-1)
        print(pair,es,value,diff,flush=True)
        assert diff<1e-23
        rows.append(dict(pair=pair,edges=es,trace=str(value),error=float(diff),ext=E))
    Path('results/v15star.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
