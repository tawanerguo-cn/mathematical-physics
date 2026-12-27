"""Exact checks for the two zero-frequency tables and their auxiliary shells (§144)."""
import argparse
from math import comb
from pathlib import Path

import sympy as sp

from common import RESULTS, save_result


def weight(a,n):
    if n == 0:
        return int(a == 0)
    return comb(a-1,n-1) if 1 <= n <= a else 0


def check_tables():
    # Represent eta^(-a) (eta/(1-eta))^n by multiplying n copies of
    # eta+eta^2+... . Additional eta^(-j) terms come from the direction pole.
    degree = 20
    p = [1] + [0]*degree
    count = terms = relative = 0
    for n in range(9):
        for a in range(degree+1):
            assert p[a]==weight(a,n)
            count += 1
            for i in range(n+1):
                # (135.17) has an overall 2 pi i/b. The (-1)^i is
                # required by v_g=-U/g_tilde, including the n=0 case.
                ww = weight(a,n) if n==0 else -(-1)**(i+1)*weight(a,n)
                assert ww == (-1)**i*p[a]
                relative += 1
        for j in range(13):
            for a in range(n+1):
                # Coefficient of h^j after CT of 1/(1-h/eta).
                # Compare with direct substitution eta=h.
                value = p[a+j]
                rhs = sp.expand_func(sp.binomial(n+(a+j-n)-1,a+j-n)) if a+j>=n else 0
                if n==0:
                    rhs = int(a+j==0)
                assert value == rhs
                terms += 1
        p = [sum(p[:i]) for i in range(degree+1)]
    return dict(cutoff=degree,weight_checks=count,ww_sign_checks=relative,
                substitution_checks=terms)


def shells():
    def add(*vs):
        return tuple(map(sum,zip(*vs)))
    def mul(a,v):
        return tuple(a*t for t in v)
    def dot(v,w):
        return sp.cancel(v[0]*w[1]+v[1]*w[0]-2*v[2]*w[2]-2*v[3]*w[3])
    def ray(x,y):
        return 1,x*x+y*y,x,y
    def hard(m,x,y):
        return (x*x+y*y)/m,m,x,y
    def zero(x):
        return sp.cancel(x)==0
    def equal(v,w):
        return all(zero(x-y) for x,y in zip(v,w))
    rat=sp.Rational
    a=hard(rat(2,5),rat(1,3),rat(-1,5))
    b=hard(rat(3,5),rat(-2,7),rat(1,4))
    step=rat(1,7)
    r=step**2
    e=ray(step,0)
    J=rat(2,3)
    count=zero_g=0
    for va,vb in [(rat(2,5),rat(3,7)),(rat(3,8),rat(1,2))]:
        v0=add(mul(va,a),mul(vb,b))
        f=sp.cancel(va*vb*dot(a,b)/dot(v0,e))
        p=mul(f,e)
        N=add(v0,mul(-1,p))
        ap=mul(1-r*va,a)
        bp=mul(1-r*vb,b)
        assert zero(dot(N,N))
        for s in [0,rat(-1,4),rat(-1,2),rat(1,5)]:
            for sign in (1,-1):
                nj=ray((1+s)*step,sign*sp.I*step*s)
                dn=add(nj,mul(-1,e))
                assert zero(dot(dn,dn)) and zero(dot(dn,e))
                q=mul(J,nj)
                for placement,ref in [("D+",ap),("D-",a),("W",N)]:
                    eta=sp.cancel(-dot(ref,dn)/dot(ref,e))
                    k=mul(f/(1-eta),add(mul(eta,e),dn))
                    q1=add(q,mul(r,p),mul(r,k))
                    assert equal(add(p,k),mul(f/(1-eta),nj))
                    assert zero(dot(k,k)) and zero(dot(ref,k))
                    assert zero(dot(q1,q1)) and zero(dot(p,k))
                    al,ar,n=ap,a,N
                    if placement=="D+":
                        al=add(ap,mul(-r,k))
                    elif placement=="D-":
                        ar=add(a,mul(r,k))
                    else:
                        n=add(N,mul(-1,k))
                    assert all(zero(dot(v,v)) for v in (al,ar,n))
                    assert equal(add(q1,al,bp,mul(r,n)),add(q,ar,b))
                    count+=1
                    zero_g+=int(all(zero(t) for t in k))
    return dict(configurations=count,zero_momentum=zero_g,nonzero_momentum=count-zero_g)


def compute():
    return {"tables":check_tables(),"shells":shells()}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS)
    args=p.parse_args()
    out=compute()
    save_result("zero_g_ward.json",out,args.out)
    print(out)

