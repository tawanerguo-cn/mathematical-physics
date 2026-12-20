"""Angular tests independent of energy-ray reductions."""
from v20rfdbl import *
from v20rfdbl_ind import angular,pair_power,angular_moment,one
from v20rfdbl_dbl import cauchy,mass
from v20jetind import angular as old_angular,read as old_read
from v20jetdbl import mass as old_mass
from flint import fmpq_series as Rat
from itertools import product
from math import prod

def compare_n0():
    # Compare contractions before energy IBP on all independent N=0 input rows.
    T=old_read()
    old=old_angular(T)
    new=angular(((0,(7,11),J,c,k,tuple(x),tuple(D),Q(a,q))for J,P in T.items()
                for c,k,x,D,a,q in P),True)
    A={(o,(J[1:],c),i,K):v for (o,(J,c),i,K),v in new.items()}
    assert set(A)==set(old)
    assert all(A[k].coeffs()==p.coeffs()for k,p in old.items())
    return len(A)

def eval_rat(f,b):
    return sum(float(x)*b**j for j,x in enumerate(f.coeffs()))

def transverse():
    from scipy.special import roots_jacobi
    import numpy as np
    b=.002
    # Dimension 1+2b acts on the two components perpendicular to e.
    w,mu=roots_jacobi(9,b-1,b-1)
    mu=mu/sum(mu)
    worst=0.
    for z,r,y,s in [(.6,.7,-.3,.4),(-.9,.5,.2,.3)]:
        D=z*z+r*r;E=D-2*z+1
        U=y*y+s*s;V=U-2*y+1
        for m in range(5):
            cmp=np.sum(mu*(D+U-2*(z*y+r*s*w))**m)
            got=sum(eval_rat(f,b)*prod(x**k for x,k in zip([D,E,U,V],L))for L,f in pair_power(m).items())
            worst=max(worst,abs(cmp-got)/(1+abs(cmp)))
    assert worst<1e-11,worst
    return float(worst)

def inverted(i,j,t):
    val=[Rat([],prec=8)for _ in range(3)]
    for (n,u,w),c in cauchy(i,j).items():
        val[n]+=t**u*(1+t)**w*c
    return val

def verify_mass():
    for i in range(-5,6):
        for j in range(-4,8):
            assert mass(i,j).coeffs()==mass(j-i,j).coeffs()
            assert (mass(i,j)-mass(i,j+1)-mass(i+1,j+1)).coeffs()==[]
            if 0<=i<=j:assert mass(i,j).coeffs()==old_mass(i,j).coeffs()
            for t in [Q(2,3),Q(7,4)]:
                A=inverted(i,j,t)
                B=inverted(j-i-1,j,1/t)
                for p,q in zip(A,(B[0],B[2],B[1])):
                    assert (p*t-q).coeffs()==[],(i,j,t,p,q)
                C=inverted(i,j+1,t)
                D=inverted(i+1,j+1,t)
                assert all(not (p-q-r).coeffs()for p,q,r in zip(A,C,D)),(i,j,t)
    return 132

def point(N,X,D,t):
    # Exact unintegrated rational functions; this includes restored homogeneity.
    from v20jet4 import ang
    from itertools import combinations
    @lru_cache(None)
    def S(mask):return sum(X[j]for j in range(4)if mask>>j&1)
    @lru_cache(None)
    def H(mask):
        return sum(X[i]*X[j]*(1 if (i,j)==(0,1)else D[ang.index((i,j))])
                   for i,j in combinations(range(4),2)if mask>>i&1 and mask>>j&1)
    @lru_cache(None)
    def factor(x,d):
        return prod(y**n for y,n in zip(X+D,x+d))
    def evaluate(raw):
        T=defaultdict(Q)
        for k,I,J,P in raw:
            coeff=prod(H(i)for i in I)*prod(S(j)for j in J)
            for c,j,x,d,u,v in P:
                x=tuple(x);d=tuple(d)
                T[k,c]+=Q(u,v)*t**j*factor(x,d)*S(15)**degree(I,J,x)/coeff
        return dict(T)
    A=evaluate((I.count(15),I,J,P)for I,J,P in source(N))
    B=evaluate((k,I,J,P)for k,tag,I,J,P in records(N))
    assert A==B
    return len(A)

if __name__=='__main__':
    import sys
    report=dict(n0=compare_n0(),cross=transverse(),shifts=verify_mass())
    print(report,flush=True)
    if 'rows'in sys.argv:
        report['points']=[point(1,tuple(map(Q,X)),tuple(map(Q,D)),Q(t,17))
            for X,D,t in [([3,5,7,4],[4,2,7,9,3],2),([2,8,4,5],[5,5,3,8,4],-1)]]
        save(1,'checks',report)
        print(report,flush=True)

