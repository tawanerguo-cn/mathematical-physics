"""Compare harmonic angular reduction against the independent four-state basis."""
from v20endFApoleang import angular,Q,zero0
from v20endFAang import ang
from collections import defaultdict
from math import prod

def eval0(X,E):return prod((a**h for a,h in zip(X,E)),start=Q(1))
def check(case,m,e,n,x,a,y):
    flip,orient=divmod(case,2)
    x,a,y=map(Q,(x,a,y))
    P=1+x
    A=1+a
    u,v=x/A,P*y
    w,d,q=(1/u,1/v,Q(1))if orient else (Q(1),1/v,1/u)
    M=x+A*P*y if not orient else 1+P*y
    N=(1+P*y if not orient else x+A*P*y)if flip else x+A
    L=x+A*(1+P*y)
    lhs,rhs=defaultdict(zero0),defaultdict(zero0)
    for (i,i0,i1,j,k,l,p),z in angular(case,m,e,n).items():
        g=2 if flip and i==1 else i
        lhs[g]+=z*eval0((x,P*y,A,N,L,M),(i0,i1,j,k,l,p))
    X=w/q
    C=w*q/(d*(w+q))
    for (i,*power),z in ang(m,-e,n).items():
        rhs[i]+=z*eval0((X,1+X,C,1+C,X+(1+X)*C,1+(1+X)*C),power)/(w+q)**n
    for i in set(lhs)|set(rhs):
        a1,a2=lhs[i],rhs[i]
        assert min(a1.prec,a2.prec)>=9
        assert all(a1[k]==a2[k] for k in range(9)),(case,m,e,n,i,a1,a2)
if __name__=='__main__':
    for case in range(4):
        for m0 in (-1,0,1,2)if case<2 else (-1,0,1):
            for e0 in (0,1,2):
                for n in (2,3,4):
                    m,e=(m0,e0)if case<2 else (-e0,-m0)
                    check(case,m,e,n,3,2,5)
                    check(case,m,e,n,'2/7','3/4','5/9')
    print('OK')
