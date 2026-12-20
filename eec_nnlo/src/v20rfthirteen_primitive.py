"""Integrate the 12 transfer fraction exactly before the w moments.

For n=2, z=vyU cancels the power of U in the measure. Substitute
t=1-q+vyUq inside its integral. The two limits give a regular and
a homogeneous copy of the w system respectively.
"""
import sys
from collections import defaultdict
from functools import lru_cache
from math import factorial
from v20rfthirteen_transfer import pieces,run,transfer
from v20rfthirteen_mv import evaluate,single,clean,sy,valdict,zero,beam
from v20rfthirteen_tri import b

@lru_cache(None)
def pref(m,r,k):
    assert 0<=k<=r and m>=0
    return b*factorial(r)/factorial(k)/beam.rising(1+m+2*b,r-k+1)

def solve(key,data,show=True):
    I,p,J=key
    fixed=p==(0,3)and set(J)=={5}
    if fixed:
        from v20rfthirteen_tzero import reflect
        data={c:[(j,*reflect(X,D),w,i)for j,X,D,w,i in G]for c,G in data.items()}
        p=(1,2)
        key=(I,p,J)
    assert I==(13,15) and p==(1,2) and len(set(J))==1
    if J[0]==6 and all(X[3]+1>=D[3]+D[4] and X[0]>=-2
                      for G in data.values()for j,X,D,w,i in G):
        return transfer(key,data,show)
    assert fixed or J[0]in (6,7,14)
    T,R=pieces(key,data)
    target=(I,(1,),J)
    upper=defaultdict(zero,single(target,R))
    lower=defaultdict(zero)
    for ((c,m,a,e,i,H,p0,r),ell,ex),w in T.items():
        assert p0==m+1 and not i
        M=m+r+1
        assert H-2-M>=(-1 if fixed else -len(J))
        upper[(c,M,a,e,i,0,H),ell,ex]+=w*pref(m,r,0)
        for k in range(r+1):
            lower[(c,M-k,a,e,i,0,H),ell,ex]-=w*pref(m,r,k)
    if fixed:
        # Reflecting 2 and 3 turns S5 into v(x+r)=v(1-y).
        def remove(T):
            out=defaultdict(zero)
            for ((c,m,a,e,i,j,H),l,ex),w in T.items():
                out[(c,m,a-len(J),e,i,0,H),l,(*ex[:4],ex[4]-len(J),ex[5])]+=w
            return out
        upper,lower=remove(upper),remove(lower)
        target=(I,(1,),())
    V=evaluate(target,{},show,clean(upper))
    U=evaluate(target,{},show,clean(lower),pure=True)
    return valdict({int(j):sy.expand(sy.sympify(V.get(j,'0'))+sy.sympify(U.get(j,'0')))
                    for j in V.keys()|U.keys()})

if __name__=='__main__':
    run(list(map(int,sys.argv[1:]))or [157,227,147,218,121,137,113,129],primitive=True)
