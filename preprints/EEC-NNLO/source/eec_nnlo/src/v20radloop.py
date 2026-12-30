"""Cayley and bordered Cayley minors on nested massless one-loop chains."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rad4 import *
from itertools import permutations
def det(M):
    if len(M)==1:return M[0][0]
    return sum(((-1)**j*v*det(tuple(row[:j]+row[j+1:]for row in M[1:]))for j,v in enumerate(M[0])if v),start=M[0][0].context().constant(0))
def minors(D,M):
    X=D[3].context();zero=X.constant(0);one=X.constant(1)
    for r in range(2,len(M)+1):
        for B in combinations(M,r):
            A=tuple(tuple(D.get(a^b,zero)for b in B)for a in B)
            top=det(A)
            G=((zero,)+(one,)*r,)+tuple((one,)+row for row in A)
            sub=det(G)
            if top:yield B,0,top
            if sub:yield B,1,sub
def free():
    W=arena(6);g=W.gens()
    return {m:sum((s for e,s in zip((3,5,9,6,10,12),g)if m&e==e),W.constant(0))for m in range(1,16)}
def ambient(M):
    D=free();s=Counter()
    for B,h,t in minors(D,M):
        for P in factors(key(t)):
            s[P]=B,h
    return s
if __name__=='__main__':
    for P,(B,h)in ambient((0,1,3,7,15)).items():
        print(B,h,poly(P))

