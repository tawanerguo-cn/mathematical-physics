"""Weight-six continuation of the three conditional angular period tables."""
from functools import lru_cache
from itertools import product
from math import factorial
from collections import defaultdict
import json
import time
import sys

import sympy as s
from flint import fmpq as Q, fmpq_mat as Mat
from v20input import results
from v20jetone_exact import periods
from v20rvjet_ifinal import boundary_seed, grab, split, inv, assemble
from v20rvjet_ibp import sign
from v20rvjet_period import mat, word


@lru_cache(None)
def alternating6():
    return periods(6)


@lru_cache(None)
def regular(w):
    """Tangential integral along 0 -> 1 with pole 2 at 1/2, real arc average."""
    if 2 not in w:
        return word(w)
    G=alternating6()
    log2=s.log(2)
    n=len(w)
    value=s.S.Zero
    f=(-1,1,0)
    for p in range(n+1):
        if any(i!=1 for i in w[:p]):
            break
        for h in range(p,n+1):
            if any(i!=0 for i in w[h:]):
                continue
            pref=log2**p*(-log2)**(n-h)/(factorial(p)*factorial(n-h))
            for k in range(p,h+1):
                left=G(tuple(f[i] for i in w[p:k]))
                for r in range(k,h+1,2):
                    if any(i!=2 for i in w[k:r]):
                        break
                    right=G(tuple(-f[i] for i in w[r:h][::-1]))*sign(h-r)
                    arc=sign((r-k)//2)*s.pi**(r-k)/factorial(r-k)
                    value+=left*pref*arc*right
    return s.expand(value)


def weight_six(j,level=6):
    """Push the tangential seed as rational vectors, combining like constants first."""
    F,Y=boundary_seed(j,True)
    M=tuple(map(mat,F))
    d=M[0].nrows()
    A,P=inv(M[0])
    B,H=inv(M[1])
    D=[defaultdict(lambda:Mat(d,1)) for _ in range(3)]
    seed=split(Y[level])
    assert all(not P*z for z in seed.values())
    for n in range(level):
        for c,x in split(Y[level-1-n]).items():
            work={():x}
            for depth in range(n):
                work={(i,)+w:z for w,v in work.items() for i,T in enumerate(M) if (z:=T*v)}
            for w,v in work.items():
                for i in range(3):
                    for term in s.Add.make_args(s.expand(c*regular((i,)+w))):
                        if term:
                            a,z=term.as_coeff_Mul()
                            D[i][z]+=v*Q(str(a))
    endpoint=defaultdict(lambda:Mat(d,1))
    endpoint.update(seed)
    for i in range(3):
        for c,v in D[i].items():
            endpoint[c]+=M[i]*v
    assert all(not H*v for v in endpoint.values())
    for c,v in seed.items():
        D[0][c]+=A*v
    for c,v in endpoint.items():
        D[1][c]-=B*v
    for c in set().union(*D):
        assert not sum((T*R[c] for T,R in zip(M,D)),Mat(d,1))
    return s.Matrix.vstack(*(assemble(R,d) for R in D))


def path6(j):
    return results/f'v20jrrot_K{j}_6.json'


def kernel(j,refresh=False):
    K=grab(j)
    assert len(K)==6
    p=path6(j)
    if refresh or not p.exists():
        V=weight_six(j)
        p.write_text(json.dumps(list(map(str,V)))+'\n',encoding='utf-8')
    else:
        V=s.Matrix([s.sympify(x) for x in json.loads(p.read_text(encoding='utf-8'))])
    assert K[0].shape==V.shape
    return K+[V]


if __name__=='__main__':
    start=time.time()
    for j in map(int,sys.argv[1:] or (0,2,1)):
        K=kernel(j,refresh=True)
        print(j,len(K[-1]),round(time.time()-start,2),flush=True)
