"""Additional homogeneous substitutions for the 13,15 forests."""
from v20jseven_path import change,paths,shifted,pp,ring,deg
from v20jetr import getset
from v20tree import firsts
from v20lastpath import search0
from itertools import permutations,combinations
from math import prod


def transform(axes):
    a,b=axes[:2]
    g=ring().gens()
    A,B=g[a],g[b]
    H=1+B
    def repl(f):
        m=max(h[a]+h[b] for h,v in f)
        if not m:
            return [(pp(f),1)]
        T=ring().constant(0)
        for h,v in f:
            k=list(h)
            k[a]+=k[b]
            T+=ring().from_dict({tuple(k):v})*H**(m-k[a])
        return [(T,1),(H,-m)]
    return repl,[(A,1),(H,-2)]


def axis(D,E,axes,var):
    repl,jac=transform(axes)
    return change(D,E,repl,jac,var)


def scan1(K,var,allow_shift=False):
    use=var if not allow_shift else tuple(sorted(set(var)-{4,11}))
    for a,b in permutations(use,2):
        if a in (4,11) or b in (4,11):
            continue
        repl,_=transform((a,b))
        L=getset([p for f in K for p,c in repl(f)]+[1+ring().gens()[b]])
        R=[r for r in paths(L,tuple(i for i in var if i!=b)+(b,)) if b in r[1] and r[2]>0]
        if R:
            yield (R[0],(a,b))


if __name__=='__main__':
    from v20jthirteen import *
    ctx.cap=14
    for p,J in [((1,4),(6,)),((1,2),(14,)),((1,2),(6,14)),((0,1),(7,)),((0,4),(5,7))]:
        I=(13,15)
        R=(FractionChart if 4 in p else Star)(I,p,J)
        D,E=R.lean(R.expression(0))
        var=tuple(sorted(R.vars))
        for h,S in enumerate((D,shifted(R,D,E)[0])):
            L=sorted(scan1(S,var),key=lambda z:z[0][2])
            print(p,J,h,L[:2],flush=True)
