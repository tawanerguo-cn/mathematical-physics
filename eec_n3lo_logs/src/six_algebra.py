"""Projection of finite EEC coefficients onto the sixth-order angular branches, §99.

Only finite-dimensional rational identities are checked here. No QCD residue is assumed.
"""
from common import RESULTS,save_result
from fractions import Fraction
from itertools import combinations
from math import prod,factorial
from pathlib import Path
import argparse

FIXED=tuple(range(1,7))
MOVING=(8,9,10,11)
NODES=FIXED+MOVING


def lagrange(nodes,m):
    return Fraction(1,prod(m-x for x in nodes if x!=m))


def weight(zeros,m):
    return Fraction(prod(m-x for x in zeros),factorial(len(zeros)))


def transform(nodes,order):
    """Replace x^order by a monic polynomial vanishing at 'order' of the nodes."""
    assert 1<=order<len(nodes)==len(set(nodes))
    rows={}
    for zeros in combinations(nodes,order):
        keep=tuple(m for m in nodes if m not in zeros)
        vector=tuple(weight(zeros,m) for m in nodes)
        assert sum(x!=0 for x in vector)==len(keep)
        # The moment-null space for pole order p has basis
        # m^t/prod_{j != m}(m-j) for t=0,...,len(nodes)-p-1.
        for t in range(len(nodes)-order):
            v=[lagrange(nodes,m)*m**t for m in nodes]
            assert all(sum(m**s*c for m,c in zip(nodes,v))==0 for s in range(order))
            expect=sum(m**order*c for m,c in zip(nodes,v))/factorial(order)
            assert sum(x*y for x,y in zip(vector,v))==expect
        rows[keep]=vector
    return rows


def compute():
    rows={}
    for p in range(5,10):
        allrows=transform(NODES,p)
        keep=(6,)+MOVING if p==5 else MOVING[:10-p]
        rows[str(p)]=dict(terms={str(m):str(x)for m,x in zip(NODES,allrows[keep]) if x},
                          tested=len(allrows))
    assert [list(rows[str(i)]["terms"].values()) for i in range(5,10)]==[
        ["1","21","56","126","252"],["7","28","84","210"],
        ["-3","-8","-12"],["3/4","1"],["-1/12"]]
    tests=[]
    for p in range(6,10):
        subset=NODES[:p+1]
        v=[lagrange(subset,m)for m in subset]
        moments=[sum(x*m**s for m,x in zip(subset,v)) for s in range(p+1)]
        assert moments==[0]*p+[1]
        tests.append(dict(order=p,nodes=subset,weights=list(map(str,v)),
                          leading_log=str(Fraction(moments[-1],factorial(p)))))
    return dict(fixed=FIXED,extra=MOVING,formulas=rows,
                maximum_order=len(NODES)-1,difference_tests=tests)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=RESULTS)
    args=cli.parse_args()
    d=compute()
    save_result("six_algebra.json",d,args.out)
    print(d["formulas"])
