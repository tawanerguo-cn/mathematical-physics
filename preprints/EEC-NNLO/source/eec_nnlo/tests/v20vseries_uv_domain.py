"""Check the slit-plane argument before splitting any rational function in t."""
from math import comb
from fractions import Fraction as F
from v20four_gpl import load,substitute,masters,variable,z,X,Y,q,k
from v20vseries_uvsource import connection,grouped,raw,decomposition
from v20vseries_uvred import quotient
from collections import Counter

def bern(p,m):
    a,b=map(int,p.degrees()[:2])
    return [sum((F(str(v))*F(comb(i,int(e[0])),comb(a,int(e[0])))*F(comb(j,int(e[1])),comb(b,int(e[1])))
            for e,v in p.terms()if int(e[2])==m),F(0))for i in range(a+1)for j in range(b+1)]

def report():
    rows=load()
    parts={}
    def record(P):
        for f,_ in P.factor()[1]:
            if not f.degrees()[2]:continue
            assert f.degrees()[2]==1 and not any(f.degrees()[3:]),variable(f)
            parts[variable(f)]=f
    def factors(u):
        p=u.reduce()
        for P in (p.num,p.den):record(P)
    # Every original summand can be parametrised separately. For the first
    # complementary massive master use the reversed measurement orientation.
    for f in {str(u):u for R in rows for r in R.values()for u,n in r.den.factor()[1]}.values():
        for rev in [False,True]:factors(substitute(f,rev))
    bad=set()
    for j,(a,d,li) in enumerate(masters()):
        if any(f.degrees()[2]>1 for r in [a,d,*li,*[(1-x).reduce()for x in li]]
               for P in [r.num,r.den]for f,n in P.factor()[1]):bad.add(j)
    assert bad=={5}
    for j in range(8):
        a,d,li=masters(j==5)[j]
        for r in [a,d,*li,*[1-x for x in li]]:factors(r)
    # Direct residues C,S: rational denominators and all logarithm arguments.
    for r in [X,Y,1-z*k,q,X-q,Y-q,1-q,z,1-z]:factors(r)
    ok={}
    for name,p in sorted(parts.items()):
        if name=='z':continue
        A,B=bern(p,0),bern(p,1)
        assert any(A)and any(B)
        sign=1 if sum(A)>0 else -1
        for a,b in zip(A,B):assert sign*a>=-sign*b>=0,(name,A,B)
        ok[name]=[list(map(str,[sign*a for a in A])),list(map(str,[-sign*b for b in B]))]
    states,links,order=connection()
    letters=Counter(p for L in links for j,p,c in L)
    for p in letters:decomposition(p)
    assert len(states)==748 and sum(letters.values())==4409 and len(letters)==12
    groups=grouped()
    return dict(bernstein_d0_minus_d1=ok,flipped_masters=sorted(bad),
        alphabet=dict(letters),state_count=len(states),weight_groups=len(groups),
        ungrouped=sum(map(len,groups.values())),rational_denominators=len({str(q)for col in raw()['weights']for i,p,q in col}),
        reduction_ranks=[len(quotient(i))for i in range(5)])
if __name__=='__main__':print(report())
