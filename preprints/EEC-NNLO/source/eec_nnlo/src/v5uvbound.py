"""Certify the four X^4 Y^b weighted sources, also when an observed energy vanishes.
For the normalization, geometry, and exponents see derivations/v5uv.md.
"""
from itertools import permutations
from v5uvgen import polys,pairs
from v4b_bound import plus,mul

def check_case(o,swap,supports):
    # Each tuple is a monomial in H,r,U,V,r+U,r+UV. U=X^2, V=Y^(4-2o).
    # Relabel so the first observed energy is always the larger one.
    i,j=(1-o)*(1-swap),(1-o)*swap
    masses=[(2,1,0,0,0,0),(1,0,1,i,0,0),(1,0,0,0,0,0),
            (1,1,1,j,0,0),(1,1,0,0,0,0),(0,0,1,o,0,0)]
    # Triple masks labelled by the omitted momentum.
    triple=[(0,0,0,0,1-o,o),(0,0,0,0,0,0),(1,0,0,0,0,0),(1,0,0,0,1-i,i)]
    spin=[(4,2,2,v,0,0) for v in (o,i,j,j,i,o)]
    W=(5,2,2,1,0,0)
    minima=[99]*6
    checks=[0]*5
    def verify(q,tag):
        nonlocal minima
        l,a,b,c,p,t=q
        assert p<=0 and t<=0
        tests=[l,a,b,c,a+b+p+t,a+c+t]
        assert min(tests)>=0,(o,swap,perm,tag,q,tests)
        minima=list(map(min,minima,tests))
        checks[tag]+=1
    pair_powers=((0,1,1,1,1,0),(0,1,1,1,1,1),(0,0,0,0,0,1),(0,0,0,1,0,1))
    for perm in permutations(range(4)):
        ids=[pairs.index(tuple(sorted((perm[a],perm[b])))) for a,b in pairs]
        s=[masses[k] for k in ids]
        l,r,_,v=perm
        # U = s134, V = s234, T = s123 in the unpermuted particle order.
        gg=plus(W,mul(-2,triple[r]),mul(-2,triple[l]))
        ex=plus(W,mul(-1,triple[r]),mul(-2,triple[l]),mul(-1,triple[v]))
        verify(plus(gg,spin[ids[0]],mul(-2,s[5])),4)
        for tag,(den,support) in enumerate(zip(pair_powers,supports)):
            base=plus(ex if tag==3 else gg,*(mul(-p,t) for p,t in zip(den,s) if p))
            for h in support:
                verify(plus(base,*(mul(m,k) for m,k in zip(h,s) if m)),tag)
    return dict(minima=minima,checks=checks,total=sum(checks))

def bound():
    supports=[{tuple(map(int,h)) for q in P for h,c in q.terms()} for P in polys()]
    return {(o,swap):check_case(o,swap,supports) for o in (0,1) for swap in (0,1)}
if __name__=='__main__':
    print(bound())
