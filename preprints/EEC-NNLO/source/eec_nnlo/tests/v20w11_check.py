"""RV11 all-order weight. Check the finite geometry and the identities used for the two outer variables."""
from v20rfguard import guard
guard(840)
from v20rmvglobal import lanes, results
from itertools import combinations
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import sympy as s


def geometry():
    def read(t):
        return json.loads((results / ('v20rmvglobal_' + t + '.json')).read_text(encoding='utf8'))
    T = read('short')
    M = read('mzv')
    P = read('pinches')
    all_ids, native, joint = set(), set(), set()
    groups = Counter()
    for i, g in enumerate(T):
        if len(g['B']) > 2:
            continue
        ids = set(map(tuple, g['ids']))
        all_ids |= ids
        if i in M['joint']:
            joint |= ids
        else:
            native.add(tuple(tuple(g[k]) for k in ('N','I','R','B')))
    assert all_ids == {(g,i) for g,i,k,l,*_ in lanes() if k*l == 1}
    assert len(all_ids) == 788 and joint == set(map(tuple,M['raw_rays']))
    assert len(joint) == 24 and len(native) == 476
    new = set()
    for g in P:
        if g['kind'] not in ('table','new'):
            continue
        t = tuple(tuple(g[k]) for k in ('N','I','R','B'))
        if g['kind'] == 'table':
            assert t in native
        new.add(t)
    live = native | new
    for N,I,R,B in live:
        n = len(I)
        assert n in (2,3,4) and len(B) <= 2
        hard = [i for i in range(len(N)) if i not in I]
        # With H=1, the gradients of the hard masses agree coefficient by coefficient.
        for i,j in combinations(hard,2):
            assert len({tuple(((N[k]^N[i])>>t & 1)-((N[k]^N[j])>>t & 1)
                              for t in range(3)) for k in I}) == 1
        if n == 4:
            assert len(hard) <= 1
            steps = [N[i]^N[j] for i,j in zip(I,I[1:])]
            assert sorted(steps) == [1,2,4]
        if len(B) == 2:
            assert B in ((5,6),(5,7),(6,7))
            if n == 4:
                assert (N,I,R,B[1:]) in live
        groups[n,len(B)] += 1
    return dict(rays=len(all_ids),joint_rays=len(joint),native=len(native),unique=len(live),
                classes=[[*k,v] for k,v in sorted(groups.items())],
                input_sha256={t:sha256((results / ('v20rmvglobal_' + t + '.json')).read_bytes()).hexdigest()
                              for t in ('short','mzv','pinches','weight')})


def algebra():
    x,y,r,A,V,P,U0,V0 = s.symbols('x y r A V P U0 V0')
    u,v,t,w = s.symbols('u v t w')
    for flag in (0,1):
        U = U0+u+flag*v
        W = V0+v
        G = x*U+y*W
        D = (P+flag*v)*G+r*U*W
        assert s.expand(D-G*(P-flag*V0+(flag+r/x)*W)+r*y*W**2/x) == 0
        assert s.det(s.Matrix([G,W]).jacobian([u,v])) == x
    alpha = (t*v,t*(1-v),(1-t)*(1-w),(1-t)*w)
    g = t*(1-t)*v*w
    assert s.simplify(s.Matrix(alpha[:3]).jacobian([t,v,w]).det() - t*(1-t)) == 0
    first,second,third,last=alpha
    assert s.expand(first*(third+last)-g/w) == 0
    assert s.expand(first*last-g) == 0
    assert s.expand((first+second)*last-g/v) == 0
    a,c=s.symbols('a c')
    assert s.simplify((t*(1-t)/g**2).subs({v:1/c,w:1/a})/(a*c)**2-1/(t*(1-t)))==0
    checks = 0
    for k in range(1,8):
        for j in range(-9,11):
            # Test both finite residues by derivatives at two nonsingular sample points.
            for T,C in ((3,7),(5,2)):
                z = s.Rational(C,T)
                res=s.diff(A**j,A,k-1).subs(A,z)/s.factorial(k-1)/T**k
                target=s.binomial(j,k-1)*s.Integer(C)**(j-k+1)/s.Integer(T)**(j+1)
                assert res == target
                if j<0:
                    at_zero=(-s.Integer(C))**(-k)*s.binomial(k-j-2,-j-1)*(s.Rational(T,C))**(-j-1)
                    assert at_zero == -res
                elif j<k-1:
                    assert not res
                checks += 1
    return dict(outer_maps=2,chain_maps=1,finite_residue_samples=checks)


if __name__ == '__main__':
    out = dict(**geometry(),**algebra())
    print(out)
    (results/'v20w11_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
