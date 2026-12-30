"""Nested external denominators. Keep both pieces under their original key."""
from math import comb
from collections import defaultdict
import sympy as sy
from v20rfthirteen import solve,valdict,degree

def division(J):
    """1/(S_a^m S_b^n) with S_b = S_a + x_r."""
    a,b=sorted(set(J))
    assert (a&b)==a and (a^b).bit_count()==1
    r=(b^a).bit_length()-1
    m,n=J.count(a),J.count(b)
    for i in range(1,m+1):
        yield (a,)*i,r,m+n-i,(-1)**(m-i)*comb(m+n-i-1,n-1)
    for i in range(1,n+1):
        yield (b,)*i,r,m+n-i,(-1)**m*comb(m+n-i-1,m-1)

def fragments(key,data):
    I,p,J=key
    for K,r,l,alpha in division(J):
        def row(t):
            j,X,D,w,idx=t
            u=list(X);u[r]-=l
            assert degree(I,K,u)==degree(I,J,X)
            return j,tuple(u),D,w*alpha,idx
        yield (I,p,K),{c:list(map(row,T))for c,T in data.items()}

def split(key,data,show=False):
    from v20rfthirteen_fan import audit_group
    V={str(c):defaultdict(int)for c in data}
    paths=[]
    for k,T in fragments(key,data):
        r=audit_group(k,T)
        assert 'resonance'not in r,r
        ans=solve(k,T,show=show)
        for c,B in ans.pop('b').items():
            for h,v in B.items():V[c][int(h)]+=sy.sympify(v)
        paths.append(dict(J=k[-1],**ans))
    return dict(method='decompose',branches=paths,
                b={c:valdict({i:sy.expand(q)for i,q in t.items()})for c,t in V.items()})
