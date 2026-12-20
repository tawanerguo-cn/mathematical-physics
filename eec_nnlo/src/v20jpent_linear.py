"""Projection tests for a stereographic Feynman-parameter representation of cut 1."""
from flint import fmpz_mpoly_ctx
from functools import lru_cache
from itertools import combinations
from collections import defaultdict
names='XYadhcl'
C=fmpz_mpoly_ctx.get(tuple(names))
X,Y,a,d,h,c,l=C.gens()
P=[];degrees=[];lookup={}
def ident(a):
    key=tuple(a.terms())
    i=lookup.get(key)
    if i is None:
        i=len(P);lookup[key]=i
        P.append(a);degrees.append(tuple(map(int,a.degrees())))
    return i
def factors(a):
    if not a or not any(a.degrees()):return []
    return [ident(v)for v,k in a.factor()[1]]
@lru_cache(None)
def pair(v,i):
    z=P[i];b=z.derivative(v)
    return b,z-b*C.gens()[v]
@lru_cache(None)
def delta(v,i,j):
    b,x=pair(v,i)
    if j==-1:t=b
    elif j==-2:t=x
    else:
        a,y=pair(v,j)
        t=b*y-a*x
    return factors(t)
def edge(i,j):return (i,j)if i<j else(j,i)
def reduce0(v,L,E,full=False):
    tags=defaultdict(set)
    for i in L:
        if not degrees[i][v]:
            tags[i].update([(-1,i),(-2,i),(i,i)]);continue
        for q in [-1,-2]:
            for k in delta(v,i,q):tags[k].add((q,i))
    for i,j in E:
        if degrees[i][v] and degrees[j][v]:
            for k in delta(v,i,j):tags[k].add((i,j))
    def good(p,q):
        if full:return True
        for a,b in tags[p]:
            for c,d in tags[q]:
                u={a,b,c,d}
                if len(u)>3:continue
                if all(edge(i,j)in E for i,j in combinations((w for w in u if w>=0),2)):return True
        return False
    S=frozenset(tags)
    T=frozenset((i,j)for i,j in combinations(sorted(S),2)if good(i,j))
    return S,T
def six(j):
    H=1+h;U=H*X+Y;C0=1+a+h*c;S=1+X+Y
    return [X,Y,a,d,h,c,1-c,S,1+X,1+a+d,d*S+a,C0*U+H,
            C0*Y+H if j==0 else U]
def audit(j,order):
    L=frozenset(k for q in six(j)for k in factors(q))
    E=frozenset(combinations(sorted(L),2))
    out=[]
    for name in order:
        k=names.index(name)
        roots=sorted(str(P[i])for i in L if degrees[i][k])
        poly=sorted(str(P[i])for i in L)
        allowed=sorted(sorted([str(P[i]),str(P[q])])for i,q in E)
        out.append(dict(variable=name,roots=roots,factors=poly,edges=allowed))
        if name=='a':
            assert all(degrees[i][k]<=1 or P[i]==a*a+a+1 for i in L)
            break
        assert all(degrees[i][k]<=1 for i in L),roots
        L,E=reduce0(k,L,E)
    return out
def save():
    from pathlib import Path
    import json
    rows={j:audit(j,order)for j,order in [(0,'dXYhca'),(2,'dcYXha')]}
    for j,vals in rows.items():
        print(j,[len(v['roots'])for v in vals],vals[-1]['roots'])
    target=Path(__file__).resolve().parents[1]/'results'/'v20jpent_linear.json'
    target.write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':save()

