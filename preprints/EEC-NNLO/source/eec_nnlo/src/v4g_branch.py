"""Exact D-dimensional s34 two-particle cut of the one-loop g* -> gg branch."""
from itertools import chain
from collections import defaultdict
from functools import lru_cache
from math import prod
from pathlib import Path
import json
import sympy as S
from v4g_tree import A,B,H,compressed
from v4g_closed import closed

ROOT=Path(__file__).resolve().parents[1]
D,x,t=S.symbols('D x t')
k,l,r,e=(1,0,0,0),(0,1,0,0),(1,-1,0,0),(0,0,0,1)

@lru_cache(None)
def dot(U,V):
    # basis k,l,L,e, with (k+l)^2 = 1.
    a,b,c,d=U
    i,j,m,n=V
    return S.Rational(a*j+b*i,2)-(1-x)*S.Rational(a*m+c*i,2)-x*S.Rational(b*m+c*j,2)+(d*m+c*n)*t-d*n

def contract(lines):
    lines=list(lines)
    power=0
    while True:
        i=next((i for i,row in enumerate(lines) if any(type(k)==int for k in row)),None)
        if i is None:break
        a,b=lines.pop(i)
        if type(a)!=int:a,b=b,a
        if a==b:power+=1;continue
        j=next(j for j,xy in enumerate(lines) if a in xy)
        x,y=lines.pop(j)
        lines.append((b,y if a==x else x))
    return D**power*prod(dot(U,V) for U,V in lines)

def project(J,Y,w,f):
    def use(v):
        if type(v)==int:return {A:e,B:Y}.get(v,v)
        assert not any(v[:2])
        return (*v[2:],0)
    return contract([(J,use(w[0]))]+[(use(a),use(b)) for a,b in f])

def average(P,loop):
    az=0
    for (i,),z in S.Poly(P,t).terms():
        if i%2:continue
        assert i<=2
        az+=z if not i else z*x*(1-x)/(D-2)
    a=(D-2)/2
    out=0
    for (i,),z in S.Poly(az,x).terms():
        if loop==(0,8,12):out-=z*S.rf(a,i-1)/S.rf(2*a,i-1)
        elif loop==(0,4,12):out-=z*S.rf(a,i)*S.rf(a,-1)/S.rf(2*a,i-1)
        else:
            assert loop==(0,12)
            out+=z*S.rf(a,i)/S.rf(2*a,i)
    return S.factor(out)

def solve():
    values=defaultdict(int)
    for tag,col,c,w,f,ext,loop in chain(compressed(),closed()):
        if tag=='mixed' or w[-1]!=H:continue
        assert 13 in ext and len(w)==3
        part='self' if len(ext)==3 else 'vertex'
        for kind,J,Y in [('R',r,e),('Y',e,l)]:
            values[tag,part,kind,loop]-=S.Rational(c.numerator,c.denominator)*project(J,Y,w,f)
    coeff=defaultdict(int)
    for (tag,part,kind,loop),P in values.items():
        coeff[tag,part,kind]+=average(P,loop)
    coeff={k:S.factor(v) for k,v in coeff.items()}
    expected={('A','R'):(D**2+D-11)/(2*(D-4)*(D-1)),('A','Y'):(3*D-8)/(4*(D-4)),
              ('f','R'):2*(D-4)/((D-2)*(D-1)),('f','Y'):0}
    result={}
    for (tag,part,kind),v in sorted(coeff.items()):
        print(tag,part,kind,v)
        result[f'{tag}_{part}_{kind}']=str(v)
    for family,tags in [('A',('adjoint','ghost')),('f',('quark',))]:
        for kind in 'RY':
            v=S.factor(sum(coeff[t,p,kind] for t in tags for p in ('self','vertex')))
            assert S.cancel(v-expected[family,kind])==0
            print(family,kind,v)
            result[f'{family}_{kind}']=str(v)
    return result
if __name__=='__main__':
    result=solve()
    (ROOT/'results'/'v4g_branch.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
