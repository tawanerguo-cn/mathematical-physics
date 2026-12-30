"""Independent leading-power check against a tree jet times a bare three-leg moment."""
from v20rvjet_rat import gamma,reg,b,R
from v20rpair import results
from v20input import colors
import sympy as s,json
from collections import defaultdict
def moment(gluon):
    w=2
    out=defaultdict(lambda:s.S.Zero)
    for c,p,q,r in [(1+b,1,-1,0),(1+b,-1,1,0),(R(2),-1,-1,1),(2*b,0,0,0)]:
        X,Y,Z=p+1,q+1,r+1
        pair=X+Y if gluon else Y+Z
        u,g=gamma([(X,1),(Y,1),(Z,1),(pair+w,6)],[(1,1),(pair,2),(X+Y+Z+w,7)])
        v=(u*c/(2 if gluon else 1)).series(2)
        G=reg(g)
        for k in range(-2,3):
            out[k]+=sum(v.get(k-j,0)*x for j,x in enumerate(G))
    return dict(out)
def expected():
    J=json.loads((results/'v20k2.json').read_text(encoding='utf8'))
    table={c:defaultdict(lambda:s.S.Zero)for c in colors}
    for leg in ('q','g'):
        Z=moment(leg=='g')
        for C,M in J[leg].items():
            for k,v in M.items():
                for j,y in Z.items():
                    n=int(k)+j
                    if n<=0:table['F'+C][n]+=(-1)**abs(int(k))*s.sympify(v)*y/8
    return {c:{k:s.expand(M[k])for k in range(-6,1)}for c,M in table.items()}
def total(n):
    out={c:defaultdict(lambda:s.S.Zero)for c in colors}
    for i,c in enumerate(colors):
        for j in range(2):
            p=results/f'v20rpair_{n}_part{i}_{j}.json'
            if p.exists():
                for k,v in json.loads(p.read_text()).items():out[c][int(k)]+=s.sympify(v)
    return {c:{k:s.expand(M[k])for k in range(-6,1)}for c,M in out.items()}
def check():
    D=expected();L=total(2)
    for c,M in D.items():
        z={k:s.expand(L[c][k]-v)for k,v in M.items()}
        print(c,'first',next(((k,v)for k,v in z.items()if v),'OK'))
    assert L==D
    return L
if __name__=='__main__':check()
