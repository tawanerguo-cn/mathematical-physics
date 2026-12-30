"""Exact monomial orders for the SS projection of h and of the longitudinal contraction."""
from pathlib import Path
import json,ast
from flint import fmpz_mpoly_ctx
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
# Rows = exponents of X, 2r, 2t or 2(1-t), respectively.
charts=[
 ((1,0,0),(1,1,0),(0,0,1)),
 ((1,1,0),(1,0,0),(0,0,1)),
 ((1,1,0),(1,0,0),(1,0,1)),
 ((1,1,1),(1,1,0),(1,0,0)),
 ((1,0,0),(1,1,0),(1,1,1)),
 ((1,0,0),(1,1,1),(0,1,0)),
 ((1,0,1),(1,1,1),(0,1,1)),
]
def orders(f,M):
    return [min(sum(int(v[i])*p[i] for i in range(3)) for v,c in f.terms()) for p in zip(*M)]

def verify(src):
    raw=json.loads((ROOT/f'results/v20ab_{src}.json').read_text(encoding='utf-8'))
    ring=fmpz_mpoly_ctx.get(('g','r','t'))
    g,r,t=ring.gens()
    a,b,u=sp.symbols('a b u')
    out={}
    for key,expr in raw.items():
        tree=ast.parse(expr,mode='eval')
        assert all(isinstance(e,(ast.Expression,ast.Name,ast.Load,ast.Constant,ast.UnaryOp,
            ast.USub,ast.BinOp,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow)) for e in ast.walk(tree))
        def trans(h):
            p=ring.from_dict({m:int(c) for m,c in sp.Poly(h,a,b,u).terms()})
            return p.compose(t*(g+(1-g)*r),t*(1-(1-g)*r),g*t*t)
        n,d=map(trans,sp.fraction(sp.sympify(expr)))
        n=n*g*t**(3-int(key=='C'))
        out[key]=[]
        for j,M in enumerate(charts):
            if j==2:
                n=n.compose(g,r,1-t)
                d=d.compose(g,r,1-t)
            on=orders(n,M);od=orders(d,M)
            w=[z-y+sum(p)-1 for z,y,p in zip(on,od,zip(*M))]
            out[key].append(w)
        print(src,key,out[key],flush=True)
    return out
if __name__=='__main__':
    data={s:verify(s) for s in ['hsym','hzz']}
    (ROOT/'results/v20ab_hval.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
