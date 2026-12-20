"""Verify removable factors and transform each H coefficient to D^-k P(X,t,z)."""
import json,ast
from pathlib import Path
from flint import fmpz_mpoly_ctx
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]

# Denominator after the substitutions, including t(1-gamma) for the triangle.
# sign, a, b, t, XY, (1-zy), (1-zx), 1-gamma
den={
    '1': (-1,2,2,6,2,1,1,2),
    'La':(1,2,1,4,2,2,0,0),
    'Lb':(1,1,2,4,2,0,2,0),
    'Ls':(1,2,2,4,0,0,0,4),
    'Lu':(1,2,2,8,2,2,2,4),
    'C': (1,1,1,5,0,0,0,5),
    'Ra':(1,2,1,0,0,0,0,0),
    'Rb':(1,1,2,0,0,0,0,0),
}
def compile_coefficients():
    raw=json.loads((ROOT/'results/v20ab_hsym.json').read_text(encoding='utf-8'))
    ring=fmpz_mpoly_ctx.get(('X','t','z'))
    X,t,z=ring.gens()
    a,b,u=sp.symbols('a b u')
    D=1-z*X
    out={}
    for key,(sign,h,g,p,r,j,l,k) in den.items():
        expr=ast.parse(raw[key],mode='eval')
        assert all(isinstance(e,(ast.Expression,ast.Name,ast.Load,ast.Constant,ast.UnaryOp,
            ast.USub,ast.BinOp,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow)) for e in ast.walk(expr))
        n,d=sp.fraction(sp.sympify(raw[key]))
        # Check each original denominator as a polynomial, before changing coordinates.
        assert p==2*r+k
        d0=sign*3*a**h*b**g*(a-u)**j*(b-u)**l*(1-b)**(r-j)*(1-a)**(r-l)*((a+b)**2-4*u)**((k-int(key=='C'))//2)
        assert sp.expand(d0-d)==0, key
        n=ring.from_dict({m:int(c) for m,c in sp.Poly(n,a,b,u).terms()})
        n=n.compose(1-t,1-X,1-X-t+z*X*t)
        # Here X and t temporarily stand for x and y.
        low=[min(int(v[i]) for v,c in n.terms()) for i in (0,1)]
        low.append(min(int(v[0]+v[1]) for v,c in n.terms()))
        assert low[0]>=r and low[1]>=r and low[2]+5>=p
        dy=max(int(v[1]) for v,c in n.terms())-r
        P=ring.constant(0)
        for (i,m,w),c in n.terms():
            i,m,w=map(int,(i,m,w))
            P+=int(c)*sign*X**(i-r)*(1-X)**(m-r)*D**(dy-m+r)*z**w*t**(i+m+5-p)
        terms=[[int(v[0]),int(v[1]),int(v[2]),int(c)] for v,c in P.terms()]
        out[key]=dict(min_x_y_xydegree=low,den=[dy,2-h,2-g,j,l,k],terms=terms)
        print(key,low,dy,len(P))
    (ROOT/'data/v20ab_hpol.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':compile_coefficients()
