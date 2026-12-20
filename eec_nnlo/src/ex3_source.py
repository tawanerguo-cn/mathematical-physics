"""Polar rational coefficients before logarithmic reduction."""
from pathlib import Path
import json
import sympy as s
from exch_reduce import fields,x as t
ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'results/ex3_source.json'
g,A,B,m=s.symbols('g A B m')
def store(x):
    def poly(p):
        terms=s.Poly(p,t,g,A,B,m).terms()
        assert all(a.is_integer for k,a in terms)
        return [(int(a),*k) for k,a in terms if a]
    return [poly(p) for p in s.fraction(s.cancel(x))]
def run():
    E,H,Z,F=fields(g,A,B,m)
    d0=g+B*Z
    d1=E.coeff(t,1)/2
    d2=E.coeff(t,2)
    d3=g+A+B-B*Z
    K=(d2*t+d1)/s.cancel(d0**2*d2-d1**2)
    out=[]
    for i,row in enumerate(F):
        e0=e1=0
        for k,f in enumerate(row):
            if not f:continue
            if k==2:f=f.subs(t,1-t)
            a=s.cancel(f*t).subs(t,0)
            b=s.cancel(f*(1-t)).subs(t,1)
            if k in [1,2]:a/=d0;b/=d3
            if k==3:a=-a
            if k==2:e0+=b;e1+=a
            else:e0+=a;e1+=b
            if k in [1,2]:
                if k==1 and i>=2:
                    num,den=s.fraction(s.cancel(E*f))
                    W=s.rem(num*s.invert(den,E,t),E,t)
                    W=s.cancel(W)
                else:W=s.Integer(0)
                v=s.cancel(f-W/E)
                R=s.cancel(W*K)
                V=s.cancel(v-W.diff(t)*K)
                j0=s.cancel(R.subs(t,0)/d0)
                j1=s.cancel(R.subs(t,1)/d3)
            else:V=f;R=j0=j1=0
            info={name:store(q) for name,q in [('V',V),('R',R),('j0',j0),('j1',j1),('a',a),('b',b)]}
            print(i,k,{name:[len(l) for l in v] for name,v in info.items()},flush=True)
            out.append([i,k,info])
        assert s.cancel(e0)==s.cancel(e1)==0
    CACHE.write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':run()
