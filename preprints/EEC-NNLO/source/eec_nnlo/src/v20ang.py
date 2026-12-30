"""R*=R-S-D+O after the v19 angular flags. Exact integrated scheme conversion.
All expansions are in b=-epsilon. No finite five-parton remainder here.
"""
import sympy as s
from functools import lru_cache
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
b,F,N,f,Z,V,T,H,A,B=s.symbols('b F N f Z2 Z3 Z4 H A B')
names=('FFF','FFA','FAA','FFf','FAf')
colors=(F**2,F*N,N**2,F*f,N*f)
def read(tag):
    return json.loads((root/f'results/{tag}.json').read_text(encoding='utf-8'))
def truncate(t):
    p=s.Poly(t,b)
    return sum(x*b**i for (i,),x in p.terms() if i<=4).expand().subs(Z**2,5*T/2).expand()
def mul(*args):
    t=s.S.One
    for a in args:t=truncate(t*a)
    return t
def powx(x):
    return sum((x*b)**k/s.factorial(k) for k in range(5))
def gamma(j):
    return 1+Z*(j*b)**2/2-V*(j*b)**3/3+9*T*(j*b)**4/16
def vec(t):
    p=s.Poly(t,F,N,f)
    row=[p.coeff_monomial(c) for c in colors]
    assert s.expand(t-sum(x*c for x,c in zip(row,colors)))==0
    return list(map(s.factor,row))
def series(q):
    return [vec(q.coeff(b,j))for j in range(5)]
def invert(q):
    return truncate(sum((1-q)**i for i in range(5)))
@lru_cache(None)
def build():
    # Every density below is multiplied by b^4 except the four-body projector p4 (b^2).
    k=invert(gamma(1)); k2=mul(k,k)
    Y=mul(gamma(1)**2,invert(gamma(2)))
    B0=mul(Y,invert(1+2*b))
    q=truncate(2*(Y-1)/b+(b-3)*B0/2)
    g=truncate(2*(Y-1)/b+mul(B0,-2+(1+b)*invert(1+2*b/3)/6))
    l=mul(B0,1-invert(1+2*b/3)/3)
    dg=N*g+f*l
    def U(j):
        return (2*F-N)*powx(j*H)+N*(powx(j*A)+powx(j*B))
    g1=gamma(1);g2=gamma(2)
    v15=read('v15forest')['blocks']
    def old(key):
        return sum(c*sum(s.sympify(t)*(-b)**j for j,t in enumerate(row)) for c,row in zip(colors,v15[key])).expand()
    # Four-body single projection by channel and unweighted collinear insertion.
    pG=mul(k,U(1)+b*(2*F*q+N*g))
    pD=mul(k,b*f*l)
    dG=mul(k,2*F*q+2*dg)
    dD=mul(k,4*F*q)
    c_old=mul(b,dG,pG)+mul(b,dD,pD)
    sw=truncate(old('S1_outer_soft')+old('S1_outer_collinear')-c_old)
    # D connected and independent pieces have distinct rescalings.
    ind=mul(k2,U(1)**2)/2
    D=mul(g1**4,ind)+mul(g2**2,old('double_soft')-ind)
    O=mul(k2,g1**4,U(1)**2+N*U(2)*(mul(g2,k)-1))
    J=0
    for key,logs in [('q',[H+A-B,H+B-A]),('g',[A+B-H]),('qq',[H]),('qg',[A,B])]:
        table=read('v19jets')['jets'][key]
        val=sum(b**(i+2)*sum(c*s.sympify(x)for x,c in zip(row,colors)) for i,row in enumerate(table))
        J+=mul(val,sum(powx(2*y) for y in logs))
    hard=truncate(old('RR_double')-D+O-mul(g1**2,sw)-J)
    assert all(hard.coeff(b,j)==0 for j in range(3)),series(hard)
    return dict(hard=hard,D=D,O=O,flags=J,old_soft=sw,old_G=pG,old_D=pD,insert_G=dG,insert_D=dD)
def run():
    t=build()
    print('hard pole',vec(t['hard'].coeff(b,3)),flush=True)
    print('hard finite extension',vec(t['hard'].coeff(b,4)),flush=True)
    out={k:series(t[k]) for k in ('hard','D','O','flags','old_soft')}
    out.update({k:[s.factor(v.coeff(b,j)) for j in range(4)] for k,v in t.items() if k not in out})
    return dict(scope='Born CDR b=-eps, stripped F T3. Integrated v15/v19 scheme conversion, finite extension only.',colors=names,
                powers=[-4,-3,-2,-1,0],series=out)
if __name__=='__main__':
    (root/'results/v20ang.json').write_text(json.dumps(run(),indent=1,default=str)+'\n',encoding='utf-8')
