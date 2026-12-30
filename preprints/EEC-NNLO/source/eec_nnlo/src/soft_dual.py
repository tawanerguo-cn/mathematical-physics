"""Single soft surface of the C40 complement in the pinned EERAD3 code.
No physical NNLO coefficient or correction is inferred by this program.
"""
from mpmath import mp
import sympy as s
from pathlib import Path
from itertools import permutations
import json
from moments_ggg_weight import outer,v as f
from abmom_exact import times,clean
from moments_euler import generate
ROOT=Path(__file__).resolve().parents[1]
def analytic():
    u,L=s.symbols('u L')
    a=1-f;H=f/(1-a*u)
    d=1-H;e=H-f
    weight=2*d*e*f/(H*(1-e)*a)
    M=-2+(2*u-1)*(a/H+H/a)-(1+e**2)/(a*H)*L
    R=s.cancel(weight*M*s.diff(H,u))
    b=1-f*f
    coeff=[(2*f**3*(L*f-L+f+1)/a**2,a,3),
           (-4*f**2*(L*f**2-L*f+f**2-f+1)/a**2,a,2),
           (-4*f**2*(L*f**2-L+4*f**2)/b**2,b,1),
           (2*f*(L*f**3-L+f**3+1)/a**2,a,1)]
    poly=s.cancel(R-sum(c/(1-q*u)**j for c,q,j in coeff))
    assert s.Poly(poly,u).degree()==1
    g,T,V=s.symbols('g T V') # log f, Li2(1-f), Li2(1-f^2)
    ans=0
    for j in (0,1):
        c=s.Poly(poly,u).nth(j)
        ans+=(c.subs(L,0)-c.diff(L)/(j+1))/(j+1)
    basis={(a,1):(-g/a,-T/a),(a,2):(1/f,g/a),(a,3):((1+f)/(2*f**2),(g/a-1/f)/2),
           (b,1):(-2*g/b,-V/b)}
    for c,q,j in coeff:
        x,y=basis[q,j]
        ans+=c.subs(L,0)*x+c.diff(L)*y
    Z=s.zeta(2)
    c0=ans.subs({g:0,T:Z,V:Z})
    normal={():c0,(0,):ans.diff(g),(1,0):-ans.diff(T)-2*ans.diff(V),(-1,0):-2*ans.diff(V)}
    terms=clean(times(normal,{():-s.Rational(20,9),(0,):s.Rational(4,3)}))
    result=outer(terms)
    known={(-1,):s.log(2)}
    for j in range(2,5):generate(j,known)
    repl={s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}
    value=s.expand(result.xreplace(repl))
    assert not value.free_symbols
    return dict(HPL=[[list(w),str(c)] for w,c in terms.items()],exact=str(value),numerical=str(value.evalf(42)))

def kernel(d,e,f):
    a=d+e;b=e+f;u=e/(a*b)
    return 2*(-mp.mpf(10)/9+2*mp.log(f)/3)*(-2+(2*u-1)*(a/b+b/a)-(1+e*e)/(a*b)*mp.log(u))

def angle(z):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('expected 0<z<1')
    def body(t):
        D=1-z*t
        y=(1-t)/D
        return sum(kernel(*v) for v in permutations([z*t*y,(1-z)*t/D,1-t]))*(t*y)**2/(2*D)
    return mp.quad(body,[0,.5,1/(1+mp.sqrt(1-z))])

if __name__=='__main__':
    mp.dps=38
    res=analytic()
    print(res['exact'],res['numerical'],flush=True)
    res['interpretation']='coefficient of log(1/y0) in the isolated dual soft-1 surface, CF^2 Tf nf stripped. Moment weight 2z(1-z).'
    res['points']={z:str(angle(z)) for z in (ROOT/'data/nine_z.txt').read_text().split()}
    print(res['points'])
    (ROOT/'results/soft_dual.json').write_text(json.dumps(res,indent=2)+'\n')
