"""Analytic leading-power prediction for the residual combination, with known terms subtracted."""
import json
from pathlib import Path
import sympy as s
from functools import lru_cache
import endpoints as e

D=Path(__file__).resolve().parents[1]/'results'
def read(tag):return json.loads((D/(tag+'.json')).read_text())
L=s.Symbol('L')
b=s.Rational(2,3)
@lru_cache(None)
def prediction():
    def pol(d,k=1):return sum(L**j*s.sympify(x) for j,x in enumerate(d))*k
    def proj(arr,n):return pol([x.expand().coeff(e.CF,n-1).coeff(e.F,1) for x in arr])
    V=read('abss_contact')['all_at_Q']
    out={}
    for i,(key,f) in enumerate([('small',e.small),('back',e.back)]):
        g=read('loc3_end')[str(i)]
        x=read('exch_'+key)['exact']
        v=pol(V[key]);X=s.sympify(x['c'])+2*b*L*s.sympify(x['b'])
        d3=s.sympify(g['D3']['-2'])
        f0=s.sympify(g['F0']['-2'])
        C=proj(f(),3)
        B=s.Rational(3,2)*proj(f(2),2)
        det=v+d3-2*X-s.Rational(10,9)*f0
        out[key]={k:o.expand() for k,o in dict(V=v,D3=d3,F0=f0,minus2X=-2*X,det=det,B1p5=B,raw=C-det,residual=C-det-B,full=C).items()}
    return out

def rg():
    A,T,V,I,R,X,B,L,eps=s.symbols('A T V I R X B L eps')
    # R is the labelled two-gauge-boson Born real integral, X is its separate exchange channel.
    G=R-2*I+V+I
    assert s.expand(G+I+V-R-2*V)==0
    H=s.Symbol('H')
    F0=2*(B+2*X-H)
    coeff=dict(V=-A,minus2X=4*b*X,D3=-b*H,Pfin=-b*H,F0=-b*F0)
    total=sum(coeff.values()).expand()
    assert (total+A+2*b*B).expand()==0
    # Complete L dependence of the projected LP polynomials and endpoint data.
    got=e.coefficients(scale_log=L)
    for name,f in [('small',e.small),('back',e.back),('total',e.total),('v1',e.v1)]:
        def pick(f,k):
            x=f(k)
            return x if isinstance(x,list) else [x]
        def color(x,n,ff=0):
            return x.expand().coeff(e.CF,n).coeff(e.CA,0).coeff(e.F,ff)
        for i,z in enumerate(got[name] if isinstance(got[name],list) else [got[name]]):
            p,q=pick(f,1),pick(f,2)
            x=color(p[i],1) if i<len(p) else 0
            y=color(q[i],2) if i<len(q) else 0
            z=color(z,2,1)
            assert (z-z.subs(L,0)+L*(x+2*b*y)).expand()==0
    return dict(**coeff,total=total)

def hcollinear():
    y=s.Symbol('y')
    w=1-y
    P=(1+w**2)/y
    def mon(m):
        if m==0:return -s.zeta(2),2*s.zeta(3),s.zeta(3),s.zeta(3)
        h=s.harmonic(m);g=s.harmonic(m,2)
        return -h/m,(h*h+g)/m,h/m**2+(g-s.zeta(2))/m,s.zeta(2)/m-h/m**2
    def block(weight,ay,aw):
        f=-s.integrate(weight,(y,0,1))
        for (m,),c in s.Poly((weight*(1+w**2)).expand(),y).terms():
            K,Q,M,U=mon(s.Integer(m))
            f-=c*((2*L+3)*K+2*aw*Q+2*ay*M+2*U)
        return f
    a=block(w*y,1,1)
    d=block(w,-1,1)+block(y,1,-1)
    r=dict(small=a.expand(),back=d.expand())
    inputs=read('loc3_end')
    for i,v in enumerate(r.values()):
        assert (s.sympify(inputs[str(i)]['H0']['-2'])-v).expand()==0
    return r
def save():
    obj=dict(prediction=prediction(),scale_L=rg(),H0_coll=hcollinear())
    (D/'audit3_lp.json').write_text(json.dumps(obj,default=str,indent=2)+'\n')
    for k,d in obj['prediction'].items():print(k,'residual',d['residual'])
if __name__=='__main__':save()
