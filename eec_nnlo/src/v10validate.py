"""Independent full-dimensional tests, simplex symmetries and two highest poles."""
from v10ibp import root,json,build,C,read
import numpy as np
from scipy.special import hyp2f1,roots_legendre,gamma
import sympy as sp
from v10match import color_table,basis,F,N,f,A,A1,W,H
def folds():
    import v9factor as t
    raw=json.loads((root/'results/v9shape.json').read_text())
    for k,rows in raw.items():
        w=[tuple(map(t.read,p)) for p in rows['full']]
        for u,v,i in [(t.z,t.y,0),(t.y,t.x,1)]:
            def shift(r):
                w=list(t.T.gens())
                w[5],w[6]=u,v
                return r.compose(*w)
            for j,l in [(2,i),(3,3)]:
                n,d=w[j];p,q=w[l]
                assert shift(n)*q==shift(d)*p
def at(q,a,b,e):
    from v9factor import read
    p=read(q)
    return sum(float(w)*a**int(k[5])*b**int(k[6])*e**int(k[10]) for k,w in p.terms())
def check(b,n):
    w,u=roots_legendre(n);s=(1+w)/2;wt=u[:,None]*u/4
    # unordered simplex
    y=s[:,None];z=(1-y)*s;x=(1-y)*(1-s)
    R=y*z/((1-y)*(1-z))
    G=(1-R)*hyp2f1(1,1,1+b,R)
    measure=wt*(1-y)*(x*y*z)**b
    v=dict(base=measure.sum(),cross=(measure/((1-y)*(1-z))).sum(),
           Gmain=(measure*G/(x*y*z)).sum(),Gcross=(measure*G/((1-y)*(1-z))).sum())
    assert abs(v['base']*gamma(3+3*b)/gamma(1+b)**3-1)<1e-12
    raw=json.loads((root/'results/v9ordered.json').read_text())
    ibp=json.loads((root/'results/v10ibp.json').read_text())
    t=s[:,None];u=s[None,:];D=1+t+t*u
    r=[1/((1+u)*(1+t*u)),u/((1+u)*(1+t)),t*t*u/((1+t)*(1+t*u)),0]
    vals={}
    for key,row in raw.items():
        direct=sum(at(p,t,u,b)/at(d,t,u,b)*(1-q)*hyp2f1(1,1,1+b,q) for q,(p,d) in zip(r,row))
        direct=(wt*direct*6*(t*t*u/D**3)**b/(b*t*u)).sum()
        q=sum(float(sp.sympify(p.replace('^','**')).subs({'b':b})/sp.sympify(d.replace('^','**')).subs({'b':b}))*v[k] for k,(p,d) in ibp[key].items())
        vals[key]=[float(q),float(direct),float(abs(q-direct)/(abs(q)+abs(direct)))]
    return vals
def high():
    # integral of the regular part of each splitting, and new dipole contributions
    S=2*F+N;ell=2*F*W+N*H
    q=sp.Rational(3,2)*F;g=sp.Rational(11,6)*N;r=-sp.Rational(2,3)*f
    m=S*(2*q+g+r)+(2*N*q+N*g+(2*F-N)*r)/2
    l=S*S/2+S*N/4
    ds=-(S+N/2)*ell+A*S*(11*N-4*f)/24
    V=[sp.Poly(F*v,F,N,f)for v in (A*l,A1*l+ds+A*m)]
    ref=color_table()
    for c in (F**3,F**2*N,F*N**2,F**2*f,F*N*f,F*f**2):
        for j,u in enumerate(V):
            assert sp.expand(u.coeff_monomial(c)+ref['RV'][str(c)][j]+ref['VV'][str(c)][j])==0
if __name__=='__main__':
    folds();high()
    out={}
    for b in (3.375,4.25):
        a=check(b,80);c=check(b,155)
        out[b]=dict(low=a,high=c)
        print(b,max(k[-1] for k in a.values()),max(k[-1] for k in c.values()))
        assert max(k[-1] for k in c.values())<1.e-9
    (root/'results/v10validate.json').write_text(json.dumps(out,indent=1)+'\n')
