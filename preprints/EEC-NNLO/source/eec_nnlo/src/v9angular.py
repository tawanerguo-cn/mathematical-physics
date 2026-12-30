"""Independent angular checks of double-soft master and two highest Born poles."""
from v9dipole import *
from scipy.special import roots_jacobi
import numpy as np
import sympy as sp
def angular_raw(a,n):
    h=1+a
    t,w=roots_jacobi(n,a,a)
    # use distinct orders to avoid over-sampling the diagonal
    s,l=roots_jacobi(n+1,a,a)
    c,f=roots_jacobi(n+3,a-.5,a-.5)
    x=(t+1)[:,None]/2;y=(s+1)[None,:]/2
    X=x*(1-x);Y=y*(1-y)
    R=x+y-2*x*y
    U=np.sqrt(X*Y)
    z=np.zeros(3)
    B=w[:,None]*l[None,:]/w.sum()/l.sum()
    for p,j in zip(c,f/f.sum()):
        d=R-2*p*U
        so=2*p/(U*d);K=(x-y)**2/d**2
        z+=j*np.array([np.sum(B*r) for r in ((1-R/2)*so+h*K-2/d,1/d-K,so)])
    return z
def gamma_test():
    out=[]
    for a in (2,3,4):
        exact=np.array(list(map(float,angular(mp.mpf(a)))))
        for n in (42,94,168):
            z=angular_raw(a,n)
            d=max(abs(z-exact)/(1+abs(exact)))
            out.append([a,n,z.tolist(),float(d)])
            print(a,n,exact,z,d,flush=True)
    return out
def series():
    # Angular Z(eta)=3F2(1,1,a;1+a,2+2a;1). Independent evaluation.
    out=[]
    for a in map(mp.mpf,('.1','.01','.001','.0001')):
        M=angular(a)
        U=angular(a,True)
        ratio=(U[0]-M[0])/a**3
        print(mp.nstr(a,8),mp.nstr(ratio,12))
        out.append([str(a),mp.nstr(M[0],35),mp.nstr(ratio,20)])
    return out
def high():
    from ibp_poles import F,C,f,A,A1,W,H,color_table,basis
    t=sp.symbols('eps')
    a=-t;h=1+a;K=(1+2*a)/a
    Z=1+a
    L=2*K*h/a*Z+K*(h/(2*h+1)-4)
    Q=K*2*h/(2*h+1)
    L0=sp.series(t**2*(1+4*t)*L/8,t,0,2).removeO()
    Q0=sp.series(t**2*(1+4*t)*Q/4,t,0,2).removeO()
    assert L0==sp.Rational(1,4)+11*t/24 and Q0==-t/6
    S=2*F+C
    log=2*F*W+C*H
    cQ=3*F/2;cG=11*C/6;cP=-2*f/3
    hard=S*(2*cQ+cG+cP)+(C*(2*cQ+cG)+(2*F-C)*cP)/2
    soft=F*(S**2*(A+A1*t)/2-S*log*t+(C*L0+f*Q0)*(S*(A+A1*t)-2*log*t))
    total=sp.Poly(soft+t*F*hard*A,F,C,f)
    tbl=color_table()
    mon=(F**3,F**2*C,F*C**2,F**2*f,F*C*f)
    m=sp.Poly(soft,F,C,f)
    for c in mon:
        for j in (0,1):
            actual=sp.expand(total.coeff_monomial(c)).coeff(t,j)
            assert not sp.expand(actual-tbl['RR'][str(c)][j])
            assert not sp.expand(actual+tbl['RV'][str(c)][j]+tbl['VV'][str(c)][j])
    doc=json.load(open(root/'results/v9dipole.json'))
    fn=sp.lambdify((A,A1,W,H),[sp.expand(m.coeff_monomial(c)).coeff(t,j) for c in mon for j in (0,1)],'mpmath')
    vals={}
    for z,pt in doc['points'].items():
        xx=fn(*basis(z))
        yy=[mp.mpf(pt['total'][c][j]) for c in names for j in (0,1)]
        diff=max(abs(x-y)/(1+abs(x)) for x,y in zip(xx,yy))
        print(z,mp.nstr(diff,5),flush=True)
        assert diff<mp.mpf('1e-20')
        vals[z]=mp.nstr(diff,10)
    return dict(gg=str(L0),qq=str(Q0),hard=str(hard),angles=vals)
if __name__=='__main__':
    mp.dps=46
    data=dict(raw=gamma_test(),poles=high(),series=series())
    (root/'results/v9angular.json').write_text(json.dumps(data,indent=1)+'\n')
