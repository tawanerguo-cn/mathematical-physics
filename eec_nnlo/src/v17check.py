"""Bare RR pole prediction through 1/epsilon^3, angular integration in finite sums.
No use of v15 counterterms until the cross-check. CDR, Born, dz, a=as/(2 pi)."""
import json
from pathlib import Path
from functools import lru_cache
import sympy as s
from mpmath import mp
from ibp_insertions import antenna_qq,antenna_gg,N,n,F,C,f,e
root=Path(__file__).resolve().parents[1]
R=s.Rational
H,A,B=s.symbols('H A B')
colors=(F**2,F*C,C**2,F*f,C*f,f**2)
names=('FFF','FFA','FAA','FFf','FAf','Fff','S')
def pair_prediction():
    def extract(expr):
        return [expr.expand().coeff(e,i) for i in (-4,-3)]
    # Convert the two raw two-leg antennae, treating n=2f.
    q=[(2*F*s.cancel(v/(N-1/N)).expand().xreplace({1/N:C-2*F,N:C})).subs(n,2*f) for v in extract(antenna_qq()[-1])]
    g=[v.xreplace({1/N:C-2*F,N:C}).subs(n,2*f) for v in extract(antenna_gg()[-1])]
    aq=3*F;ag=(11*C-4*f)/3
    q[0]-=2*F**2;g[0]-=2*C**2
    q[1]-=2*F*aq;g[1]-=2*C*ag
    assert not (q[0]-F*C/2).expand() and not (g[0]-C*C/2).expand()
    S=2*F+C
    L=(2*F-C)*H+C*(A+B)
    raw=[S**2/2+q[0]+g[0]/2,S*(aq+ag/2-L)+q[1]+g[1]/2-C*L/2]
    def decompose(expr):
        p=s.Poly(expr,F,C,f)
        cs=[p.coeff_monomial(c) for c in colors]
        assert not (expr-sum(x*c for x,c in zip(cs,colors))).expand()
        return cs+[s.S.Zero]
    return list(map(decompose,raw))
z,u,L,M,D=s.symbols('z u L M D')
r=1-z
@lru_cache(None)
def primitive(p):
    def I(j):return (1-r**j)/j if j else -M
    if p==0:return (-M,-M**2/2,-D,-D-M**2/2)
    q=min(p,0);h=max(p,0)
    X=-sum(I(j+1) for j in range(q,h))/abs(p)
    Y=-sum(r**(p-1-j)*I(j+1) for j in range(q,h))/abs(p)
    return I(p),(-r**p*M-I(p))/p,X,Y
def simp(expr):
    return sum(s.factor(c)*L**i*M**j*D**k for (i,j,k),c in s.Poly(expr,L,M,D).terms())
def angular_basis():
    a=(1-u)*(u-r)/(z*u);b=r*(1-u)/(z*u);c=(u-r)/z
    # The three possible assignments of the hard qq edge.
    ans=[0]*4
    for j,(h,x,y) in enumerate([(a,b,c),(b,c,a),(c,a,b)]):
        w=(1-u)**2*(u-r)**2/(2*z**5*u**3)
        for tree,which in [(2*h/(x*y)+x/y+y/x,0),(-x/y-y/x-2,1)]:
            poly=s.Poly(s.cancel(w*tree*u**6),u)
            for (m,),coeff in poly.terms():
                I,U,X,Y=primitive(m-5)
                logs=(L*I+X+Y-U,M*I+X-U,Y)
                ans[which]+=coeff*I
                if not which:
                    ans[2]+=coeff*logs[j]
                    ans[3]+=coeff*(sum(logs)-logs[j])
    return list(map(simp,ans))
def combine(p,basis):
    t,q,h,g=basis
    out=[]
    for a,b in zip(*p):
        assert b.coeff(A)==b.coeff(B)
        out.append([a*t,a*(q-h-g)+b.subs({H:0,A:0,B:0})*t+b.coeff(H)*h+b.coeff(A)*g])
    return out
@lru_cache(None)
def mellin(p):
    # Laurent principal part and constant at s=p+delta by the Euler beta integral.
    assert p<=0
    d=s.Symbol('d')
    x=p+d
    P=s.zeta(2)*d-s.zeta(3)*d*d-sum(1/(d-k) for k in range(-p))
    Q=s.diff(P,d)
    ff={(0,0,0):1/x,(1,0,0):-1/x**2,(0,1,0):-P/x,(1,1,0):P/x**2-Q/x,
        (0,2,0):(P**2+s.zeta(2)-Q)/x,(0,0,1):(s.zeta(2)-P/x)/x}
    return {k:s.series(v,d,0,1).removeO().expand() for k,v in ff.items()}
def moment(a):
    terms=s.Poly(s.cancel(6*z**5*r*a),z,L,M,D)
    out=s.expand(sum(v*mellin(i-3)[j,k,l] for (i,j,k,l),v in terms.terms()))
    assert not out.has(s.Symbol("d")),out
    return out
def load(tag):
    return json.loads((root/f'results/{tag}.json').read_text())
def evaluator(chi):
    return s.lambdify((z,L,M,D),chi,'mpmath',cse=True)
def at(fn,x):
    x=mp.mpf(x)
    return fn(x,mp.log(x),mp.log1p(-x),mp.polylog(2,x))
def check(pred,basis,mom):
    data=load('v15forest')['blocks']
    for i in range(6):
        for j in (0,1):
            v=pred[j][i]
            for ks in [('RR_double',),('RR_minus_I4','S1_outer_soft','S1_outer_collinear')]:
                assert s.expand(v-sum(s.sympify(data[k][i][j]) for k in ks))==0
    mp.dps=170
    fn=evaluator(combine(pred,basis))
    points={}
    tree=load('ibp_three')['points']
    angular=load('v15angles')['points']
    for x,v in load('v12angles')['points'].items():
        a=at(fn,x)
        rel=lambda a,b:abs(float(a)-float(b))/(1+abs(float(a)))
        diff=lambda t:max(rel(a[i][j],t[i][j]) for i in range(len(t)) for j in range(2))
        check1=diff(angular[x]['RR_double'])
        check2=diff(v['RR'])
        t,q,h,g=at(evaluator(basis),x)
        d=max(rel(w,vv) for w,vv in zip([t,q-h-g],tree[x]['A_over_CF_eps012']))
        err=max(check1,check2,d)
        assert err<1.e-11
        points[x]=dict(coeff=[[mp.nstr(t,28) for t in row] for row in a],max_scaled_error=err)
    # Integrate the closed angular result on the open interval; no endpoint contacts.
    fn=evaluator(basis)
    vals=[mp.zero]*4
    step=24
    for i in range(-88,89):
        g=mp.mpf(i)/step
        x=1/(1+mp.exp(-mp.pi*mp.sinh(g)))
        y=at(fn,x)
        wt=6*mp.pi*mp.cosh(g)*(x*(1-x))**2/step
        vals=[v+wt*t for v,t in zip(vals,y)]
    err=max(abs(mp.mpf(str(t.evalf(60)))-v) for v,t in zip(vals,mom))
    print('mom error',mp.nstr(err,5),flush=True)
    assert err<mp.mpf('5e-19')
    return points,float(err)
def run():
    pred=pair_prediction()
    basis=angular_basis()
    mom=list(map(moment,basis))
    assert s.expand(mom[0]-4*s.pi**2+33)==0
    print('basis moments',mom,flush=True)
    points,err=check(pred,basis,mom)
    total=[[s.expand(w) for w in y] for y in combine(pred,mom)]
    print(total,flush=True)
    return dict(scope='Born CDR dz bare RR high poles; L=log(z), M=log(1-z), D=Li2(z); no finite term',
        colors=names,powers=[-4,-3],hard_weights=pred,basis=basis,basis_moment=mom,
        angular=combine(pred,basis),C_parameter=total,moment_error=err,points=points)
if __name__=='__main__':
    (root/'results/v17check.json').write_text(json.dumps(run(),indent=1,default=str)+'\n')
