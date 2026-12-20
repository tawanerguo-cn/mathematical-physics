"""Cross-check the complementary-edge diagnostic in the exchange term only.

Direct soft limit, angular average, cut slope from Mellin moments and
alternating double sums. No HPL library or EERAD3 runtime required.
"""
from itertools import permutations, combinations
from pathlib import Path
import json
import sympy as s
import numpy as np
from exch_kernel import c40

OUT=Path(__file__).resolve().parents[1]/'results'

def routing():
    edges=list(combinations(range(1,5),2))
    a,b,c,d,e,f=args=s.symbols('a b c d e f')
    def act(p):
        return tuple(args[edges.index(tuple(sorted((p[i-1],p[j-1]))))] for i,j in edges)
    assert not any(act(p)==args[::-1] for p in permutations(range(1,5)))
    assert act((2,1,4,3))==(a,e,d,c,b,f)
    assert s.cancel(c40(*args)-c40(*act((1,4,3,2))))==0
    assert s.cancel(c40(*act((2,1,4,3)))-c40(*act((2,3,4,1))))==0
    rho=s.symbols('rho', positive=True)
    def mercedes(p):
        return s.factor(c40(*p).subs({a:rho/3,b:rho/3,c:rho/3,d:(1-rho)/3,e:(1-rho)/3,f:(1-rho)/3}))
    paths={k:mercedes(p) for k,p in [('1234',args),('2143', act((2,1,4,3))),('dual',args[::-1])]}
    residues={k:s.limit(rho**2*q,rho,0) for k,q in paths.items()}
    assert residues=={'1234':0,'2143':0,'dual':s.Rational(1,4)}
    return dict(mercedes=paths,rho2_limit=residues)

def average():
    r,A,H,x,y,t=s.symbols('rho A H x y t',positive=True)
    d,e,f=1-H,A+H-1,1-A
    # Homogeneity with s1234=1. All hard invariants here are at rho=0.
    p=s.factor(s.limit(r*r*c40(f,e,d,y*r,(1-x-y)*r,x*r),r,0))
    Z=e/(A*H)
    B=s.cancel(p*y).subs(y,0)
    C=s.cancel(p-B/y)
    assert s.cancel(C.diff(y,2))==0
    U=s.cancel(C.subs({x:A*t,y:H*(Z+(1-2*Z)*t)}))
    Q=s.cancel(B.subs(x,A*t)/(H*(t-Z)))
    assert s.cancel(U+2-H/A*(2*Z-1)-(1+e**2)/(2*A*H*t))==0
    assert s.cancel(Q+A/H-(1+e**2)/(2*A*H*t))==0
    m=-2+(2*Z-1)*(A/H+H/A)-(1+e**2)*s.log(Z)/(A*H)
    # Hard three-leg moment, including all unordered pairs.
    g=d+f
    W=d*(1-d/(A*g))+e*(1-Z)+f*(1-f/(H*g))
    assert s.cancel(W-2*d*e*f/(A*H*g))==0
    return dict(soft_limit=p,phi_regular=U,phi_sign=Q,mean=m)

def one_dimensional():
    F,w=s.symbols('F w')
    A=1-F
    D=1-A*w
    C=1-(1-F**2)*w
    W=2*A*F*w*(1-w)/C
    M1=-2+(2*w-1)*(A*D/F+F/(A*D))
    M2=-(D**2+(A*F*w)**2)/(A*F*D)
    J=A*F/D**2
    L,T,U=s.symbols('L T U')
    I1={1:s.Integer(1),w:s.Rational(1,2),1/D:-L/A,1/D**2:1/F,1/D**3:(1/F**2+1/F)/2,1/C:-2*L/(1-F**2)}
    I2={1:-s.Integer(1),w:-s.Rational(1,4),1/D:-T/A,1/D**2:L/A,1/D**3:(L/A-1/F)/2,1/C:-U/(1-F**2)}
    val=0
    for m,table in [(M1,I1),(M2,I2)]:
        table={s.factor(k):v for k,v in table.items()}
        for term in s.Add.make_args(s.apart(m*W*J,w)):
            c,k=term.as_independent(w,as_Add=False)
            val+=c*table[s.factor(k)]
    coeff=[-6*F+3-6/(F+1)+4/(F+1)**2-1/A,
           5*F+12+6/(F+1)-10/(F+1)**2+4/(F+1)**3-15/A+3/A**2,
           2*F+6-12/A+6/A**2,-4*F**2/(1-F**2)**2]
    assert s.cancel(val-sum(k*v for k,v in zip([1,L,T,U],coeff)))==0
    return coeff

def odd_sums(weight):
    """t(p,q) from alternating Li_{p,q}. Single leading regularized 1 only."""
    h=s.Rational(1,2)
    z2,z3,z4,l,li4=s.zeta(2),s.zeta(3),s.zeta(4),s.log(2),s.polylog(4,h)
    z=-15*z4/8-z2*l**2/2+7*z3*l/4+l**4/12+2*li4
    S=(1,-1)
    def L(p,x):
        if p==1: return 0 if x==1 else -l
        return s.zeta(p)*(1 if x==1 else h**(p-1)-1)
    def T(p,x,y):
        return s.Symbol('L'+str(p)+str(2+x)+str(2+y))
    rel=[]
    for p in range(1,weight):
        q=weight-p
        if p>1: rel.append(sum(T(p,x,y) for x in S for y in S)-h**(weight-2)*T(p,1,1))
        for x in S:
            for y in S:
                A=L(p,x)*L(q,y)
                rel.append(A-L(weight,x*y)-T(p,x,y)-T(q,y,x))
                rel.append(A-sum(s.binomial(q-1+i,i)*T(q+i,y,x*y) for i in range(p))
                           -sum(s.binomial(p-1+j,j)*T(p+j,x,x*y) for j in range(q)))
    if weight==4:rel.append(T(weight-1,-1,1)-z)
    var=[T(p,x,y) for x in S for y in S for p in range(1,weight)]
    sol,=s.solve(rel,var,dict=True)
    assert all(s.expand(eq.subs(sol))==0 for eq in rel)
    def odd(p):
        return s.expand(sum(x*y*sol[T(p,x,y)] for x in S for y in S)/4)
    return {p:odd(p) for p in range(2,weight)}

def moments():
    h=s.Rational(1,2)
    z2,z3,z4,l,li4=s.zeta(2),s.zeta(3),s.zeta(4),s.log(2),s.polylog(4,h)
    t21=odd_sums(3)[2]
    data=odd_sums(4)
    t31,t22=data[3],data[2]
    x=s.symbols('x',positive=True)
    chi=s.polygamma(1,x+1)/x
    D1_half=[8*t21,-16*(t22+2*t31)]
    D1_3=[D1_half[m]-s.diff(chi,x,m).subs(x,h) for m in (0,1)]
    D1_1=[z3,-z2*z2/2]
    def D2(y,D1):
        di=s.polygamma(0,y)+s.EulerGamma
        tri=s.polygamma(1,y)
        tetra=s.polygamma(2,y)
        return [2+(1-y)*D1[0]-y*tri-di,-D1[0]+(1-y)*D1[1]-2*tri-y*tetra]
    A={1:[l,-z2/2,3*z3/2]}
    for k in (1,2):
        A[k+1]=[(s.Rational(1,k*2**k) if m==0 else 0)+(1-s.Rational(1,k))*A[k][m]-s.Rational(m,k)*A[k][m-1] for m in range(3)]
    poly=-6/(x+1)+3/x+s.diff(5/(x+1)+12/x,x)+2*chi.subs(x,x+1)+6*chi
    out=[]
    for m in (0,1):
        res=s.diff(poly,x,m).subs(x,1)
        res+=-6*A[1][m]+4*A[2][m]+6*A[1][m+1]-10*A[2][m+1]+4*A[3][m+1]
        res+=[15*z2-3,7*z2-30*z3][m]
        res+=-12*D1_1[m]+6*D2(1,D1_1)[m]-2*h**m*D2(3*h,D1_3)[m]+(2*l if m==0 else 0)
        out.append(s.expand(s.expand_func(res).subs({s.polygamma(1,3*h):3*z2-4,s.polygamma(2,3*h):16-14*z3})))
    return out

def quadrature(n):
    x,w=np.polynomial.legendre.leggauss(n)
    x=(x.astype(np.longdouble)+1)/2
    u=x**4/2
    v=1-u
    w=w*x**3
    t,tc,y=np.r_[u,v],np.r_[v,u],np.r_[w,w]
    F,A,w=[j[:,None] for j in (t,tc,y)]
    D=A*tc; E=A*t; H=E+F; Z=t/H
    W=2*D*E*F/(A*H*(D+F))
    M=-2+(2*Z-1)*(A/H+H/A)-(1+E*E)*np.log(Z)/(A*H)
    h=(6*np.log(F)-10)/9
    K=M*W*A*w*y
    return [np.sum(K),np.sum(K*np.log(F)),np.sum(2*h*K)]

def main():
    data=dict(routing=routing(),angular=average(),coefficients=one_dimensional())
    p,q=moments()
    slope=s.expand(-20*p/9+4*q/3)
    values=[p,q,slope]
    data['meaning']='Isolated dual soft-1 log slope only. Entries M0, M1, -20 M0/9 + 4 M1/3.'
    data['exact']=values
    data['decimal']=[v.evalf(46) for v in values]
    data['quadrature']={n:quadrature(n) for n in (16,24,32,48,64,96)}
    assert max(abs(float(x)-float(y)) for x,y in zip(values,data['quadrature'][96]))<1e-13
    print(slope,slope.evalf(46))
    (OUT/'exch_dual.json').write_text(json.dumps(data,indent=2,default=str)+'\n')

if __name__=='__main__':
    main()
