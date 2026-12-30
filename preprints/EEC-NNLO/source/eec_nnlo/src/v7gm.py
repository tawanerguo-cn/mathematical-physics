"""Gauss-Manin connection of a conditional sextic; no identification with the full EEC."""
from v7curve import system,sample,root,json
import sympy as sp
from mpmath import mp
from scipy.integrate import solve_ivp
import numpy as np
t,z=sp.symbols('t z')
K=sp.QQ.frac_field(z)
def s(q):return sp.Rational(int(q.p),int(q.q))
def poly(u):return sum(s(a)*t**i for i,a in enumerate(u.coeffs()))
def times(u):return sp.Poly(u,t,domain=K)
def connection():
    data=sample(5)
    u,A,B,C=system(data);z0,S,r,q,_=data
    T=s(z0*S/(1-z0+z0*S));h=(1-z)/(1-T);c=s(r[2]*q[2])
    f=times(poly(A*B)*((1+h*c-h*T*t)**2-4*h*c))
    assert sp.cancel(f.as_expr().subs(z,s(z0))-poly(A*B*C))==0
    p=f.diff();g=times(sp.diff(f.as_expr(),z))
    b=sp.invert(p,f)
    M=sp.zeros(5,5)
    cert=[]
    for i in range(5):
        h=times(t**i)*g
        u=(h*b)%f
        a=(p*u-h).exquo(f)*sp.Rational(1,2)-u.diff()
        assert a.degree()<=4 and a*f*2+u.diff()*f*2-p*u+h==times(0)
        for j in range(5):M[i,j]=a.nth(j)
        cert.append([str(u.nth(j)) for j in range(6)])
    ix=[0,1,3,4];E=sp.eye(5)[ix,:]
    E[2,2]=sp.cancel(f.nth(5)/(2*f.nth(6)))
    E[3,2]=sp.cancel(f.nth(4)/(2*f.nth(6))-3*f.nth(5)**2/(8*f.nth(6)**2))
    R=(E.diff(z)+E*M).applyfunc(sp.cancel)
    L=R[:,ix]
    assert (R-L*E).applyfunc(sp.cancel)==sp.zeros(4,5)
    return f,E,L,cert,A,B
def matrices(a):return [[str(u) for u in row] for row in a.tolist()]
def verify():
    f,E,M,cert,A,B=connection()
    print('connection ready',flush=True)
    center=sp.Rational(3,5)
    cyc=[sp.Matrix([[1,0,0,0]])]
    for _ in range(3):cyc.append((cyc[-1].diff(z)+cyc[-1]*M).applyfunc(sp.cancel))
    det=sp.Matrix.vstack(*cyc).subs(z,center).det()
    assert det
    print('cyclic',det,flush=True)
    # use rational variable z and a contour around the two fixed, physical branch points
    mp.dps=55
    a,b=(sp.solve(poly(p),t) for p in (A,B))
    q0,q1,q2,q3=sorted(mp.mpf(str(sp.N(x,62))) for x in a+b)
    C=sp.cancel(f.as_expr()/poly(A*B))
    c=sp.lambdify((z,t),C,'mpmath')
    fac=sp.lambdify(z,E,'mpmath')
    def num(y):
        def fun(th,j):
            x=q1+(q2-q1)*mp.sin(th)**2
            return 2*x**j/mp.sqrt((x-q0)*(q3-x)*c(y,x))
        return fac(y)*mp.matrix([mp.quad(lambda th:fun(th,j),[0,mp.pi/2]) for j in range(5)])
    fnum=sp.lambdify(z,M,'mpmath')
    def rhs(y,w):return np.array(fnum(mp.mpf(y)).tolist(),float)@w
    init=num(mp.mpf(3)/5)
    results={}
    for to in ('0.46','0.5','0.75','0.9','0.95','0.99'):
        target=num(mp.mpf(to))
        out=solve_ivp(rhs,(.6,float(to)),np.array(list(init),float),method='DOP853',rtol=4.e-13,atol=3.e-14)
        assert out.success
        err=max(abs(float(x)-a)/(1+abs(float(x))) for a,x in zip(out.y[:,-1],target))
        print(to,mp.nstr(target[0],14),err,flush=True)
        results[to]=dict(value=[mp.nstr(x,41) for x in target],scaled_error=float(err))
    obj={'F':str(f.as_expr()),'basis':matrices(E),'M':matrices(M),'primitives':cert,'cyclic_det_at_3_5':str(det),
          'initial':[mp.nstr(x,45) for x in init],'J':results,'warning':'These are periods of the conditional curve only.'}
    (root/'results/v7gm.json').write_text(json.dumps(obj,indent=1)+'\n')
    return obj
if __name__=='__main__':verify()
