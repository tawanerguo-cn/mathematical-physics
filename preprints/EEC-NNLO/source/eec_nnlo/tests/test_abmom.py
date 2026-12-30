"""Independent checks of the secondary-radiation SS C moment."""
from pathlib import Path
import json,sys
from mpmath import mp
import sympy as s
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import abmom as ab

def momenta(a,b):
    c=1-a-b
    y=np.array([1-a,1-b,1-c])
    ct=1-2*c/(y[0]*y[1])
    u=np.array([0.,0.,1.])
    v=np.array([np.sqrt(1-ct*ct),0.,ct])
    n=np.array([u,v,-(y[0]*u+y[1]*v)/y[2]])
    return y,n

def check_trace(a,b):
    # Spatial part of the vector-current density matrix in the parent rest frame.
    y,n=momenta(a,b)
    p=np.column_stack([y/2,n*(y[:,None]/2)])
    g=np.zeros((4,4,4),complex)
    g[0]=np.diag([1.,1.,-1.,-1.])
    g[1:,:2,2:]=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    g[1:,2:,:2]=-g[1:,:2,2:]
    sig=np.array([1.,-1.,-1.,-1.])
    k,h,l=np.einsum('ai,i,ijk->ajk',p,sig,g)
    def gamma(i,r):
        return g[r]@(k+l)@g[i]/b-g[i]@(h+l)@g[r]/a
    def tr(i,j):
        return sum(-sig[r]*np.trace(k@gamma(i,r)@h@g[0]@gamma(j,r).conj().T@g[0]) for r in range(4))
    val=np.array([[tr(i,j) for j in range(4)] for i in range(4)])
    ref=np.zeros((4,4))
    ref[1:,1:]=4*sum(Y*Y*(np.eye(3)-np.outer(N,N)) for N,Y in zip(n[:2],y[:2]))/(a*b)
    return np.max(abs(val-ref))/np.max(abs(ref))

def check_angles(a,b,r):
    y,n=momenta(a,b)
    s=np.array([a,b,1-a-b])
    c,w=np.polynomial.legendre.leggauss(82)
    phi=2*np.pi*np.arange(120)/120
    C,P=np.meshgrid(c,phi,indexing='ij')
    V=np.stack([np.sqrt(1-C*C)*np.cos(P),np.sqrt(1-C*C)*np.sin(P),C],axis=-1)
    d=V@n.T
    den=1+r*d
    R=1-r*r
    u=s*y/np.prod(y)
    z=R*u*den/den.prod(axis=-1,keepdims=True)
    weight=(z*s).sum(axis=-1)
    pol=(3*d[:,:,:2]**2-1)@y[:2]**2
    obs=[np.sum(x.mean(axis=1)*w/2) for x in [weight,weight*pol]]
    p=np.sqrt(u)*r
    K=np.arcsinh(p/np.sqrt(R))/(p*np.sqrt(R+p*p))
    D=np.arctanh(r)/r
    H=(K-1+2*(1-u)*(1-D))/r**2
    J=s*u*R
    ref=[J@K, J@(3*H-K)*sum(y[:2]**2)+12*(J[:2]*s[:2])@(H[:2]-(D-1)/r**2)]
    return max(abs(np.array(obs)-ref))

def direct(r,N):
    # Unsummed Dalitz variables. Integrate each decay triangle directly instead of using A(w),U(w).
    def sample(t,x):
        b=[t*x,t*(1-x),1-t]
        y=[1-v for v in b]
        V=y[0]**2+y[1]**2
        D=mp.atanh(r)/r
        R=1-r*r
        F=H=0
        for i,c in enumerate(b):
            w=c*y[i]/mp.fprod(y)
            h=r*mp.sqrt(w)
            K=mp.asinh(h/mp.sqrt(R))/(h*mp.sqrt(R+h*h))
            U=(K-1+2*(1-w)*(1-D))/r**2
            F+=c*V*(D-w*K)
            H+=c*V*(3*(D-1)/r**2-D-w*(3*U-K))
            if i<2:H-=12*c*c*w*(U-(D-1)/r**2)
        return t*R*(I*F+A*H)/(b[0]*b[1])*r*r/6
    with mp.workdps(54):
        r=mp.mpf(r)
        I,A=ab.prod(r)
        g=list(ab.grid(N,4))
        obs=mp.fsum(ta*xa*sample(t,x) for (t,ta) in g for (x,xa) in g)
        tab=[(w,q*f,q*h) for w,q in ab.grid(38,5) for f,h in [ab.decay(w)]]
        want=mp.fsum(list(ab.at_r(r,tab))[1:])
        return str(abs(obs-want))

def polynomial():
    # Longitudinal single-detector projection and auxiliary invariant weight.
    a,b,w=s.symbols('a b w')
    c=1-a-b
    A=s.integrate(s.cancel(s.integrate(c,(b,0,1-a))/(1-a)),(a,0,1))
    D=s.integrate(s.cancel(s.integrate(c/(a+b),(b,0,1-a))),(a,0,1))
    assert 3*(2*A+2*D)==s.Rational(9,2)
    # y -> 1 - w t. Integral of 2*w*t^2*(1-t)/(1-w*t)^3.
    primitive=2*((w-1)*(-1/(2*b**2))-(3-2*w)/b+(w-3)*s.log(b)+b)/w**3
    aux=primitive.subs(b,1)-primitive.subs(b,1-w)
    assert s.simplify(aux-(w*(6-5*w)+2*(1-w)*(3-w)*s.log(1-w))/(w**3*(1-w)))==0

def test_moment():
    polynomial()
    raw=json.loads((ROOT/'results/abmom_exact.json').read_text())
    c=s.sympify(raw['total'])
    expect=-s.Rational(4040959,432000)-283*s.pi**2/320-s.zeta(5)+917*s.zeta(3)/2000+s.pi**2*s.zeta(3)/5+18263*s.pi**4/108000
    assert s.expand(c-expect)==0
    assert s.expand(s.sympify(raw['real_subtracted'])+3*s.sympify(raw['Bss'])/2-c)==0
    records=json.loads((ROOT/'results/abmom.json').read_text())
    delta=[str(abs((c-s.Rational(row['moment'])).evalf(9))) for row in records]
    assert float(delta[-1])<5e-22
    assert abs(float(records[-1]['Bss_residual']))<2e-22
    quick=ab.integrate(18,4,48)
    assert abs(float(quick['moment'])-float(c))<1.e-9
    return delta

def test_tensor():
    points=[(.11,.25),(.42,.39),(.84,.04),(.003,.98)]
    trace=max(check_trace(*t) for t in points)
    ang=max(check_angles(*t,r) for t in points for r in (.12,.43,.85))
    assert trace<5e-13 and ang<2e-12,(trace,ang)
    return trace,ang

if __name__=='__main__':
    d=test_moment()
    t,a=test_tensor()
    v={r:direct(r,24) for r in ['0.25','0.85']}
    print(t,a,d,v)
    assert max(map(float,v.values()))<1e-9
    (ROOT/'results/abmom_checks.json').write_text(json.dumps(dict(trace_rel=t,angle_abs=a,abs_errors=d,direct_dalitz_abs=v),indent=2))
