"""Cross-check bare RV through b^-2 without W, RR, VV, or the I4' operator.

At fixed four-body kinematics the coefficient of the explicit double pole
is minus the sum of the external Casimirs. Only that pole multiplies the
subtracted four-body finite difference at this order.
"""
from functools import lru_cache
from pathlib import Path
import json
from mpmath import mp
import numpy as np
import sympy as s
import ibp_vv
import nlo

F,N,f,H,A,B,Z,V,b,hq,hg=s.symbols('F N f H A B Z2 Z3 b hF hA')
colors=(F*F,F*N,N*N,F*f,N*f,f*f)
S=2*F+N
L=(2*F-N)*H+N*(A+B)
L2=(2*F-N)*H*H+N*(A*A+B*B)
R=s.Rational

@lru_cache(None)
def kernel():
    k=1-Z*b*b/2
    # s_ab/[x(1-x)]<1 and two Sudakov boxes. q,g,p include a factor b.
    q=1-3*b/2+(R(13,2)-4*Z)*b*b
    g=1-11*b/6+(R(67,9)-4*Z)*b*b
    p=2*b/3-23*b*b/9
    G=k*(b*L+b*b*L2/2+2*F*q+N*g)
    D=k*f*p
    # Bare lower-multiplicity interference. Its beta terms cancel before
    # angular integration. No I4' soft or collinear weights are present.
    W=-S+b*(3*F-L)+b*b*(F*hq+N*hg)
    # Moments of the one-loop 1->2 splitting amplitudes in CDR.
    Q=F*N*(-1+3*b)/2+b*b*(F*F*(8*Z-5)+F*N*(7*Z-20))/2
    T=N*N*(-R(1,2)+11*b/6+(135*Z-268)*b*b/18)
    P=f*(2*b*(N-2*F)/3+b*b*(10*F-5*N+8*f/9))
    I=(1-4*Z*b*b)*((2*Q+T+P)/2-N*(2*b*L+2*b*b*L2)/4)
    # Match the finite tree difference by the independent NLO angle.
    # These are the finite parts of the three-body virtual plus G,D.
    jf=hq+H*H+13-9*Z
    ja=hg+(A*A+B*B-H*H)/2+R(67,9)-9*Z/2
    jn=-R(23,9)
    add=(2*F+2*N)*(F*jf+N*ja)+4*F*f*jn
    total=s.Poly(W*(G+D)+I+b*b*add,b)
    return [[s.Poly(total.nth(i),F,N,f).coeff_monomial(c) for c in colors]for i in range(3)]

@lru_cache(None)
def project():
    t0,t1,t2=s.symbols('t0 t1 t2')
    T=[t0,t1,t2]
    matrix=kernel()
    out=[sum(T[j]*matrix[i-j][c]for j in range(i+1))for c in range(6)for i in range(3)]
    return s.lambdify((H,A,B,Z,t0,t1,t2,hq,hg),out,'mpmath',cse=True)

def external(z):
    out=np.full((7,3),mp.zero,dtype=object)
    ff,fa,fn=nlo.components(z)
    x=nlo.identical(z)
    out[:4,2]=[2*ff-4*x,2*(ff+fa+3*x),2*(fa-x),4*fn]
    return out

def direct(z,step=13):
    """Direct three-body projection and subtraction of the four-body Casimir term.

    The DE grid controls the three-body integration only. NLO is external.
    """
    with mp.workdps(44):
        z=mp.mpf(str(z))
        if not 0<z<1:raise ValueError(z)
        f=project()
        net=[mp.zero]*18
        Z=mp.zeta(2)
        for i in range(-4*step,4*step+1):
            a0=mp.mpf(i)/step
            r=mp.exp(-mp.pi*mp.sinh(a0))
            t=1/(1+r);u=r/(1+r)
            dt=mp.pi*mp.cosh(a0)*t*u/step
            den=u+(1-z)*t
            y=u/den
            a=(1-z)*t/den
            h=z*t*y
            measure=dt*t*t*y*y/(2*den)
            for x,w,n in ((a,h,1),(h,a,2)):
                t0=x/u+u/x+2*w/(x*u)
                linear=x/u+u/x+2
                m=mp.log(x*u*w)
                t1=linear+m*t0
                t2=linear*m+t0*(m*m-Z)/2
                hf,ha=ibp_vv.antenna_h0(x,u,w)
                q=f(mp.log(w),mp.log(x),mp.log(u),Z,t0,t1,t2,hf/t0,ha/t0)
                for k,v in enumerate(q):net[k]+=n*measure*v
        return np.asarray([*net,mp.zero,mp.zero,mp.zero],dtype=object).reshape(7,3)-external(z)

def run():
    angle=('0.01','0.05','0.10','0.25','0.50','0.75','0.90','0.95','0.99')
    with mp.workdps(42):
        table={}
        for z in angle:
            m=22 if float(z)>=.95 else 16
            lo=direct(z,m)
            hi=direct(z,m+6)
            delta=max(abs(x-y)/(1+abs(y))for x,y in zip(lo.flat,hi.flat))
            table[z]=dict(steps=[m,m+6],change=mp.nstr(delta,9),
                          value=[[mp.nstr(x,28)for x in row]for row in hi])
            print(z,mp.nstr(delta,9),flush=True)
    data=dict(scope='Bare RV only. No W, RR, VV, B4 tables or I4 insertion. CDR b=-epsilon. Numerical DE checks use the same soft and collinear factorization, independent integrated NLO and a different 3-body operator.',
              powers=[-4,-3,-2],colors=['FFF','FFA','FAA','FFf','FAf','Fff','S'],
              hard_unintegrated=[[str(s.factor(x))for x in row]for row in kernel()],points=table)
    path=Path(__file__).resolve().parents[1]/'results/v20hardpole_rv.json'
    path.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':run()
