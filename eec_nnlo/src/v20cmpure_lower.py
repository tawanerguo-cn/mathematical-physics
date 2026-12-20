"""The exact finite expression for H5_3g in terms of the lower-particle C moments."""
import sympy as s
from functools import lru_cache
from v20cmpure_exact import values
from v20cmpure import save
nu=s.symbols("nu")
def trunc(f):
    g=s.Poly(s.expand(f),nu)
    return sum(g.nth(i)*nu**i for i in range(5))
def inv(j,d=1):
    return sum((-s.Rational(j,d)*nu)**i for i in range(5))/d
def gamma(j):
    a=j*nu
    l=s.zeta(2)*a**2/2
    return 1+l-s.zeta(3)*a**3/3+s.zeta(4)*a**4/4+l**2/2
def beta(i,j):
    b=gamma(i+j)-1
    return trunc(gamma(i)*gamma(j)*(1-b+b*b))
def q(i,j):
    return trunc(beta(i,j)*(s.Rational(2,j)+nu*inv(i+j)*(-2+(1+j*nu)*inv(i+j,2))))
@lru_cache(None)
def coeffs():
    d0,d1=values()
    T=2-3*nu+s.Rational(27,8)*nu**2+(2*s.zeta(3)-s.Rational(37,16))*nu**3+(s.Rational(43,16)-9*s.zeta(3))*nu**4
    Y=beta(1,1);g=gamma(1);h=gamma(2)
    Q=q(0,1);M=q(1,1);F=q(0,2);J=q(1,2);P=q(-1,1)
    D=trunc(-Y*Q*M+2*Y**2-(M-2*Y)**2+nu**3*(d0+d1*nu)/2)
    S=trunc(2*(Y*g*Q-g*J-h*P/2))
    I=trunc(2*g*(Y*g-h))
    K=T-trunc(P*F)-S+I
    W={'G0':-2*(F-h),'G1':2*(Q-1-g*g),'L0':(F-h)**2-2*K,
       'L1':4*g**2*(J-h),'L2':D+2*g**4}
    return {k:tuple(trunc(v).coeff(nu,i)for i in range(5))for k,v in W.items()}
def exact():
    L,La,Lh=s.symbols('L La Lh')
    G,H=s.symbols('G0 G1')
    E={}
    for j in range(3):
        E['L'+str(j)]=(L,La+(j-1)*Lh,*s.symbols(f'L{j}_2 L{j}_3 L{j}_4'))
    for j in range(2):
        E['G'+str(j)]=(2*L,2*(La+j*Lh)-3*L,*s.symbols(f'G{j}_0 G{j}_1 G{j}_2'))
    w=coeffs()
    C=[s.expand(sum(w[k][i]*E[k][n-i]for k in E for i in range(n+1))) for n in range(5)]
    # On the two-gluon cut the same projection removes every singular face
    # with just the single-emission term. The remaining constant is k-independent.
    def G0(j):
        p=2*(q(j,1)-1)
        return sum(p.coeff(nu,i)*E['L'+str(j+1)][2-i]for i in range(3))
    C=[s.expand(t.subs(E['G1'][2],E['G0'][2]+G0(1)-G0(0)))for t in C]
    assert not any(C[:-1]),C
    assert all(not v[0]for v in w.values())
    return s.collect(C[-1],sorted(C[-1].free_symbols,key=str))
def finite(source='v20cmmix_four_18_32'):
    from v20pure import read
    L=read('v20cmmix')['L'];G=read(source)['GF']
    data=dict(zip(coeffs(),[*G,*L]))
    return float(sum((s.Float(v[4-i],22)*t for k,v in data.items() for i,t in enumerate(coeffs()[k])),s.S.Zero).evalf(18))
if __name__=='__main__':
    e=exact()
    print(coeffs(),e)
    d=dict(coeff={k:list(map(str,v))for k,v in coeffs().items()},finite=str(e),poles=['0']*4,
        values={j:finite(f'v20cmmix_four_{j}_32')for j in (10,14,18)})
    print(d['values'])
    save('lower',d)

