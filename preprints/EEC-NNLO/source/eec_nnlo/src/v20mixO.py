"""Integrated ordered correlated FFA soft pair in the symmetric mixed regulator."""
from v20mixD import coeff,gammaexp,v,s,Z2,Z3,Z4,ROOT,json
from mpmath import mp
J,M=s.symbols('J M')
Q=s.Rational
def G(x):
    return gammaexp({k:(-x)**k*s.zeta(k)/k for k in (2,3,4)},4)
def solveO():
    f=Q(1,2)
    def L(x):
        return 1/x-Z2*v**2+(Q(1,2)+3*x/2)*Z3*v**3+(
            -4*M/3+2*x*(2*M/3-Z4/4)-x**2*7*Z4/4)*v**4
    A=4*G(f)*G(3*f)/3
    B=gammaexp({k:((-2)**k+(((-1)**k)-1)*(1+f**k-(3*f)**k))*s.zeta(k)/k for k in (2,3,4)},4)/6
    a=A*(2*G(f)-L(f))+B*(G(2)/2-4*L(s.Integer(2)))+v**4*(J/2+7*Z4/8)
    out=coeff(2*G(2)*a)
    assert all(not q.has(M)for q in out)
    return out
def integral(dps=30):
    with mp.workdps(dps):
        c=mp.exp(-mp.euler)
        return mp.quad(lambda s:mp.exp(-c*s)*mp.polylog(3,-s)/s,[0,1,mp.inf])
def euler(K=112,dps=40):
    """J by accelerated incomplete gamma moments; exact-series truncation bound.

    bound does not include working precision or incomplete-gamma evaluation.
    """
    with mp.workdps(dps+int(K*.35)+8):
        c=mp.exp(-mp.euler)
        def base(l):return c**(-l)*mp.gammainc(l,c,mp.inf)
        v=[(c**(-n)*mp.gammainc(n,0,c)+base(-n))/n**3 for n in range(1,K+1)]
        bound=v[0]*mp.power(2,-K)
        val=-(mp.diff(base,0,3)+mp.pi**2*mp.diff(base,0))/6
        for k in range(K):
            val-=v[0]*mp.power(2,-k-1)
            v=[a-b for a,b in zip(v,v[1:])]
        return val,bound
if __name__=='__main__':
    val=solveO();num,bound=euler(144)
    with mp.workdps(60):
        err=abs(num-integral(55))
    assert err<bound
    data=dict(O=list(map(str,val)),J=str(mp.nstr(num,40)),powers=list(range(-4,1)),
              euler_terms=144,series_tail_bound=float(bound),quadrature_difference=float(err))
    print(data)
    (ROOT/'results/v20mixO.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
