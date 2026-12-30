"""Exact C weight of the identical-flavor NLO interference Bqq; no curve fitting."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from moments import project,COE,moment_g
import sympy as s
from functools import lru_cache
from math import comb

z,L=s.symbols('z L')
Q=s.Rational
Z,T,U=map(s.zeta,[2,3,4])
odd=s.Symbol('t31')
def M(g,n):return moment_g(g,s.Integer(n))
def cc(f,k):
    return s.expand(f.series(z,0,k+1).removeO()).coeff(z,k).coeff(L,0)

@lru_cache(None)
def logcombo(n):
    # Mellin integral of F=log^3(y)+2log(y)(Li2(y)-zeta(2)), y=1-z.
    h=s.log(1-z)
    t=-s.polylog(2,z)-L*h
    def G(k):
        if k==0:return s.S.Zero
        g=3*h**2+2*t-2*L*h
        return (-cc(g,-k)+sum(6*M('g11',j)-4*M('g12',j)for j in range(k+1,1))
                +2*(M('g11',k)-M('g11',0)))/k
    if n==0:return -5*U/2
    return (-cc(h**3+2*h*t,-n)+sum(G(j)for j in range(n+1,1)))/n

def angular():
    # g25=sqrt(z) P, g39=V. L is the formal logarithm at z=0.
    P=0
    for n in range(3):
        c=Q(comb(2*n,n),4**n)
        a=cc(s.log(1-z)/s.sqrt(1-z),n)
        P+=z**n*((a-L*c)/(2*n+1)+2*c/(2*n+1)**2)
    V=33*T
    for n in range(1,4):
        d=s.expand((P/s.sqrt(1-z)).series(z,0,n).removeO()).coeff(z,n-1)
        V-=12*z**n*(d-d.coeff(L,1)/n)/n
    def I(k):
        if not k:return 7*T/2
        val=0
        for j in range(k):
            c=Q(comb(k-1,j),2*j+1)
            b=2*cc(P*(1-z)**(j+s.S.Half),j)
            a=sum((-1)**i*comb(j,i)*(M('g12',i-j)-M('g11',i-j))for i in range(j+1))
            val+=c*(b-a)
        return val
    Ilog=-8*odd-Q(15,4)*U
    end=Q(-7,4)*(-9*T)-sum(c*cc(V,k)for k,c in [(1,-6),(2,Q(33,4)),(3,-4)])
    return end+240*I(3)-393*I(2)+177*I(1)-45*I(0)-6*Ilog

def exact():
    tab={k:v for k,v in COE['Bqq']['exact'].items()if k not in ('g25','g36','g37','g38','g39')}
    base=12*(project(tab,1)-project(tab,2))
    F=Q(3,4)*sum(c*(logcombo(i-3)-logcombo(i-2))for i,c in enumerate([-22,11,-1]))
    const=Q(3,2)*T*sum(Q(c,i-3)for i,c in enumerate([-264,363,-132,11])if i!=3)
    return s.expand(base+F+const+angular())

def t31(n=32,jmax=10):
    # Tail sum via psi(m+1/2); the next Bernoulli term bounds the analytic remainder.
    from mpmath import mp
    with mp.workdps(56):
        h=mp.zero
        v=mp.zero
        for j in range(n):
            k=2*j+1
            v+=h/k**3
            h+=mp.one/k
        a=n+mp.mpf('.5')
        w=-mp.zeta(3,a,1)-mp.digamma(mp.mpf('.5'))*mp.zeta(3,a)-mp.zeta(4,a)/2
        def term(j):return mp.bernoulli(2*j)/(2*j)*mp.zeta(3+2*j,a)
        w-=mp.fsum(term(j)for j in range(1,jmax+1))
        return s.Float(str(v+w/16),50),s.Float(str(abs(term(jmax+1))/16),40)

if __name__=='__main__':
    v=exact()
    print(v)
    t,err=t31()
    print('t31',t,err,'X',v.subs(odd,t).evalf(18))

