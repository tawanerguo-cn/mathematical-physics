"""Exact same-gap double soft moment for the chain analytic regulator."""
import sympy as s
from functools import lru_cache
from itertools import product
from math import prod
from v20np5fa_kernels import save
from v20kq import periods
from moments_euler import letters
v,n=s.symbols('v n')
def mul(*a):return s.prod(a)
def cut(a,d=6):return s.series(a,v,0,d).removeO().expand()
def ratio(v):return ((1-v)/(1+v))**3
c=[cut(ratio(v)).coeff(v,j)for j in range(6)]
@lru_cache(None)
def gn(m):
    u=s.S.One
    for i in range(1,m+1):u=cut(u*ratio(v/i))
    return u
@lru_cache(None)
def G():return periods(4)
def comps(l):
    if not l:yield ();return
    for i in range(1,l+1):
        for tail in comps(l-i):yield (i,)+tail
@lru_cache(None)
def alt(k,l):
    # Sum from n=1 of (-1)^n/n^k [v^l] product_{m<n} ((m-v)/(m+v))^3.
    assert 1<=k and k+l<=4
    return s.expand(sum((-1)**(1+len(t))*prod(c[i]for i in t)*G()(letters(((k,-1),)+tuple((m,1)for m in t)))for t in comps(l)))
@lru_cache(None)
def partial(x):
    ans=[]
    for t in s.Add.make_args(s.apart(x,n)):
        a,d=t.as_numer_denom()
        assert n not in a.free_symbols and n in d.free_symbols,(x,t)
        p=s.Poly(d,n);k=p.degree()
        j=s.Integer(p.nth(k-1)/(k*p.LC()))
        assert s.expand(d-p.LC()*(n+j)**k)==0
        ans.append((int(j),int(k),a/p.LC()))
    return ans
def sumrat(m,x,l):
    return sum(a*S(m,j,k,l)for j,k,a in partial(x))
@lru_cache(None)
def S(m,j,k,l):
    assert m>=1 and m+j>=1
    if not j:return alt(k,l)-sum((-1)**i*gn(i-1).coeff(v,l)/s.Integer(i)**k for i in range(1,m))
    d=1 if j>0 else -1
    g=-S(m+d,j-d,k,l)
    for a in range(1,l+1):
        g-=(-d)**a*c[a]*sumrat(m+d,(n+j-d)**(-k)*(n-max(d,0))**(-a),l-a)
    return g
def principal():
    # n*(g_n-g_{n-1}) and the adjacent-pair identity for r_1.
    D=sum(c[j]*v**(j+l)*alt(j,l)for j in range(1,5)for l in range(5-j))
    a=3*v*(1+D)+sum(c[j]*v**(j+l)*alt(j-1,l)for j in range(2,6)for l in range(6-j))
    b=v+4*v**3*sum((-1)**j*s.binomial(2+j,2)*v**(j+l)*alt(2+j,l)for j in range(3)for l in range(3-j))
    return a+3*b
def U(A,B,C,D):
    return -4*A**2+(A**2+2*A*C+2*B**2-4*A*B)*D
def exceptional(i):
    D=lambda j:i*(i+1)-(j+v)*(j+v+1)
    a=-v**2/D(0)
    b=-a*(1+v)**2/D(1)
    c=-b*(2+v)**2/D(2)
    d=-D(-1)/(1-v)**2
    return (-1)**i*(2*i+1)*cut(gn(i)*cut(s.cancel(U(a,b,c,d))))
def tail():
    P=n*(n+1)
    a=-1/P;b=-a/(P-2);c=-4*b/(P-6)
    i=1/P;j=i+2+3/(P-2);k=j+1+5/(P-6)
    L=(2*n+1)*U(a*(1+i*v),b*(1+j*v),c*(1+k*v),-P*(1+(2+i)*v))
    z=L.subs(v,0);w=s.diff(L,v).subs(v,0)-6*z/n
    return v**4*sumrat(3,z,0)+v**5*(sumrat(3,w,0)+sumrat(3,z,1))
def exact():
    a=principal()
    b=sum(exceptional(i)for i in range(3))
    c=tail()
    d=s.expand((a+b+c)/(2*v))
    g=1+sum((-2*v)**i*s.zeta(i)*2/i for i in range(2,5))+8*s.zeta(2)**2*v**4
    y=s.expand(g*d)
    return dict(values=[str(s.expand(y.coeff(v,k)))for k in range(5)],
                angular=[str(d.coeff(v,k))for k in range(5)],groups=[str(s.expand(u))for u in (a,b,c)])
if __name__=='__main__':
    result=exact()
    print(result,flush=True)
    save('soft',result)
