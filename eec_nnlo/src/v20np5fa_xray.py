"""Rationalized triple-radius primitive at fixed energy fractions."""
from math import comb
from mpmath import mp
import sympy as sp
from v20np5fa_shape import records
from v20np5fa_logshape import closed
from v20np5fa_kernels import save

def basis(b,j,a=None):
    # Integral of (u-b)^(-j) times 1 or log(1-a*u) on [0,1].
    if a is not None and not a:return mp.zero
    if not b and j==1:
        return -mp.polylog(2,a)if a is not None else mp.zero
    def L(k):
        if not b:return mp.zero if k==1 else mp.one/(1-k)
        return mp.log(1-1/b)if k==1 else ((1-b)**(1-k)-(-b)**(1-k))/(1-k)
    if a is None:return L(j)
    h=1-a*b
    D=mp.log1p(-a)
    if j==1:
        if abs(h)<mp.sqrt(mp.eps):return D*D/2
        q=mp.log(h)*L(1)-mp.polylog(2,a*(1-b)/h)+mp.polylog(2,-a*b/h)
        return q.real if not mp.im(b)else q
    if abs(h)<mp.sqrt(mp.eps):
        v=-L(j)/a
    else:
        v=-D/a
        for i in range(1,j):v=(L(i)+a*v)/h
    # At the left endpoint use a common cutoff for all summands. The
    # lower integration-by-parts boundary also has a finite coefficient.
    end=-a**(j-1)/(j-1)**2 if not b else 0
    return end-(D*(1-b)**(1-j)+a*v)/(j-1)

def monomial(k,a=None):
    if a is None:return mp.one/(k+1)
    if not a:return mp.zero
    d=mp.log1p(-a)
    v=-d/a
    for i in range(1,k+2):v=(v-mp.one/i)/a
    return (d+a*v)/(k+1)

def numeric(x):
    return mp.mpf(str(sp.N(x,mp.dps+8)))

def roots(p):
    out=[]
    for q,j in sp.factor_list(p)[1]:
        assert q.degree()<=2
        v=sp.roots(q)
        assert sum(v.values())==q.degree()
        out.extend((r,j*k)for r,k in v.items())
    return out
def partial(P,Q,start,width):
    t=P.gens[0]
    poly,p=sp.div(P,Q)
    for (k,),v in poly.terms():
        if v:
            for i in range(k+1):
                yield numeric(v)*comb(k,i)*numeric(start)**(k-i)*width**(i+1),None,i
    if p.is_zero:return
    y=[numeric(v)for v in p.all_coeffs()[::-1]]
    z=[numeric(v)for v in Q.all_coeffs()[::-1]]
    for r,k in roots(Q):
        b=mp.mpc(numeric(sp.re(r)),numeric(sp.im(r)))
        beta=(b-numeric(start))/width
        def Taylor(v,j):
            return mp.fsum(v[i]*comb(i,j)*b**(i-j)for i in range(j,len(v)))
        s=[Taylor(z,k+i)for i in range(k)]
        d=[]
        for i in range(k):
            d.append((Taylor(y,i)-mp.fsum(d[u]*s[i-u]for u in range(i)))/s[0])
            yield d[i]*width**(1-k+i),beta,k-i
def integrate(t,f,start,width,L=None):
    if L is None:logs=[(None,1)]
    else:
        assert sp.simplify(L.subs(t,start))==1
        logs=[]
        for sign,h in zip((1,-1),sp.fraction(sp.cancel(L))):
            for a,k in roots(sp.Poly(h,t)):
                assert sp.im(a)==0
                v=width/numeric(a-start)
                assert v<1
                logs.append((v,sign*k))
    p,q=(sp.Poly(s,t)for s in sp.fraction(sp.cancel(f)))
    value=mp.zero
    for c,b,j in partial(p,q,start,width):
        value+=c*mp.fsum(k*(monomial(j,a)if b is None else basis(b,j,a))for a,k in logs)
    assert abs(mp.im(value))<mp.sqrt(mp.eps)
    return mp.re(value)

def primitive(pair,r,s,G):
    # M=A+B*x+C*sqrt(x)*cos(phi), N=U+V*M+W*M^2.
    y,k,t=sp.symbols('y k t')
    def poly(f):
        return sum(sp.Rational(int(v.p),int(v.q))*r**int(i)*s**int(j)*y**int(l)*(1+k)**int(m)
             for (i,j,l,m),v in f.terms()).expand()
    M,N,D=map(poly,pair[2:])
    A=M.coeff(y,0);B=M.coeff(y,2);C=M.coeff(y,1).coeff(k,1)
    assert M==A+B*y**2+C*y*k and min(A,B,C)>0
    assert C*C<4*A*B
    W=sp.cancel(N.coeff(k,2)/(C*C*y*y))
    V=sp.cancel(N.coeff(k,1)/(C*y)-2*W*(A+B*y*y))
    U=sp.cancel(N.coeff(k,0)-(A+B*y*y)*(V+(A+B*y*y)*W))
    x=(2*A*(t-B)+C*C)/(B*B-t*t)
    h=A+t*x
    start=B-C*C/(2*A)
    width=numeric(sp.sqrt((A+B)**2-C*C)-A-start)
    def rep(f):
        P=sp.Poly(sp.cancel(f*y**2),y)
        assert all(not i%2 or v==0 for (i,),v in P.terms())
        return sum(v*x**(i//2-1)for (i,),v in P.terms())
    U,V,W=map(rep,(U,V,W))
    m=A+B*x
    F=U*m/h**3+V/h
    S=sp.cancel(1-C*x/(m+h))
    jac=sp.cancel(sp.diff(x,t)/x/D)
    a=integrate(t,jac*(F+W),start,width,L=1+x)
    b=integrate(t,jac*(F+W)*x/(1+x)**2,start,width)
    d=integrate(t,jac*F,start,width,L=S)
    e=integrate(t,jac*U*(S-1)/(S*h*h),start,width)
    return a-mp.zeta(2)*b-2*numeric(G)*(d+e)
def run():
    rows=[]
    with mp.workdps(62):
        r,s=sp.Rational(5,11),sp.Rational(2,7)
        pts,w=mp.gauss_quadrature(72,'legendre')
        for f,i in [('q',0),('q',5),('g',1),('g',4)]:
            p=records(f)[i]
            perm=p[0]
            vals=[1,r,r*s]
            x,y,z=[vals[i]/sum(vals)for i in perm]
            G=(x if z>y else 0)+(z if x>y else 0)
            a=primitive(p,r,s,G)
            b=mp.fsum(w[j]*closed(p,numeric(r),numeric(s),(q+1)/2,numeric(G))[0]*2/(1+q)
                      for j,q in enumerate(pts))
            print(f,i,mp.nstr(a,20),mp.nstr(b,20),mp.nstr(a-b,6),flush=True)
            assert abs(a-b)<mp.mpf('1e-20')
            rows.append(dict(fl=f,index=i,G=str(G),analytic=mp.nstr(a,40),Gauss72=mp.nstr(b,40),error=float(a-b)))
    save('xray',dict(r=str(r),s=str(s),checks=rows))
if __name__=='__main__':run()
