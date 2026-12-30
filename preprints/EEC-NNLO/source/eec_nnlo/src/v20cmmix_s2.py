"""Azimuthal reduction of the finite collinear mass correction."""
import sympy as sp
from v20cmmix import read
a,b,c,x,y,p,r,t=sp.symbols('a b c x y p r t')
def terms():
    f=sp.sympify(read('v20mixtri_kernel')[0])
    F=f.subs({a:x*p,b:x*(1-p),c:(1-x)*t,y:(1-x)*r})
    P,R=sp.div(-F.expand(),x*(1-x)**4,x)
    assert R==0
    P=P.expand()
    A=sp.factor(P.subs(p,0)/(r-t))
    B=sp.factor(P.subs(p,1)/(1-r-t))
    G,R=sp.div((P-A*(r-t)*(1-p)-B*(1-r-t)*p).expand(),p*(1-p),p)
    assert R==0 and sp.degree(G,p)==2
    h=r+t-2*r*t
    Q=G.coeff(p,0)+G.coeff(p,1)*h+G.coeff(p,2)*(h*h+2*r*t*(1-r)*(1-t))
    return sp.factor(Q),A,B
def integrated():
    Q,A,B=terms()
    assert sp.expand(A.subs(r,1-r)-B)==0 and sp.expand(Q.subs(r,1-r)-Q)==0
    def I(f,u,v):return sp.integrate(sp.cancel(f),(r,u,v))
    a0,a1=A.subs(r,0),A.subs(r,1)
    v=I((Q+(2*r-1)*(A-B))/(r*(1-r)),0,1)
    v+=4*(I((A-a0)/r,t,1)-I((A-a1)/(1-r),0,t))
    R=x+(1-x)*t
    return [sp.factor(w/(2*t**2*R**2)) for w in (v,-4*a0,4*a1)]
def series():
    n,h,y,q=sp.symbols('n h y q')
    X,T=1-y,1-q
    J0,J1,J2=integrated()
    D=sp.Poly(sp.cancel(6*(x+t-t*x)**2*(J0+(x*x+1)*11/(6*t))/(x-1)).subs({x:X,t:T}),y,q)
    F=sp.Poly(1+X**2,y)
    assert sp.cancel((J1+(x*x+1)*2/t)/(1-x)-(1+x*x)/(x+t-t*x))==0
    assert sp.cancel(J2-(x*x+1)/t)==0
    c1=sum(b*((n+1)*h-n)/(6*(n+i+1)*(n+j+1)) for (i,j),b in D.terms())
    c2=sum(b*h*(h+1/(n+1))/((n+i+1)*(n+1)) for (i,),b in F.terms())
    c3=sum(b*(-11*h/3+2*h**2)/(2*n*(n+i)) for (i,),b in F.terms())
    from functools import lru_cache
    @lru_cache(None)
    def S(j,k,d):
        if j==0:
            if k==1:return sp.Symbol('Z'+str(d))
            if d==0:return sp.zeta(k)
            return {(2,1):2*sp.zeta(3),(3,1):5*sp.zeta(4)/4,(2,2):17*sp.zeta(4)/4}[k,d]
        return S(j-1,k,d)+summed(((h-1/n)**d-h**d)/(n+j-1)**k)-(sp.Rational(1,j**k)if d==0 else 0)

    def summed(c):
        if c==0:return sp.Integer(0)
        out=0
        for term in sp.Add.make_args(sp.apart(c,n)):
            a,b=term.as_numer_denom()
            v,fs=sp.factor_list(b,n)
            (g,k),=fs
            assert g.coeff(n)==1
            for (d,),z in sp.Poly(a/v,h).terms():
                out+=z*S(g.subs(n,0),k,d)
        return out
    result=[sp.expand(summed(cc)) for cc in [c1,c2,c3]]
    assert not any(q.free_symbols for q in result)
    return result
if __name__=='__main__':
    v=series();print(v,list(map(float,v)),sum(v))
    from v20cmmix import save
    save('v20cmmix_s2',dict(zt=[str(e)for e in v],sum=str(sum(v))))
