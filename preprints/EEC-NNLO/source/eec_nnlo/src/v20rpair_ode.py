"""Fixed-order differential system for a quadratic moving-pole coefficient series.

Use R as the rational field in the generating variable u. beta is a fixed
specialisation of the dimensional regulator. No fitted recurrence is used.
"""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
from v20rvjet_rat import R,P,Q,b as u
from v20rpair_cubic import frame,compact,results
from flint import fmpq_series as Series
from math import prod
import json
def system(h,p,factors):
    # F(z,u)=z h(z)+u p(z)=A z^2+B z+C.  Compute J=(h/F_z)prod f(z)^r.
    A=u*p[2]+h[1];B=u*p[1]+h[0];C=u*p[0]
    d=B/A;e=C/A
    def add(v,w):return tuple(x+y for x,y in zip(v,w))
    def scale(v,r):return tuple(x*r for x in v)
    def prod2(v,w):
        a,b=v;c,f=w
        return a*c-b*f*e,a*f+b*c-b*f*d
    def inv(v):
        a,b=v
        return scale((a-b*d,-b),1/(a*a-a*b*d+b*b*e))
    def at(f):
        a,b=R(),R()
        for x in reversed(f.coeffs()):
            a,b=R(x)-b*e,a-b*d
        return a,b
    Fz=(B,2*A)
    zp=scale(prod2(at(p),inv(Fz)),-1)
    logd=scale(prod2(add(at(p.derivative()),scale(zp,2*A)),inv(Fz)),-1)
    for f,r in list(factors)+[(h,1)]:
        logd=add(logd,scale(prod2(zp,prod2(at(f.derivative()),inv(at(f)))),r))
    r,s=zp;a,b=logd
    M=((a,b),(r-e*b,s+a-d*b))
    D=P([1])
    for row in M:
        for x in row:D*=x.v//D.gcd(x.v)
    N=tuple(tuple(x.u*(D//x.v)for x in row)for row in M)
    return D,N
def solve(D,N,n):
    if not D[0]:
        assert D[1]
        V=[(Q(1),Q(0))]
        assert N[0][0][0]==N[1][0][0]==0
        for k in range(1,n+1):
            def rhs(i):
                a=sum((N[i][j][m]*V[k-m][j]for j in range(2)for m in range(1,k+1)),Q(0))
                a-=sum((D[m+1]*(k-m)*V[k-m][i]for m in range(1,k)),Q(0))
                return a
            a=k*D[1]-N[0][0][0];d=k*D[1]-N[1][1][0]
            b=-N[0][1][0];c=-N[1][0][0]
            z=a*d-b*c
            g,h=rhs(0),rhs(1)
            assert z
            V.append(((d*g-b*h)/z,(a*h-c*g)/z))
        return [a for a,b in V]
    V=[(Q(1),Q(0))]
    for k in range(n):
        def next_r(i):
            a=sum((N[i][j][m]*V[k-m][j]for j in range(2)for m in range(k+1)),Q(0))
            a-=sum((D[m]*(k+1-m)*V[k+1-m][i]for m in range(1,k+1)),Q(0))
            return a/((k+1)*D[0])
        V.append((next_r(0),next_r(1)))
    return [a for a,b in V]
def direct(k,h,p,factors):
    # [x^k](-p/h)^k prod [f(x)/f(0)]^r from a logarithmic derivative.
    r=R()
    for f,y in list(factors)+[(h,-k),(p,k)]:
        r+=R(f.derivative(),f)*y
    a=Series(r.u.coeffs(),prec=k+2)/Series(r.v.coeffs(),prec=k+2)
    L=[Q(1)]
    for j in range(k):L.append(sum((a[i]*L[j-i]for i in range(j+1)),Q(0))/(j+1))
    return L[k]*(-p[0]/h[0])**k
def example():
    # E=(7,15,24), d_I=1, scalar insertion, without normalisation.
    E=(7,15,24)
    Y={7:Q(1),15:Q(2),24:Q(3)}
    y=Q(5,13);fr=frame(E)
    assert fr==(False,4,2,3)
    x=P([0,1]);h=P();p=P()
    grid=[Q(i,4)for i in (1,2,3)]
    for z in grid:
        D,T,H=compact(fr,z,y,Y)
        M=prod(((x-t)/(z-t)for t in grid if t!=z),start=P([1]))
        h+=D*T*M;p+=H/(1-z)*M
    assert h.degree()==1 and p.degree()==2
    beta=Q(1,7)
    factors=((P([y,1-y]),-2*beta),(1-x,beta),(h,-1-2*beta),(p,beta))
    D,N=system(h,p,factors)
    V=solve(D,N,12)
    assert all(v==direct(k,h,p,factors)for k,v in enumerate(V))
    o=dict(E=E,Y=Y,y=y,beta=beta,h=h,p=p,D=D,N=N,coefficients=V,checks=len(V))
    print('quadratic ODE',D.degree(),len(V))
    (results/'v20rpair_ode.json').write_text(json.dumps(o,indent=2,default=str)+'\n',encoding='utf8')
if __name__=='__main__':example()
