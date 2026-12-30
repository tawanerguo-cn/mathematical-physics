"""External Euler transform vs the quadratic-root moment, over exact rationals."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_cubic import Q,frame,compact,results
from flint import fmpq_poly as P,fmpq_series as Series,ctx
from math import factorial,prod
import json
ctx.cap=max(ctx.cap,28)
def rf(x,n):
    if n<0:return 1/rf(x+n,-n)
    return prod((x+j for j in range(n)),start=Q(1))
def binomial(x,n):return (-1)**n*rf(-x,n)/factorial(n)
def S(z,N):return Series(z,prec=N)
def at(f,y):return sum((v*y**j for j,v in enumerate(f.coeffs())if v),S([],y.prec))
def powq(x,b):
    assert x[0]
    r=x/x[0]-1
    return sum((binomial(b,j)*r**j for j in range(x.prec)),S([],x.prec))
def test(h,p,factors,b,n0,N):
    J=3+4*b;d=N+8;x=S([0,1],d)
    a=at(p,x)/at(h,x)
    g=prod(powq(at(f,x),v)for f,v in factors)
    U={};A={};Z={}
    for k in range(n0,N+1):
        j=k-3
        U[k]=Q((-1)**abs(j))*rf(3+3*b,j)/rf(1+b,j)*(g*(a**j if j>=0 else 1/a**(-j)))[k-n0]
        A[k]=rf(3+3*b,j)/rf(3+3*b+J,j)*sum(U[i]*binomial(-J,k-i)for i in U)
        Z[k]=sum(A[i]*rf(i+2*b,k-i)/factorial(k-i)for i in A)
    # Construct the moving endpoint, without a series reversion routine.
    v=x
    r=v
    for _ in range(N+5):r=v*(at(p,r)/at(h,r)-r)
    R=S([r[i+1]for i in range(d-1)],d-1)
    rr=S([r[i+1]*(i+1)for i in range(d-1)],d-1)
    gc=prod(powq(at(f,r),t)for f,t in factors)
    Q0=gc*powq(1-r*at(h,r)/at(p,r),b)
    W=v**n0*Q0*rr/R*(R**(n0-3)if n0>=3 else 1/R**(3-n0))
    for k in range(n0,N+1):
        y=Q(0)
        for j in range(n0,k+1):
            m=rf(3+3*b,j-3)**2/(rf(1+b,j-3)*rf(6+7*b,j-3))
            y+=binomial(b,k-j)*m*W[j]
        assert y*(-1)**(k+1)==Z[k],(n0,b,k,y,Z[k])
    return len(Z)
def run():
    E=(7,15,24)
    Y={7:Q(1),15:Q(2),24:Q(3)}
    y=Q(5,13)
    fr=frame(E);h=P();p=P();x=P([0,1])
    grid=[Q(i,4)for i in (1,2,3)]
    for z in grid:
        D,T,G=compact(fr,z,y,Y)
        l=prod(((x-t)/(z-t)for t in grid if t!=z),start=P([1]))
        h+=l*D*T;p+=l*G/(1-z)
    assert h.degree()==1 and p.degree()==2
    checks=0
    for b in (Q(1,7),Q(2,9),Q(-1,11)):
        f=((P([y,1-y]),-2*b),(1-x,b),(h,-1-2*b),(p,b))
        for n0 in range(1,5):checks+=test(h,p,f,b,n0,11)
    o=dict(E=E,h=str(h),p=str(p),normal_orders=[1,2,3,4],b=['1/7','2/9','-1/11'],checks=checks)
    print(o)
    (results/'v20rpair_cut_test.json').write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
