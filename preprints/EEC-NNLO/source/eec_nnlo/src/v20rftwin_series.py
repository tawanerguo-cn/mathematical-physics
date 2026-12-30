"""Formal angular generating function and a non-uniform branch locus."""
from flint import fmpq as Q, fmpq_series as Rat, ctx
import json
from v20rftwin_native import shift,results

def series(j,J,b0,p,d,q,X,Y,n):
    """Generate coefficients through z^n by solving the angular quadratic."""
    assert 0<=j<=3
    ctx.cap=max(ctx.cap,n+1)
    z=Rat([0,1],prec=n+1);one=Rat([1],prec=n+1)
    P=d/(1-q);R=p/(1-q);S=p*d/(1-q)
    def power(a,t):
        out=one
        h=one
        for k in range(n):
            h=h*t*(a-k)/(k+1)
            out=out+h
        return out
    t=z
    for _ in range(n):t=z*(1+t*P)*(1+t*R)/(1+t*S)
    A=S-z*P*R
    B=1-z*(P+R)
    root=B+2*A*t
    assert not (root*root-(B*B+4*z*A)).coeffs()
    F=t**(3-j)*power(1+3*b0,P*t)*power(1+3*b0,R*t)*power(-4-8*b0,S*t)/root
    for k in J:
        T=(1-Y)/(1-Y*d)if k==13 else (1-X)/(1-X*p)
        F=F/(one+T*S*t)
    return F

def regression(n=8):
    p,d,q=Q(2,5),Q(3,7),Q(1,3)
    X,Y=Q(3,7),Q(4,9)
    nchecks=0
    for b0 in (Q(2,7),Q(-1,11)):
        for J in ((),(13,),(13,14)):
            for j in range(4):
                F=series(j,J,b0,p,d,q,X,Y,n)
                for N in range(n+1):
                    v=sum((a(b0)*p**i*d**k*((1-Y)/(1-Y*d))**u*((1-X)/(1-X*p))**h
                           for i,k,u,h,a in shift(N,j,J)),Q(0))/(1-q)**(N+j-3)
                    assert v==F[N],(N,j,J,v,F[N])
                    nchecks+=1
    A=dict(max_order=n,checks=nchecks,
           variables=dict(p=str(p),d=str(d),q=str(q),X=str(X),Y=str(Y),b=['2/7','-1/11']),
           branch_example='p=d=1/3, q=1-lambda, 0<lambda<8/9. Lower discriminant zero at 9 lambda/8.',
           discrepancies=[])
    (results/'v20rftwin_series.json').write_text(json.dumps(A,indent=1)+'\n',encoding='utf-8')
    print('formal angular coefficients',nchecks)
if __name__=='__main__':regression()
