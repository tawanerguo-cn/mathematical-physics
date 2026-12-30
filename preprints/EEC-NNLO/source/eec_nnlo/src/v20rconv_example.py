"""Actual UV family 0, expanded term 0. All cones combined at b^0."""
from flint import arb,arb_series,ctx,fmpq as Q
from mpmath import mp
from v20rconv_w import mfamily,term
from v20kernel import results
from math import comb
import json

def verify_input():
    f,_=mfamily('UV',0)
    c,j,i,l,w,U,P,F=term(f,0)
    assert (c,j,i,l,w)==(0,0,1,2,-2)
    assert tuple(U)==(1,3,2,2)and tuple(P)==(1,3,-1,5)
    h,x,v,u,_=f.P[3].context().gens()
    A=1+h*u;R=1+h
    assert f.P[:3]==[R,1+x,1]
    assert f.P[3]==A*(A+x*R*u)+x*R*v
    assert [f.s[k][g]for k,g in F]==[R,h*(A+x*R*u),x*R]

def example(r,v,L,M,D):
    # v = 1/r, L = log r, M = log(1+r), D = Li_2(-r)
    return ((r**3+9*r**2+21*r+19+6*v)*L/12
          -(r**3+33*r**2+125*r+187+126*v+32*v**2)*M/12
          -(2*r**2+9*r+15+11*v+3*v**2)*L*M/6
          +(r**3+5*r**2+10*r+10+5*v+v**2)*M*M
          +(6*r**3+28*r**2+51*r+45+19*v+3*v**2)*D/3
          +(39*r**3+161*r**2+249*r+171+44*v)/12)*v**3
def series(N):
    old=ctx.cap;ctx.cap=N+1
    try:
        w=arb_series([0,1])
        t=(1+w)/(1-w);v=(1-w)/(1+w)
        L=2*((1+w).log()-(1-w).log())
        M=(1+w*w).log()-2*(1-w).log()+arb(2).log()
        D=(-4*M/(1-w*w)).integral()-arb.pi()**2/12
        Y=example(t*t,v*v,L,M,D)
        assert Y.prec>=N+1
        return Y
    finally:ctx.cap=old

def series_bound(R):
    A=(1+R)**2/(1-R)**2
    L=-4*(1-R).log()
    M=arb(2).log()-(1-R*R).log()-2*(1-R).log()
    D=arb.pi()**2/12+4*R*M/(1-R*R)
    return ((A**3+9*A*A+27*A+19)*L/12
        +(A**3+65*A*A+251*A+187)*M/12
        +(5*A*A+20*A+15)*L*M/6
        +(A**3+6*A*A+15*A+10)*M*M
        +(6*A**3+31*A*A+70*A+45)*D/3
        +(39*A**3+161*A*A+293*A+171)/12)*A**3
def plan(z,digits=30):
    r=arb(z)/(1-arb(z));w=(r.sqrt()-1)/(r.sqrt()+1)
    M=abs(w)
    if z==Q(1,2):return 0,arb(0),arb(0)
    R=(1+M)/2
    B=series_bound(R)/(1-M/R)
    N=max(1,int(float((B*10**digits).log()/(R/M).log()))+1)
    err=B*(M/R)**(N+1)
    assert err<arb(10)**(-digits)
    return N,w,err
def value(S,N,w,err):
    y=arb(0)
    for i in range(N,-1,-1):y=y*w+S[i]
    return y+arb(0,err)

def germ(r,N):
    r=arb(r)
    assert 0<r and r<1
    L=r.log()
    total=arb(0)
    c=[Q(-1,144)]
    for n in range(1,N+1):
        c.append(Q(2*(-1)**n*(n+1),n*(n+2)*(n+3)*(n+4)))
    for n in range(N+1):
        p=sum(c[j]*((-1)**(n-j)*comb(n-j+2,2))for j in range(n+1))
        t=L-sum(arb(1)/(n+j)for j in (2,3,4))
        total+=r**n*2/((n+2)*(n+3)*(n+4))*(arb(p)+t*((-1)**n*comb(n+2,2))/12)
    err=(arb(25)/144+(abs(L)+arb(3)/(N+3))/12)*r**(N+1)/((N+4)*(1-r))
    return 2/r*(1+r)**3*(total+arb(0,err))

def quadrature(z):
    r=mp.mpf(str(z))/(1-mp.mpf(str(z)))
    def f(t):
        x=r*t
        def J(n):
            if x<mp.mpf('0.125'):return mp.hyp2f1(1,n+1,n+2,-x)/(n+1)
            h=mp.log1p(x)/x
            for l in range(1,n+1):h=(mp.one/l-h)/x
            return h
        K=(mp.mpf(13)/12-mp.log(x))/12
        K+=mp.fsum((-1)**(p-1)*comb(2,p-1)*((mp.log1p(x)-x*J(p+1))/(p+1)-J(p))for p in range(1,4))
        return -2/r*(1+r)**3*t*(1-t)**2*K/(1+x)**3
    return mp.quad(f,[0,mp.mpf('0.25'),1])
def run():
    ctx.prec=256
    verify_input()
    points=[Q(1,1000),Q(1,20),Q(1,4),Q(1,2),Q(3,4),Q(19,20),Q(999,1000)]
    todo=[plan(z,31)for z in points]
    S=series(max(t[0]for t in todo))
    data=[]
    for z,(N,w,e)in zip(points,todo):
        Y=value(S,N,w,e)
        assert Y.rad()<arb('1e-30'),Y
        row=dict(z=str(z),N=N,w=str(w),bound=str(e),value=str(Y))
        if z<Q(1,2):
            g=germ(z/(1-z),95)
            row['germ']=str(g)
            assert Y.overlaps(g)
        if z in (Q(1,4),Q(3,4)):
            with mp.workdps(52):
                q=quadrature(z)
                row['quadrature']=str(q)
                assert Y.contains(arb(str(q))),row
        data.append(row)
        print(str(z),N,Y.str(22),flush=True)
    out=dict(scope='UV family 0, source partition 0, all its cones combined, [b^0] E. Not a full color coefficient.',
             arb_precision=256,values=data)
    (results/'v20rconv_example.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

