"""Continue the actual UV0 source solely from its local germs.
Check the Jacobian, closed solution, and independent reference values separately.
"""
from v20rconv_resum import *
from v20rconv_example import verify_input,example
from v20kernel import results
import json

def verify_closed():
    import sympy as sp
    # Start with the original monomial measure and evaluate v via B(2,3).
    verify_input()
    h,u,x,t,y,L,M,D=sp.symbols('h u x t y L M D',positive=True)
    A=1+h*u;R=1+h;B=A+x*R*u
    raw=-48*x*h**2*R*u**2*B*sp.Rational(1,12)/(A*B)**3/(x*R)**2
    T=raw.subs(u,t/(h*(1-t))).subs(h,y/(1-y))/(y*(1-y)*t*(1-t))
    assert sp.cancel(T+4/x*t*(1-t)**2*y/(y+x*t)**2)==0
    J=[M/x]
    for p in range(1,5):J.append((sp.Rational(1,p)-J[-1])/x)
    F=(L-sp.Rational(13,12))/12
    for p in range(1,4):
        F+=(-1)**(p-1)*comb(2,p-1)*(J[p]-(M-x*J[p+1])/(p+1))
    E=example(x,1/x,L,M,D)
    # With a=x/r the Mellin kernel is B(lambda,3).
    T=x**3*E/(1+x)**3
    for k in (0,1,2):
        T=sp.cancel(x*sp.diff(T,x)+sp.diff(T,L)+x/(1+x)*sp.diff(T,M)-M*sp.diff(T,D)+k*T)
    assert sp.cancel(T-4*x*x*F/(1+x)**3)==0
    # Check that the three homogeneous modes are absent.
    small=x**3*E.subs({M:x-x**2/2,D:-x+x**2/4})
    assert sp.limit(small,x,0)==0

def coefficients(M):
    """The two rational arrays multiplying r^(-1) and r^(-1) log(r)."""
    P=[];A=[Q(0)]*(M+4);B=A.copy()
    for n in range(M+1):
        c=Q(-1,144) if n==0 else Q(2*(-1)**n*(n+1),n*(n+2)*(n+3)*(n+4))
        P.append(c-sum(comb(3,j)*P[n-j]for j in range(1,min(n,3)+1)))
        s=Q((-1)**n*comb(n+2,2),12)
        b=Q(4,(n+2)*(n+3)*(n+4))
        p=P[-1]-s*sum(Q(1,n+j)for j in (2,3,4))
        for j in range(4):
            A[n+j]+=comb(3,j)*b*p
            B[n+j]+=comb(3,j)*b*s
    return [A,B]

def local(M,c,d):
    lo,hi=radius(c,d)
    L=abs(lo.log())+arb.pi()
    return (2*hi**M*(1+hi)**3
           *(arb(25)/144+(L+arb(3)/(M+3))/12)/((M+4)*(1-hi)))

def outside(N,w,c):
    """Positive integral bound. This does not use the explicit dilogarithms."""
    r=arb(c);t=arb(N+1)/(N+13)
    v=abs(w)
    if not t>v:return arb('+inf')
    A=((1+t)/(1-t))**2
    K=A+2*arb.pi()+((1+r)*A).log()+abs(r.log())+A.log()+arb(13)/6
    B=(1+r)**3*A**4*K/(72*r)
    return B*(v/t)**(N+1)/(1-v/t)

def run():
    verify_closed()
    ctx.prec=160
    inp=json.loads((results/'v20rconv_example.json').read_text(encoding='utf8'))
    known={row['z']:arb(row['value'])for row in inp['values']}
    c=Q(1,8);d=Q(1,3)
    target=arb('1e-24')
    rows=[]
    for z in [Q(1,4),Q(1,2),Q(3,4),Q(19,20)]:
        ctx.prec=160
        r=z/(1-z);w=chart(r,c)
        N=8
        while not outside(N,w,c)<target:N+=8
        M=16;factor=geometric(abs(w)/arb(d),N)
        while not local(M,c,d)*factor<target:M+=16
        ctx.prec=240+4*N
        w=chart(r,c)
        J=coefficients(M)
        V=reexpand(J,-1,1,c,N)
        e=outside(N,w,c)
        v,g=propagate(V,w,d,local(M,c,d),e)
        assert v.rad()<arb('1e-22'),v
        assert v.overlaps(known[str(z)]),(z,v,known[str(z)])
        row=dict(z=str(z),bits=ctx.prec,N=N,M=M,w=w.str(18),
                 local_error_after_transport=g.str(14),disk_tail=e.str(14),
                 value=v.str(35),check='overlaps independent dilog enclosure')
        rows.append(row)
        print(row,flush=True)
    out=dict(scope=inp['scope'],r0=str(c),d=str(d),coefficient_arrays='exact rational, two log levels',
             input_integrals=0,rows=rows)
    (results/'v20rconv_resum.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

