"""Independent angular master and simplex tests at fixed exponents and derivatives."""
from v20backgap01_run import *
from v20backgap01_log import cont
from mpmath import mp
from collections import Counter
def mprat(q):
    return mp.mpf(int(q.numerator))/int(q.denominator)
def real(v,b):
    def poly(p):return sum(mprat(q)*b**i for i,q in enumerate(p.coeffs()))
    return poly(v.u)/poly(v.v)
def powers(w,y):
    return mp.fprod(q**a for a,q in zip(w,y))

def angular_tests():
    mp.dps=55
    tests=[]
    for l,r in [('0.28','1.364'),('2.8','0.625'),('0.19','0.29')]:
        l,r=map(mp.mpf,(l,r))
        b0=mp.mpf('.138');h0=1+b0
        D=1+r;T=1+l*D;L=1+l
        th=T/(D*L)
        V=[mp.hyp2f1(b0,1-b0,h0,th),(1-th)**b0]
        W=(L/(D*T))**b0*mp.gamma(1-b0)
        y=(l,r,L,1+l*r,D,T)
        for m,n in product(range(-3,4),range(1,5)):
            a=W*sum(real(q,b0)*powers(z,y)*V[k]for (z,k),q in massive(m,n).items())
            c=mp.gamma(m+n-h0)*mp.gamma(h0-m)/(mp.gamma(n)*mp.gamma(h0))
            c*=D**(m-h0)*T**(m-h0)*L**(h0-m-n)*mp.hyp2f1(h0-m,m+n-h0,h0,th)
            tests.append(float(abs(a-c)/(1+abs(c))))
        for m,n,S0 in product(range(-3,2),range(-2,5),(2,4)):
            M,N=S0*b0,(2-2*S0)*b0
            F=mp.hyp2f1(M,N,h0,th)
            P=th*N*mp.hyp2f1(M+1,N+1,h0+1,th)/h0
            v=sum(real(q,b0)*th**a*(1-th)**d*(F if not k else P)for (a,d,k),q in cont(m,n,S0).items())
            c=mp.hyp2f1(m+M,n+N,h0,th)
            tests.append(float(abs(v-c)/(1+abs(c))))
    assert max(tests)<1.e-45,max(tests)
    return dict(total=len(tests),maximum_scaled=max(tests),digits=mp.dps)
def regular_test():
    # z^(2b) u^(2b) in C, and explicit H and F masters for E.
    checks=[]
    for tag in 'GCE':
        for par in [(1,-1),(3,4)]:
            engine=Energy(tag,par)
            K=engine.periods()
            tab={((0,)*6,j,(j,(0,)*5)):R(1)for j in range(engine.d)}
            out=contract(engine.integrate(tab),K,4)
            expected={'G':[-2],'C':[-4],'E':[2*s.zeta(2)-5,-5]}[tag]
            for j,a in enumerate(expected):
                # Here rational weight=1 instead of b^-2, so the contracted
                # table through b^0 needs explicit one-order extension below.
                assert out[j,0]==1
                checks.append((tag,par,j,0,str(out[j,0])))
            more=engine.integrate({(p,i,g):w/b for (p,i,g),w in tab.items()})
            out=contract(more,K,4)
            for j,a in enumerate(expected):
                assert s.expand(out[j,0]-a)==0,(tag,par,j,a,out)
                checks.append((tag,par,j,1,str(out[j,0])))
            engine.clear()
    return checks
def beta_tests():
    # Compare simultaneous tau-poles to direct products of complete beta functions.
    tau=s.Symbol('tau')
    checks=[]
    for tag in 'GCE':
        for a,c in [(1,-1),(1,2),(3,4)]:
            E=Energy(tag,(a,c))
            par=(a*tau,(3 if tag=='E'else 2)-a*tau,
                 dict(G=0,C=2,E=1)[tag]+(a-c)*tau,int(tag=='E')+c*tau)
            seed=(1,)*6
            r=(-1,-1,-1,-1,0,0)
            master=int(tag=='E')
            z=E.integrate({(r,master,(0,(0,)*5)):1/b**2})
            ans=contract(z,E.periods(4),4)
            l=par[0]+par[1];u=par[2]+par[3]
            T=reg(tuple(sum(v**j for v in par)-l**j-u**j for j in range(2,7)))
            for n in range(5):
                ref=s.cancel(T[n]*l*u/s.prod(par))
                fp=s.expand(s.series(ref,tau,0,1).removeO()).coeff(tau,0)
                assert s.expand(ans.get((0,n-4),0)-fp)==0,(tag,a,c,n,ans,fp)
            checks.append((tag,a,c))
            E.clear()
    return checks
def run():
    install(865)
    a=angular_tests()
    checks=regular_test()
    d=dict(angular=a,polynomial_moments=checks,simultaneous_beta=beta_tests())
    print(a,len(checks),flush=True)
    (results/'v20backgap01_check.json').write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
