"""Convergent open-angle series with a Cauchy remainder for the 3-body conversion."""
import flint as fl
from flint import arb,arb_series as A
from functools import lru_cache
from pathlib import Path
import math,json,sympy as sp
root=Path(__file__).resolve().parents[1]
@lru_cache(None)
def kernel():
    data=json.loads((root/'results/v13scheme.json').read_text())
    y,z,w,hN,hE,T,p,v=sp.symbols('y z w hN hE tree pi2 zeta3')
    expr=[]
    for raw in data['exact']['delta_per_tree'].values():
        b=sp.sympify(raw)
        q=sp.Poly(b.subs({hN:0,hE:0})*T+b.coeff(hN)*hN+b.coeff(hE)*hE,y,z,w,hN,hE,T,p,v)
        assert (q.as_expr().subs(T,1)-b).expand()==0
        assert sum(map(abs,q.coeffs()))<10000
        for m,c in q.terms():
            assert sum(m[3:6])==1 and sum(m[:3]+m[6:])<=(1 if m[3]+m[4] else 3)
        expr.append(q)
    d=int(sp.ilcm(*(c.q for q in expr for c in q.coeffs())))
    return d,sp.lambdify((y,z,w,hN,hE,T,p,v),[(d*q.as_expr()).expand() for q in expr],modules='math',cse=True)
def angular(a,n):
    t=A([0,1]);D=1-a*t;V=1-t;Q=1-2*a*t+a*t*t
    p=arb.pi()**2;v=arb(3).zeta()
    # (X,t/X,t/(1-X), log X pair, Li2(1-X) pair)
    def small(X,I,J,logU,logA):
        P=p/6-(logA.derivative()*logU).integral()+A([logA[i] for i in range(1,n+1)]).integral()
        return X,I,J,(logU,1),(P,-logA)
    # Factor Q exactly via its conjugate roots. Interval recurrence for 1/Q
    # loses cancellations; the polar expression avoids exponentially growing radii.
    u=fl.acb(a,(a*(1-a)).sqrt())
    # direct recurrent multiplication by (a+i sqrt(a-a^2)) would inflate radii
    # use the analytic polar form u^j = a^(j/2) exp(i j theta)
    theta=a.sqrt().acos()
    v0=arb(1)
    Ql=[0];Qinv=[];dl=[0];di=[1]
    for l in range(1,n+4):
        v0*=a.sqrt()
        sn,cs=(theta*l).sin_cos()
        Ql.append(-2*v0*cs/l)
        Qinv.append(v0*sn/u.imag)
        if l<n+3:
            di.append(v0*v0);dl.append(-v0*v0/l)
    D0=A(dl);V0=V.log();DI=A(di);QI=A(Qinv);VI=A([1]*(n+3))
    i=small(a*t*V*DI,D*VI/a,t*D*QI,a.log()+V0-D0,A(Ql)-D0)
    j=small((1-a)*t*DI,D/(1-a),t*D*VI,(1-a).log()-D0,V0-D0)
    k=V,t*VI,A([1]),(V0,0),(A([0]+[arb(1)/(l*l)for l in range(1,n+1)]),0)
    den,fun=kernel()
    def at(L):
        res=[0]*6
        for B,C,H in ((j,k,i),(i,k,j),(i,j,k)):
            (Y,I,U),(Z,J,W0),(W,K,R)=[u[:3] for u in (B,C,H)]
            y,z,w=[u[3][0]+L*u[3][1] for u in (B,C,H)]
            dy,dz,dw=[u[4][0]+L*u[4][1] for u in (B,C,H)]
            T=(Y*Y+Z*Z+2*W)*I*J
            yz=y*z+dy+dz-p/6
            def pair(Y,Z,y,dy,I,J,U,V):
                Rw=w*y+dw+dy-p/6
                an=(W+Z)*I*t/2-Y*V*t/2+y*(2*t*t-Y*Z*U**2/2+2*(Y-Z)*U*t)
                ae=-(W+Z)*I*t/2+W*V*t/2+y*(W*Y*U**2+(4*W+Y)*U*t)/2+Rw*(2*W+Y)*J*t
                return Rw,an,ae
            r,m,b=pair(Y,Z,y,dy,I,J,U,W0)
            s,o,c=pair(Z,Y,z,dz,J,I,W0,U)
            hn=(-4+7*p/6-yz-(y*y+z*z)/2)*T+t*t+m+o
            he=-((-4+7*p/12-r-s-w*w/2)*T+2*W*R*t+2*w*(2*W*R*t+W*W*R*R)+b+c)
            f=fun(y,z,w,hn,he,T,p,v)
            res=[x+q for x,q in zip(res,f)]
        return [x*V*V*DI**3/den for x in res]
    f,g,h,q=map(at,(0,1,-1,2))
    for x,y,z,w in zip(f,g,h,q):
        b=(y+z)/2-x;c=(w-x-4*b-y+z)/6
        out=[x,(y-z)/2-c,b,c]
        assert all(k.prec>=n for k in out)
        yield out
def bound(a,t,r,n):
    # Cauchy for analytic coefficient of log(t)^k, k<=3
    l=-t.log()
    return sum(math.factorial(j)*sum(l**(j-m)/math.factorial(j-m)/(n+1)**(m+1) for m in range(j+1)) for j in range(4))*t*(t/r)**n/(1-t/r)
def solve(z,goal=16,bits=224):
    with fl.ctx.workprec(bits):
        a=arb(str(z));assert 0<a<1
        t=1/(1+(1-a).sqrt());r=(1+t)/2
        d=1-r;m=a*(1-a)
        K=16+4/(m*d**2)+6*(1-m.log()-2*d.log())/d
        M=10**8*K**10
        n=max(48,int(float((M.log()+goal*arb(10).log())/(r/t).log())))
        while M*bound(a,t,r,n)>arb(10)**(-goal):n+=8
        tail=M*bound(a,t,r,n)
        assert tail<arb(10)**(-goal)
        old=fl.ctx.cap;fl.ctx.cap=n+3
        try:
            powers=[];u=arb(1)
            for i in range(1,n+1):
                row=[u*t/i];u*=t
                for k in range(1,4):row.append((u*t.log()**k-k*row[-1])/i)
                powers.append(row)
            ans=[]
            for q in angular(a,n):
                w=sum(q[j][i]*row[j] for i,row in enumerate(powers)for j in range(4))
                ans.append(w+arb(0,tail.upper()))
            return n,tail,ans
        finally:fl.ctx.cap=old
def run():
    src=json.loads((root/'results/v13scheme.json').read_text())
    out={}
    for z,q in reversed(list(src['points'].items())):
        n,b,v=solve(z)
        with fl.ctx.workprec(180):
            err=max(float(abs(x-arb(y))/(1+abs(x))) for x,y in zip(v,q['delta_high_precision']))
            rad=max(float(x.rad()) for x in v)
            print(z,n,rad,err,v[0].str(19),flush=True)
            assert rad<1e-14 and err<1e-13
            out[z]=dict(n=n,tail=float(b),radius=rad,intervals=[x.str(27)for x in v],vs_gauss_scaled=err)
    return dict(scope='Three-body scheme conversion only. Radii for the given input formulas, not for physical C(z).',colors=src['colors'],points=out)
if __name__=='__main__':
    (root/'results/v13series.json').write_text(json.dumps(run(),indent=1)+'\n')
