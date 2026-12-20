"""Angular branches with only rational linear poles at rational z,p,rho."""
import sympy as s
import mpmath as mp
import json
from exch_reduce import fields,integrate_branch,direct,w,x as t,OUT

def angular(z,p,rho):
    z,p,rho=map(s.Rational,(z,p,rho))
    if not all(0<v<1 for v in (z,p,rho)):raise ValueError('interior points required')
    q=(1-p)/(1-z*p)
    r=p+q-1
    a=1-p;b=1-q;c=1-r
    scale=(1-rho)/(1-r*rho)
    x=scale*p;y=scale*q
    g=z*x*y
    A=x-g;B=y-g;m=1-x-y+g
    inputs=(g,A,B,m)
    E,G,Z,terms=fields(*inputs)
    d0=g+B*Z
    d1=E.coeff(t,1)/2
    d2=E.coeff(t,2)
    assert d2==scale**2*c**2
    disc=d0**2*d2-d1**2
    K=(d2*t+d1)/disc
    dh=(1-r)/r
    h=1+dh*w
    T=s.cancel(r*(h-1)*(b*h+a*rho)/(c*(b+r*a*rho)*h))
    jac=T.diff(w)
    jac_over_D=dh/(h*scale*c)
    D=s.cancel(jac/jac_over_D)
    assert s.cancel(E.subs(t,T)-D**2)==0 and s.expand(E.subs(t,1-t)-G)==0
    D0,D1=D.subs(w,0),D.subs(w,1)
    roots=set()
    def integrate(density,logarg):
        density=s.cancel(density)
        logarg=s.cancel(logarg)
        if not density:return mp.mpf(0),mp.mpf(0)
        for expr in [s.denom(density),s.denom(logarg),s.numer(logarg)]:
            for poly,_ in s.factor_list(expr)[1]:
                assert s.degree(poly,w)==1
                u=s.solve(poly,w)[0]
                assert u<=0 or u>=1
                roots.add(u)
        assert s.denom(density).subs(w,0) and s.denom(density).subs(w,1)
        return integrate_branch(density,logarg)
    result=[]
    for i,row in enumerate(terms):
        logarg=[A*m*t,A**2*t*(1-t),g*A*t,A**2*t*t][i]
        ptotal=mp.mpc(0);qtotal=mp.mpc(0)
        endpoints=[0,0]
        for j,f in enumerate(row):
            if not f: continue
            L=logarg
            if j==2:
                f=f.subs(t,1-t)
                L=L.subs(t,1-t)
            u0=s.cancel(t*f).subs(t,0)
            u1=s.cancel((1-t)*f).subs(t,1)
            if j in (1,2):
                u0/=D0
                u1/=D1
            if j==3:u0=-u0
            if j==2:
                endpoints[1]+=u0;endpoints[0]+=u1
            else:
                endpoints[0]+=u0;endpoints[1]+=u1
            sub=u0/t+u1/(1-t)
            if j in (0,3):
                maps=[(w,1)] if j==0 else [(Z*w,-1),(Z+(1-Z)*w,1)]
                for v,sign in maps:
                    plain,mixed=integrate((sign*f-sub).subs(t,v)*v.diff(w),L.subs(t,v))
                    ptotal+=plain;qtotal+=mixed
                continue
            # f/D=V1/D+V3/D^3. E has negative discriminant.
            num,den=s.fraction(s.cancel(E*f))
            V3=s.rem(num*s.invert(den,E,t),E,t)
            V1=s.cancel(f-V3/E)
            R=V3*K
            J0=R.subs(t,0)/D0
            J1=R.subs(t,1)/D1
            # Subtract the interpolation of J=R/D at both ends before IBP.
            density=((V1-s.diff(V3,t)*K).subs(t,T)*jac_over_D+
                     (J1-J0-sub).subs(t,T)*jac)
            correction=-(R.subs(t,T)*jac_over_D-((1-T)*J0+T*J1)*jac)*(L.diff(t)/L).subs(t,T)
            plain,mixed=integrate(density,L.subs(t,T))
            adjust,_=integrate(correction,s.Integer(1))
            ptotal+=plain;qtotal+=mixed+adjust
        assert endpoints==[0,0]
        assert abs(ptotal.imag)+abs(qtotal.imag)<mp.mpf('1e-25')
        result.append([ptotal.real,qtotal.real])
    return inputs,sorted(roots),result

def main():
    mp.mp.dps=42
    out={}
    for p in [('1/2','1/3','2/5'),('3/4','4/7','3/5'),('1/10','2/3','5/8')]:
        data,roots,result=angular(*p)
        ref=direct(*data)
        dev=max(abs(a-b) for u,v in zip(result,ref) for a,b in zip(u,v))
        print(p,mp.nstr(dev,6),len(roots),flush=True)
        assert dev<mp.mpf('1e-24')
        out[','.join(p)]=dict(invariants=data,unit_interval_letters=roots,linear=result,direct=ref,max_abs_dev=dev)
    (OUT/'exch_linear.json').write_text(json.dumps(dict(keys='z,p,rho',rows='12,13,23,24',points=out),indent=2,default=str)+'\n')

if __name__=='__main__':main()
