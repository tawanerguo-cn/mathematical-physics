"""Independent checks of the full-mass PP interference.

The direct integral uses the original 34 EERAD3 terms before polynomial
elimination in a different energy chart, an explicit tilda31 endpoint,
and non-polynomial tanh-sinh quadrature. Point tests use the MCFM spinors.
"""
from flint import arb,ctx
from functools import lru_cache
from v20ab_hpp import ROOT,load,reduce,evaluate
import json,time

@lru_cache(None)
def direct_expression():
    from v20ab_hsym import a,b,u,La,Lb,Ls,Lu,C,Ra,Rb,blocks,primitive,avg,f
    from sympy.printing.pycode import PythonCodePrinter
    class Printer(PythonCodePrinter):
        def _print_Rational(self,r):return '(arb(%i)/%i)'%(r.p,r.q)
    h=primitive()
    raw=sum(avg(p)*h[lab]/(a**i*b**j) for lab,i,j,p in blocks())
    return f.lambdify((a,b,u,La,Lb,Ls,Lu,C,Ra,Rb),raw,modules=[{'arb':arb},'math'],
                     printer=Printer(),cse=True,docstring_limit=0)

def hard(x,y,u,S):
    a,b=1-y,1-x
    z,a1,b1,g=map(lambda x:x.log(),[S,a,b,u])
    d=((1-S-u)**2-4*S*u).sqrt()
    h=2/(1-S-u+d)
    p=S*h;q=u*h
    # Alternative three-mass formula of the independent MCFM implementation.
    C=(2*((-p).polylog(2)+(-q).polylog(2))+p.log()*q.log()+(g-z)*((1+q).log()-(1+p).log())+arb.pi()**2/3)/d
    T=x.polylog(2)-(1-u/b).polylog(2)+(b1-g/2)*z
    U=y.polylog(2)-(1-u/a).polylog(2)+(a1-g/2)*z
    F=direct_expression()
    v=F(a,b,u,a1,b1,z,g,C,U,T)+F(b,a,u,b1,a1,z,g,C,T,U)
    B=(a*b-u)*(a**-2+b**-2)+2*(1+u)*S/(a*b)
    return v/(16*u)+2*B*(16+3*(g-z))/3

def endpoint(w,x,y):
    def R(a,b):return a.log()*b.log()+(1-a).polylog(2)+(1-b).polylog(2)-arb.pi()**2/6
    T=((w+x)**2+(w+y)**2)/(x*y)
    def half(x,y):
        return (w/(w+x)+(w+y)/x+x.log()*(4*w**2+2*w*x+4*w*y+x*y)/(w+y)**2
                -2*(w**2+(w+x)**2)/(x*y)*R(w,y))
    A=half(x,y)+half(y,x)-2*(x*x+y*y)/(x*y*(x+y))+4*w.log()*(w*w/(x+y)**2+2*w/(x+y))
    return 2*(A-3*T*w.log())/3

def de(n):
    tab=[]
    for i in range(-7*n//2,7*n//2+1):
        v=arb(i)/n
        x=1/(1+(-arb.pi()*v.sinh()).exp())
        w=arb.pi()*x*(1-x)*v.cosh()/n
        tab.append((x,w))
    return tab

def raw(z,n):
    z=arb(str(z))
    table=de(n)
    residue=arb(0);fp=arb(0)
    for x,w in table:
        A=1-x
        D=1-z*x
        y0=A/D
        W=z*x*y0
        J=w*(x*y0)**2/(2*D)
        L=endpoint(W,A,1-y0)
        residue+=J*L
        B=(1-y0)/y0
        F=L*A.log()
        for p,h in table:
            d=1-p+B*p
            l=B*p/d
            q=(1-p)/d
            H=hard(x,q*y0,A*l,q*W)
            F+=h*(q*q*H-L)/(p*d)
        fp+=J*F
    return residue,fp

def spin(z,side,p,r):
    from abrr_virt_mp import amplitude,phase,mp
    with mp.workdps(86),ctx.workdps(92):
        zz,pp,rr=map(lambda x:mp.mpf(str(x)),[z,p,r])
        q=1/(1+mp.sqrt(1-zz))
        X=q*pp*(rr if side==2 else 1)
        Y=(1-X)/(1-zz*X)
        t=rr/2 if side==0 else 1-pp*(rr if side==1 else 1)/2
        g=zz*X*Y
        S=g*t*t;u=(1-t)*(1-g*t)
        c=(Y-X)/(1-g)
        # Four azimuths at an exact cone with <n_i n_j>=delta_ij/3.
        values=[amplitude(phase(S,u,c,1/mp.sqrt(3),k*mp.pi/2+mp.pi/9))[1] for k in range(4)]
        H=sum(values)*u/64
        z,p,r=map(lambda x:arb(str(x)),[z,p,r])
        q=1/(1+(1-z).sqrt())
        out=reduce(load(z,side),1-p/2 if side==2 else q*p)
        (a,b,d,e,f),_=evaluate(z,q,side,p,r,out,arb.pi()**2/6)
        N=a+p.log()*(b+d*p.log())+r.log()*(e+f*p.log())
        X=q*p*(r if side==2 else 1);D=1-z*X;Y=(1-X)/D
        t=r/2 if side==0 else 1-p*(r if side==1 else 1)/2
        g=z*X*Y
        weight=q*t**5*(X*Y)**2*(1-g)/(D*(1-g*t))
        if side==0:weight/=2*(1-t)
        check=arb(mp.nstr(H,82))-N/weight
        assert abs(check)<arb('1e-51'),check
        return dict(side='ABC'[side],z=float(z),p=float(p),r=float(r),MCFM=mp.nstr(H,32),
                 EERAD=(N/weight).str(32),absolute_upper=abs(check).upper().str(5))

def main():
    ref=next(v for v in json.loads((ROOT/'results/v20ab_hpp.json').read_text(encoding='utf-8')) if v['z']==.5)
    t0=time.time()
    point=[]
    for z,side,p,r in [(.1,0,.637,.574),(.5,1,.27,.73),(.93,2,.71,.32),(.99,1,.015,.0006)]:
        a=spin(z,side,p,r);point.append(a)
        print(a['side'],a['absolute_upper'],time.time()-t0,flush=True)
    res=[]
    for n in [8,12]:
        with ctx.workdps(132):
            a,b=raw(.5,n)
            assert a.is_finite() and b.is_finite()
            E=abs(a-arb(ref['pole']));F=abs(b-arb(ref['fp']))
            res.append(dict(n=n,pole=a.str(27),fp=b.str(27),pole_abs=E.upper().str(6),fp_abs=F.upper().str(6)))
            print(n,res[-1],time.time()-t0,flush=True)
    out=dict(z=.5,MCFM_checks=point,raw_EERAD= res)
    (ROOT/'results/v20ab_hpp_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    assert E<arb('1e-12') and F<arb('1e-12')
if __name__=='__main__':main()
