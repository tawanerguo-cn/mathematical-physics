"""Integrate the remaining recoil energy r with exact endpoint logarithmic moments."""
from flint import arb,arb_series,ctx
from v20ab_pp import fixed,borntrace
from v20ab_build import ROOT
import json,time

def moments(m,dps):
    # mean of y^i log[h*(a+y)], y uniform on [-1,1].
    def logmom(i,a,h):
        M=i+1
        s=(1-(-1)**M)*h.log()+(1-(-a)**M)*(a+1).log()
        if a>1:s+=((-a)**M-(-1)**M)*(a-1).log()
        s-=sum(2*(-a)**j/(i-j+1) for j in range(i%2,i+1,2))
        return s/(2*M)
    h=arb(1)/(2*m)
    return [[logmom(i,arb(2*j+1),h) for i in range(dps+1)] for j in range(m)]

def solve(input,parts=2,n=60,prec=160):
    with ctx.workdps(prec):
        save=ctx.cap
        try:
            ctx.cap=n+1
            x,z,u=map(arb,map(str,input))
            H=1-z*x
            b=1-x-u
            y0=b/H
            rm=b/(1-x)
            W=z*x*y0
            Z=z*u/(H*(1-z*y0))
            G=borntrace(1-x,1-y0,u,W)
            beta=(x*y0)**2*G/(24*H)
            ell=(W*u*Z*rm**2).log()
            weights=moments(parts,n)
            total=[arb(0) for _ in range(n+1)]
            total[0]=-4*beta*arb.pi()**2/6
            for k in range(parts):
                t=arb_series([2*k+1,1])/(2*parts)
                r=rm*t; y=y0*(1-t)/(1-r); mass=u/(1-r)
                D=(x*y)**2*mass/((1-r)*H)/48
                def terms(g):
                    a,j,_=fixed(x,y,z,r,g,lambda x:x.sqrt(),lambda x:x.log())
                    return D*a,D*j
                a,j=terms(False); c,v=terms(True)
                L1=(rm**2*W*u/(1-r)**2).log()
                L2=(rm*W*b/(1-r)**2).log()
                f0=(a+2*c+j*L1+2*v*L2-4*beta*ell)/t
                f1=(2*j+2*v-8*beta)/t
                f2=(j+4*v-4*beta)/t
                for i in range(n+1):
                    q=f0[i]/(i+1) if i%2==0 else 0
                    total[i]+=(q+f1[i]*weights[k][i]+(-1)**i*f2[i]*weights[-1-k][i])/parts
            if not all(t.is_finite() for t in total):raise ArithmeticError(input,parts,n)
            return total
        finally:ctx.cap=save

def reference(input,n):
    from v20ab_grid import gauss,bind
    import numpy as np
    x,z,u=input
    H=1-z*x
    b=1-x-u
    y0=b/H
    rm=b/(1-x)
    W=z*x*y0
    Z=z*u/(H*(1-z*y0))
    G=borntrace(1-x,1-y0,u,W)
    beta=(x*y0)**2*G/(24*H)
    ell=np.log(W*u*Z*rm**2)
    t,w=gauss(n)
    r=rm*t
    y=y0*(1-t)/(1-r)
    D=(x*y)**2*u/((1-r)**2*H)/48
    vals=bind(True,True)(np.stack([x+0*r,y,z+0*r,r],axis=1))
    # Use the same elementary logarithmic split, with a separate Gauss sum.
    # Endpoint coefficients s(t), q(t) have smooth extensions. Use an
    # interpolatory weight integrating polynomials times log exactly.
    A,J,C,V=[vals[:,i]*D for i in [0,1,3,4]]
    a=(A+2*C+J*np.log(rm**2*W*u/(1-r)**2)+2*V*np.log(rm*W*b/(1-r)**2)-4*beta*ell)/t
    l=(2*J+2*V-8*beta)/t
    h=(J+4*V-4*beta)/t
    M=np.polynomial.legendre.legvander(2*t-1,n-1)
    coef=np.array([-1]+[(-1)**(j+1)*(2*j+1)/(j*(j+1)) for j in range(1,n)])
    lw=w*(M@coef)
    return float(w@a+lw@l+lw[::-1]@h-4*beta*np.pi**2/6)
def check():
    records=[]
    for event in [(.4,.5,.075),(.21,.73,.23),(.59,.15,.125)]:
        t0=time.time()
        with ctx.workdps(110):
            A=solve(event,4,80,240)
            B=solve(event,6,60,220)
            g=reference(event,48)
            result=sum(A)
            record=dict(x_z_u=event,GL48=g,series80=result.str(35),series60_alt=sum(B).str(35),
                      partial=[sum(A[:i+1]).str(25) for i in (10,20,40,60)],
                      GL_error=abs(float(result)-g),internal_change=float(abs(result-sum(B))))
            print(event,record,time.time()-t0,flush=True)
            records.append(record)
    (ROOT/'results/v20ab_ppseries.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':check()
