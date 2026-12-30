"""All masses and both measured energies of the primary PP soft/antenna transfer.

Use the analytic regulator u^nu. Return Laurent coefficients -3..0 with
rigorous truncation bounds separate from roundoff balls (flint/Arb).
"""
from v20ab_mellin import *
from flint import acb
import time,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def rows(z,N):
    e=1-z
    knots=[]
    for k in range(N+1):
        m=(1-(arb(k)/N).cos_pi())/2 if k not in (0,N) else arb(int(k==N))
        den=e+z*m
        D=z.log()-den.log()
        G=den.log()-e.log()
        F=(e/den).polylog(2)-G*m.log() if k else arb.pi()**2/6
        g=(1+m)/(e+m)
        A=D*D-6+2*F;B=4*D+2*G;C=6+2*D
        knots.append([A,B,C,g*A,g*B,g*C,g])
    def poly(f):
        v=acb.dft(list(f)+list(f[-2:0:-1]))
        return [w.real/(N*(2 if k in (0,N) else 1)) for k,w in enumerate(v[:N+1])]
    coeff=[poly(f) for f in zip(*knots)]
    result=[[arb(0) for _ in range(7)] for i in range(N+1)]
    for k in range(N+1):
        c=1
        for j in range(k+1):
            for out,v in enumerate(coeff):result[j][out]+=v[k]*c
            c=c*(-2)*(k-j)*(k+j)//((2*j+1)*(j+1))
    return result

def major(z,N):
    e=1-z
    d=3*e/4
    rho=1+2*d+2*(d*(1+d)).sqrt()
    q=1/rho
    n=N+1
    # Sum k^2 rho^{-k} for k>N.
    S=q**n*(n*n/(1-q)+2*n*q/(1-q)**2+q*(1+q)/(1-q)**3)
    L=(4/e).log()+arb.pi()/2
    D=-z.log()+L;G=2*L
    F=arb.pi()**2/6+(1+d)*4/e*(D+1)
    g=4*(2+d)/e
    A=D**2+6+2*F;B=4*D+2*G;C=6+2*D
    r=arb('.5')
    h=[direct(z,p,r,-r) for p in range(3)]
    # Nonconstant Chebyshev factors: A, B log m, C log W,
    # and three further degree-two monomials times g.
    v=A+2*(B+C)
    t=(2*e*h[2]*v+(4*z*e*h[1]+2*z*z*h[0])*g*(v+16+32+24))/3
    return 8*S*t

def solve(z,N,guard=None):
    # A term near order N will multiply coefficients of size (3+sqrt(8))^N.
    guard=guard or (85+N)
    with ctx.workdps(guard):
        z=arb(str(z));e=1-z
        M=major(z,N)
        coeff=rows(z,N)
        T=dictionary(z,N,guard-10)
        output=[]
        for power in [-3,-2,-1,0]:
            out=arb(0)
            for i,(a,b,c,A,B,C,g) in enumerate(coeff):
                for p,h in enumerate([2*z*z,4*z*e,2*e]):
                    y=T[p][i]
                    if p==2:
                        l0,l1,l2,t=a,b,c,int(i==0)
                    else:
                        l0,l1,l2,t=A,B,C,g
                    def f(m,w):return logmoment(y,m,w,power)
                    out+=h*(l0*f(0,0)+l1*f(1,0)+l2*f(0,1)+t*(4*f(1,1)+4*f(2,0)-3*f(0,2)))
            output.append(out/3)
        return output,M

def main(zs):
    path=ROOT/'results/v20ab_softall.json'
    out=[]
    with ctx.workdps(80):
        for z in zs:
            N=32
            while not major(arb(str(z)),N)<arb('1e-21'):N+=8
            start=time.time()
            a,b=solve(z,N)
            assert all(q.is_finite() for q in a)
            print(z,N,a[-1].str(26),b.str(4),time.time()-start,flush=True)
            out.append(dict(z=z,N=N,laurent=[q.str(30) for q in a],tail=b.str(12),
                   value=(a[-1]+arb(0,b)).str(24),runtime=time.time()-start))
            path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':
    import sys
    main(list(map(float,sys.argv[1:])) or [.5,.25,.75,.1,.9,.05,.95,.01,.99])
