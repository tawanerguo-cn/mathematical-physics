"""Exact integration of the PP + PG angular collinear logarithms, all masses.

The last variable is a weight <=3 GPL on each of two reciprocal charts.
All helper series are regular power series times explicit powers of log x.
"""
from flint import arb,arb_series,ctx
from math import factorial,ceil
from pathlib import Path
import time,json
ROOT=Path(__file__).resolve().parents[1]

class L:
    __slots__=('p',)
    def __init__(self,*p):
        self.p=tuple(t if isinstance(t,arb_series) else arb_series([t]) for t in p)
    def wrap(self,x):return x if isinstance(x,L) else L(x)
    def __add__(self,b):
        b=self.wrap(b)
        return L(*[(self.p[k] if k<len(self.p) else 0)+(b.p[k] if k<len(b.p) else 0)
                    for k in range(max(len(self.p),len(b.p)))])
    __radd__=__add__
    def __neg__(self):return L(*[-v for v in self.p])
    def __sub__(self,b):return self+-self.wrap(b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        b=self.wrap(b)
        return L(*[sum(self.p[j]*b.p[i-j] for j in range(max(0,i-len(b.p)+1),min(i+1,len(self.p))))
                   for i in range(len(self.p)+len(b.p)-1)])
    __rmul__=__mul__
    def __truediv__(self,b):return L(*[t/b for t in self.p])
    def primitive(self):
        # ∫_0^x log(t)^k f(t) dt by parts.
        cp=ctx.cap
        out=[[arb(0) for i in range(cp)] for k in self.p]
        for k,s in enumerate(self.p):
            for i,c in enumerate(s.coeffs()[:cp-1],1):
                c=c/i
                for j in range(k,-1,-1):
                    out[j][i]+=c
                    c=-j*c/i
        return L(*map(arb_series,out))
    def shift(self,n):
        assert all(t[i].contains(0) for t in self.p for i in range(n))
        return L(*[arb_series(t.coeffs()[n:]) for t in self.p])
    def integral(self,q,N):
        l=q.log()
        val=arb(0)
        for k,row in enumerate(self.p):
            acc=arb(0)
            for n in range(N+1,0,-1):
                phi=arb(1)
                for j in range(1,k+1):phi=l**j-j*phi/n
                acc=(acc+row[n-1]*phi/n)*q
            val+=acc
        return val

def charts(z,xside):
    e=1-z
    w=arb_series([0,1]);l=L(0,1)
    h=1-z*w
    t=1-w
    V=1/h;Q=1/t
    if xside:
        v=t/h
        P=L(h.log()-e.log())-l
        d=z*V-Q
        d2=(P*d).primitive()+arb.pi()**2/6
        d3=(d2*d).primitive()+arb(3).zeta()
        h011=(P*P*d/2).primitive()+arb(3).zeta()
        logmu=L(t.log())
        l0=l+L(z.log()+2*t.log()-h.log())
        scale=arb(1)/(3*e*e)
    else:
        v=w
        P=L(-t.log())
        d2=P.shift(1).primitive()
        d3=d2.shift(1).primitive()
        h011=(P*P/2).shift(1).primitive()
        logmu=l+L(e.log()-h.log())
        l0=l*2+L(z.log()+e.log()+t.log()-2*h.log())
        scale=V**2/(3*e)
    H=h/e if xside else V
    mu=t if xside else e*v*V
    D=1-v
    U=d3+h011
    H101=d2*P-2*h011
    z2=arb.pi()**2/6
    z3=arb(3).zeta()
    # J_f(v)=v∫f(t)/(1-vt)dt, DJ=(1-v)v*dJ/dv.
    J=[P,-d2,-d2-P*P/2,2*d3,U+d3+H101-z2*P,
       2*(U+H101+P*P*P/6),z2*P-U]
    dU=(d2+P*P/2)*D
    DJ=[L(v),-P*D,-P,2*d2*D,dU+d2-z2*v,
        2*(dU+d2*v+P*P*v/2),L(z2*v)-dU]
    # endpoint integral ∫(1-t)^{nu-1} f(t), through the constant term.
    # Order: 1, ln t, ln(1-t), ln²t, ln t ln(1-t), ln²(1-t), Li₂(t).
    fp=[0,-z2,0,2*z3,z3,0,-2*z3]
    poles=[(1,0,0),(0,0,0),(0,-1,0),(0,0,0),(0,0,0),(0,0,2),(z2,0,0)]
    def moments(n):
        a=arb(1)/n
        H=sum(arb(1)/k for k in range(1,n+1))
        S=sum(arb(1)/(k*k) for k in range(1,n+1))
        return [a,-a*a,-a*H,2*a*a*a,H*a*a-(z2-S)*a,(H*H+S)*a,z2*a-H*a*a]
    moments1=[moments(n) for n in range(1,4)]
    def by_v(f,n):
        return f*(h*Q)**n if xside else f.shift(n)
    def unit(n,i):
        K=J[i]
        Y=DJ[i]-n*J[i]*D
        c=arb(fp[i])
        for k in range(1,n+1):
            m=moments1[k-1][i]
            c-=m
            K-=v**k*m
            Y-=D*(v**k)*(k-n)*m
        F=by_v(K,n+1)
        B=by_v(Y,n+1)
        # F=∫t^n f/(1-vt), B=(1-v)∫t^n f/(1-vt)^2.
        pref=(v*D**3+e*e*v**3*D*H**2+2*z*v*v*D**2*H)*scale
        finite=(L(c)*pref+
            ((-v*F-v*B)*e**2*v**3*D*H**2 + (-v*F+F*mu*D)*2*z*v*v*D**2*H)*scale)
        return [finite]+[L(pref*s) for s in poles[i]]
    # t^3 [l0(4L-4M-3)+8L²-8LM-2M²-9L+3M+8-4ζ2-4Li₂(t)] -3t ln(1-t)-3t².
    ans=[L(0) for _ in range(4)]
    for n,i,c in [(3,0,-3*l0+8-4*z2),(3,1,4*l0-9),(3,2,-4*l0+3),
                  (3,3,8),(3,4,-8),(3,5,-2),(3,6,-4),(1,2,-3),(2,0,-3)]:
        ans=[p+c*q for p,q in zip(ans,unit(n,i))]
    # Multiply by mu^nu.
    out=[]
    for i in range(4):
        y=L(1)
        x=ans[i]
        for j in range(i+1,4):
            y=y*logmu/(j-i)
            x+=y*ans[j]
        out.append(x)
    return out[::-1]

def solve(z,N,dps=80):
    cap=ctx.cap
    try:
        with ctx.workdps(dps):
            ctx.cap=N+10
            z=arb(str(z));q=1/(1+(1-z).sqrt())
            result=[arb(0) for _ in range(4)]
            for side in (0,1):
                b=charts(z,side)
                result=[u+f.integral(q,N) for u,f in zip(result,b)]
            return result
    finally:ctx.cap=cap

def bound(z,N):
    """Norm bound for the two chart tails after integration, all four orders."""
    e=1-z
    q=1/(1+e.sqrt())
    R=(1+q)/2
    B=1/(1-R)
    K=2-e.log()-z.log()+3*B.log()
    H=2/e+B
    scale=(B**2/e+1/e**2)/3
    m2=2+4*B*K
    m3=2+4*B*m2
    h011=2+5*B*K**2
    U=m3+h011
    h101=m2*K+2*h011
    J=6*(1+K**3+m2+U+h101)
    DJ=16*(1+K**2+m2)
    F=(J+28)*(2*B)**4
    Y=(DJ+6*J+168)*(2*B)**4
    A=16+16*(e*H)**2+32*H
    C=scale*(10*A+32*(e*H)**2*(F+Y)+192*F*H)
    M=C*(80+11*K)*(1+K)**3
    return 12*M*(q/R)**(N+1)

def run():
    with ctx.workdps(90):
        out=[]
        for x in [.5,.25,.75,.1,.9,.05,.95,.01,.99]:
            z=arb(str(x))
            N=64
            while not bound(z,N)<arb('1e-22'):N+=32
            t=time.time();a=solve(x,N,88);w=bound(z,N)
            assert all(q.is_finite() for q in a)
            entry=dict(z=x,N=N,tail=w.str(12),laurent=[q.str(32) for q in a],
                       value=(a[-1]+arb(0,w)).str(26),elapsed=time.time()-t)
            print(x,N,entry['value'],entry['elapsed'],flush=True)
            out.append(entry)
            (ROOT/'results/v20ab_coll.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()
