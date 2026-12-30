"""Compact mixed-pair solution in GPLs on 0,+1,-1. No phase-space quadrature.
The argument x=-i*sqrt(z/(1-z)), and p=1/x. The stored coefficient is
rational in p. The sign convention for letter +1 is dt/(t-1)."""
from flint import acb,arb,ctx
from pathlib import Path
import mpmath as m
import json
from math import log10,ceil

ROOT=Path(__file__).resolve().parents[1]
H=json.loads((ROOT/'results/ps_hpl.json').read_text())
words=sorted({tuple(w[j:]) for row in H for w,*_ in row for j in range(len(w)+1)},key=len)
def evaluate(z,n):
    z=arb(z); p=acb(0,(1/z-1).sqrt())
    x=1/p
    t=acb(0)
    f={u:acb(not u) for u in words}
    while True:
        last=float(abs(x-t))<=(.5 if t==0 else .5*float(abs(t)))
        h=x-t if last else (t/2 if t!=0 else acb(0,'-0.5'))
        arr={():[f[()]]+[acb(0)]*n}
        for u in words[1:]:
            y=arr[u[1:]]
            if t==0 and u[0]==0:
                assert y[0]==0
                arr[u]=[f[u]]+[y[k]/k for k in range(1,n+1)]
            else:
                q=h/(u[0]-t)
                cur=acb(0);vals=[f[u]]
                for k in range(1,n+1):
                    cur=q*(cur-y[k-1]);vals.append(cur/k)
                arr[u]=vals
        f={u:sum(v,acb(0)) for u,v in arr.items()}
        t=t+h
        if last:break
    l=z.log();z2=arb(2).zeta();z3=arb(3).zeta()
    powers={k:p**k for k in {k for row in H for _,_,_,_,nd in row for pol in nd for k,_,_ in pol}}
    def ev(pol):return sum((powers[k]*a/b for k,a,b in pol),acb(0))
    a,b,c=[sum((ev(num)/ev(den)*l**j*z2**h*z3**k*f[tuple(w)] for w,j,h,k,(num,den) in row),acb(0)) for row in H]
    return a,b*2/3,8*(c-a*z2)/9

def components(z,digits=24,extra=0):
    old=ctx.dps
    with m.workdps(max(40,len(str(z))+10)):
        v=m.mpf(str(z))
        if not 0<v<1: raise ValueError("open interval")
        guard=int(m.ceil(-m.log10(min(v,1-v))))
    try:
        ctx.dps=digits+25+extra+10*guard
        n=ceil((digits+13+extra+7*guard)/log10(2))
        val=evaluate(str(z),n)
        with m.workdps(ctx.dps):
            for r in val:
                if not r.is_finite() or float(r.real.rad())>10.**(-digits) or float(abs(r.imag))>10.**(-digits):
                    raise ArithmeticError("increase precision")
            return tuple(m.mpf(r.real.mid().str(ctx.dps,radius=False)) for r in val)
    finally:ctx.dps=old
if __name__=='__main__':
    import sys
    m.mp.dps=42
    for s in sys.argv[1:] or ['0.01','0.5','0.99']:
        print(s,*[m.nstr(x,32) for x in components(s)])
