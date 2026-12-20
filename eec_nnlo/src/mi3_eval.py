"""Direct all orders in D and Arb Laurent expansion to finite terms, bare ordered PG subgraph."""
from mi3_reduce import RED,ROOT
from functools import lru_cache
from flint import arb,arb_series as S,ctx
import mpmath as mp
import numpy as np
from math import ceil,log
import json
@lru_cache(None)
def tab():return json.loads(RED.read_text())

def specific(e):
    b=1-e
    G=mp.gamma(2*b)*mp.gamma(b)**2/mp.gamma(4*b)
    return mp.beta(2*b-1,2*b-1)*mp.beta(b,b)*mp.hyper([1,2*b-1,b],[4*b-2,2*b],1)/G
def pref(e,z):
    b=1-e
    return (z*(1-z))**(-e)*mp.exp(3*mp.euler*e)*mp.gamma(2*b)*mp.gamma(b)**2/(64*b*mp.gamma(3*b)*mp.gamma(4*b))
def exact(e,z,mode='groups',*,table=None):
    e,z=mp.mpf(e),mp.mpf(z)
    J=specific(e)
    @lru_cache(None)
    def xint(i,j):
        a=3-2*e+i;b=5-4*e+j
        return mp.beta(a,b)*mp.hyp2f1(a,a,a+b,z)
    d=pref(e,z)
    def f(v):
        total=0
        for (r,t,i,j,s),p,q in v:
            total+=(z**r*(1-z)**t*xint(i,j)*J**s*mp.polyval(p[::-1],e)/mp.polyval(q[::-1],e))
        return d*total
    return {k:f(v) for k,v in (tab() if table is None else table)[mode].items()}
def poles(z,mode='groups',dps=54,taildigits=28,*,table=None):
    # Arb on a finite series. Error in truncating the z sum checked by increasing truncation.
    ctx.dps=dps;ctx.cap=4
    z=arb(str(z))
    n=ceil((taildigits+6)*log(10)/-log(float(z)))
    e=S([0,1]);b=1-e
    pre=(-e*(z*(1-z)).log()+3*arb.const_euler()*e).exp()*(2*b).gamma()*b.gamma()**2/(64*b*(3*b).gamma()*(4*b).gamma())
    a2=arb(2).zeta();a3=arb(3).zeta();a4=arb(4).zeta();a5=arb(5).zeta()
    spec=S([a2,9*a3,38*a4,207*a5-45*a2*a3])*(4*b).gamma()/((2*b).gamma()*b.gamma()**2)
    @lru_cache(None)
    def xint(i,j):
        a=3-2*e+i;c=a+5-4*e+j
        u=t=a.gamma()*(c-a).gamma()/c.gamma()
        for i in range(n):
            t=t*z*(a+i)**2/((c+i)*(i+1))
            u+=t
        return u
    out={}
    for k,v in (tab() if table is None else table)[mode].items():
        val=S([])
        for (r,t,i,j,s),p,q in v:
            j0=next(l for l,f in enumerate(q) if f)
            assert j0<=3
            val+=S(([0]*(3-j0)+p)[:4])/S(q[j0:j0+4])*z**r*(1-z)**t*xint(i,j)*(spec if s else 1)
        reg=pre*val
        out[k]=[mp.mpf(reg[i].mid().str(dps-5,radius=False)) for i in range(4)]
    return out

def main():
    mp.mp.dps=50
    data={'entries':{},'title':'one labelled PG pair. contains coupling phase, omits a^3 and color. order (-3,-2,-1,0)'}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        x=poles(z);y=poles(z,taildigits=22,dps=37)
        errs={k:mp.nstr(max(abs(a-b) for a,b in zip(x[k],y[k])),6) for k in x}
        data['entries'][z]=dict(terms={k:[mp.nstr(a,25) for a in row] for k,row in x.items()},max_abs_change=errs)
        print(z,{k:list(map(float,v)) for k,v in x.items()},errs,flush=True)
    (ROOT/'results/mi3_values.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
