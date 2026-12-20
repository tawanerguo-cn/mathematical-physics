"""Primary line q -> q g (q' qbar') jet at CF^2 F. Extraction from raw CDR traces."""
import sympy as s
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
import json
from abrr_wick import load,TAU
from v20end_barnes import e,H,evaluate,truncate
M=2*H+1
x,y,t,U,V,W,S=s.symbols('x y t U V W S')
ROOT=Path(__file__).resolve().parents[1]

@lru_cache(None)
def tracing():
    # Leading collinear tensor: x,y,t = q,g,K fractions, U,V,W = s_qg,s_qK,s_K.
    # Axis p2 used in the K rest frame. T0 is trace and Tb the axis component.
    return fast_trace()

def fast_trace(unaveraged=False):
    from flint import fmpq_mpoly_ctx
    labels=('x','y','U','V','W','S','e')
    labels+=('R','T','r')
    x,y,U,V,W,S,e,R,T,r=fmpq_mpoly_ctx.get(labels).gens()
    t=1-x-y
    dots=[x/2,U/2,y/2,(V-W)/2,t/2,(S-U-V)/2,W]
    den=[None,None,U,V,S,y,t,y+t]
    axis=[W*x-t*(V-W)/2,-t**2/2,W*y-t*(S-U-V)/2]
    if unaveraged:axis=[t*(2*R-V+W)/2,t**2*(2*r-1)/2,t*(2*T-S+U+V)/2]
    rows=[0,0]
    L=U**2*V**2*S**2*y**2*t**4*(y+t)**2*W
    for (d,j,k,ds),c in load().items():
        degree=sum(int(u in (1,3,5,6)) for u in ds)-sum(int(u in (2,3,4)) for u in d)
        if j>=2:degree+=1-TAU[j-2].count(1)
        if degree>-2:continue
        assert degree==-2
        g=c*s.prod(dots[u] for u in ds)*(L//s.prod(den[u] for u in d))
        if j>=2:
            a,b=TAU[j-2]
            g=(g//(W*t**2))*axis[a]*axis[b]
        rows[int(j>0)]+=g*(4-2*e)**k
    res=[]
    if unaveraged:rows=[rows[0]-rows[1]]
    for mode in range(len(rows)):
        g=rows[mode].gcd(L)
        z={name:s.Symbol(name) for name in labels}
        res.append(s.sympify(str(rows[mode]//g).replace('^','**'),locals=z)/
                   s.sympify(str(L//g).replace('^','**'),locals=z))
    return tuple(res)

def angular_terms(unaveraged=False):
    for mode,val in enumerate(fast_trace(True) if unaveraged else tracing()):
        table=defaultdict(int)
        num,den=s.fraction(val)
        (a,b,c,d),ex=s.Poly(den,U,V,W,S).terms()[0]
        assert s.cancel(den/(U**a*V**b*W**c*S**d*ex))==1
        for (i,j,k,l,*rest),v in s.Poly(num,U,V,W,S,*s.symbols('R T')).terms():
            assert i+j+k+l+sum(rest)-a-b-c-d==-2
            if l>=d and not unaveraged:continue
            if not unaveraged:rest=[]
            table[i-a,j-b,k-c-1,d-l,*rest]+=v/ex
        yield {k:s.factor(v) for k,v in table.items() if v}

def export():
    P=next(angular_terms(True))
    assert len(P)==33
    d=dict(definition='Sum over 33 rows. key is power U,V,W,negative power S, power R,T. U=s_qg,V=s_q34,W=s34,S=s_qg34,R=s_q3,T=s_g3. Full |P|^2=2 times sum rows. x,y,t are plus fractions q,g,34 (t=1-x-y), r=x3/t. e=epsilon. Ordered jet measurement times Born division contributes 1/H on this sum with H=1-e.',rows=[[list(k),str(v)]for k,v in P.items()])
    (ROOT/'results/v20endface_primary33.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf-8')

if __name__=='__main__':export()
