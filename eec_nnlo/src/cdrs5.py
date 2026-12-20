"""CDR vector singlet five-body interference, dPi5 normalization and Born 4.
No soft subtraction. All propagators use the same geometric truncation if J is finite.
"""
from singlet_eik_wick import generate,products
from singlet_rr3 import mass2,dot
from phase_mom3 import ctx,F,lru_cache
from math import prod
from collections import defaultdict
@lru_cache(None)
def blocks(D):
    out=defaultdict(lambda:ctx(5).constant(0))
    for sign,m,sig,d in generate():
        den=tuple(sorted(d))
        for c,w in products(sig,D):
            out[den]+=sign*c*prod(dot(m[i],m[j]) for i,j in w)
    return {k:v*F(1,8*64) for k,v in out.items()}
def poly(D,J=1):
    if not isinstance(J,int) or J<1:raise ValueError('positive order required')
    # Four repeated Lorentz indices across two separate traces: at most two closed loops.
    D=F(D)
    @lru_cache(None)
    def inv(k):
        u=1-mass2(k)
        return sum(u**j for j in range(J))
    p=ctx(5).constant(0)
    for k in (4,5,6):
        weight=prod((D-j)/(k-j) for j in (4,5,6) if j!=k)
        if not weight:continue
        for den,num in blocks(k).items():
            p+=weight*num*prod(inv(i) for i in den)
    return (p,)
