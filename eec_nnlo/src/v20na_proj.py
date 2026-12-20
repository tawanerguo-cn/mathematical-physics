"""Polynomial numerators in the measured A,B,m,W and recoil u,v angles."""
import v20na_average as base
from flint import fmpq_mpoly_ctx
from functools import lru_cache
from collections import Counter
from math import prod
T=fmpq_mpoly_ctx.get(('x','y','A','B','m','W','r'))
x,y,A,B,m,W,r=T.gens()
one=T.constant(1);zero=T.constant(0)
s=m*(1-r)
def change(pg):
    # PP: x=s_ag, y=s_bg. PG: x=s_ab, y=2g.K.
    return (x,A-x,m*r,s,y,W,B-y)if pg else(W,A-x,B-y,s,m*r,x,y)
def sub(p,values):
    g=values+[zero]*3
    return p.compose(*g)
@lru_cache(None)
def projected(pg):
    _,full,den=base.weighted()
    pa=sub(full//(base.s*base.t),list(change(pg)))
    ds=[(sub(base.LINES[i],list(change(pg))),n)for i,n in Counter(den).items()]
    ds.extend([(s,1),(change(pg)[4],4),(s+change(pg)[4],2)])
    return pa,ds
if __name__=='__main__':
    for pg in (False,True):
        pn,d=projected(pg)
        print(pg,len(pn),pn.degrees(),d)
        for key,v in d:
            print(key,'divisor?',pn.gcd(key**v))
