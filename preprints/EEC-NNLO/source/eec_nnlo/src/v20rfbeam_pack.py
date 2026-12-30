"""Bound the batch size of rational multivariate dictionary construction.

A merged support may have tens of thousands of rational coefficients. Build
small polynomials separately, then combine them by a balanced sum. All
calls are private to this driver, the shared Euler routines are unchanged.
"""
from types import FunctionType
from itertools import islice
from flint import fmpq_mpoly_ctx as Context
import v20rfpush
import v20rfsplit
import v20rfbeam_taylor
import v20rfbeam_horner
from v20rfbeam_compact import compact
import time

class Chunk:
    def __init__(self,ctx):self.ctx=ctx
    @classmethod
    def get(cls,names):return cls(Context.get(names))
    def constant(self,v):return self.ctx.constant(v)
    def from_dict(self,t):
        cap=160
        if len(t)<=cap:return self.ctx.from_dict(t)
        it=iter(t.items())
        pieces=[self.ctx.from_dict(dict(islice(it,cap)))for j in range(0,len(t),cap)]
        while len(pieces)>1:
            pieces=[pieces[i]+pieces[i+1]for i in range(0,len(pieces)-1,2)]+(pieces[-1:]if len(pieces)%2 else [])
        return pieces[0]

def private(fn,**updates):
    return FunctionType(fn.__code__,dict(fn.__globals__,**updates),fn.__name__,fn.__defaults__,fn.__closure__)
taylor=private(v20rfbeam_taylor.packsplit,Ctx=Chunk)
horner=private(v20rfbeam_horner.packsplit,Ctx=Chunk)
def packsplit(A,L,R,show=False):
    if len(L.order)in (3,4) and len(A)*L.n>=12000:
        if show:print('Horner',L.n,len(A),flush=True)
        return horner(A,L,R,show)
    return taylor(A,L,R,show)
strong=private(v20rfsplit.strong,packsplit=packsplit)
_run=private(v20rfpush.run,fast_mat=strong,few=compact)
def run(*args,**kwargs):
    # strong() imports gaugeplus dynamically; keep its choice local to
    # this serial worker and restore it even on a failed integral.
    from unittest.mock import patch
    with patch.object(v20rfpush,'gaugeplus',private(v20rfpush.gaugeplus,few=compact)):
        return _run(*args,**kwargs)

def advance(*args,**kwargs):
    from unittest.mock import patch
    import v20rfseven_vector
    fn=private(v20rfseven_vector.advance,few=compact,strong=strong)
    with patch.object(v20rfpush,'gaugeplus',private(v20rfpush.gaugeplus,few=compact)):
        return fn(*args,**kwargs)

def benchmark():
    from flint import fmpq
    ctx=Chunk.get(('u','v','x','c'))
    for k in (1000,4000,10000):
        t={(i%11,(i//11)%11,(i//121)%11,i//1331):fmpq((17*i-5)*10030001,317*(1+i%30))for i in range(k)}
        start=time.perf_counter();p=ctx.from_dict(t);a=time.perf_counter()
        q=ctx.ctx.from_dict(t);b=time.perf_counter()
        print(k,round(a-start,4),round(b-a,4),flush=True)
        assert p==q

if __name__=='__main__':benchmark()

