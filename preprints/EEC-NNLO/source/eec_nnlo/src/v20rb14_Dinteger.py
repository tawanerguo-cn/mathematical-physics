"""Clear rational contents just once before the long contiguous shifts."""
from v20rb14_regular import *
from flint import fmpz_mpoly_ctx,fmpq_mpoly
from math import lcm

def integer_pre(rows,verbose=False):
    tag,pk,meta,V,B,W=reduce9(None,verbose,rows)
    z=fmpz_mpoly_ctx.get(Rr.names())
    den=1
    for table in (V,B):
        for v in table.values():
            for c in set(int(x.q)for x in v.coeffs()):den=lcm(den,c)
    for table in (V,B):
        for q in table:
            v=table[q]*den
            table[q]=z.from_dict({p:c.p for p,c in v.terms()})
    if verbose:print('integer ring',den,len(V),len(B),flush=True)
    spec,pref,F,B0=reg=regular((tag,pk,meta,V,B,W),verbose)
    V.clear()
    q,R=line(reg,B,verbose)
    rational=lambda table:{j:fmpq_mpoly(v,Rr)/den for j,v in table.items()}
    return tag,pk,meta,spec,pref,q,W,rational(F),rational(R)

if __name__=='__main__':
    from v20rb14_Drun import prepareD
    from v20rb14_Dprobe import sample
    t0=time.monotonic()
    tab,rows=prepareD(sample(243,3),False)
    t=time.monotonic()
    a=integer_pre(rows,True)
    print('integer',time.monotonic()-t,flush=True)
    t=time.monotonic()
    b=pre(None,False,rows)
    print('rational',time.monotonic()-t,flush=True)
    assert a==b
    print('all polynomial entries identical')

