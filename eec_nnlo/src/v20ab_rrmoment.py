"""Analytic Chebyshev-Mellin sum on any real-emission chart.

One log per sphere primitive. The variable change is applied to the whole
finite subtraction, including its Jacobian. Truncation errors are separate.
The historical SS charts are twice the low-r half. Use v20ab_fastss for
both halves, as explained in the erratum in derivations/v20ab_closure.md.
"""
from v20ab_rrsplit import atlas,subboxes,arb,ctx,ROOT,json
from v20ab_rrnode import node
from flint import arb_series
from itertools import product
from math import prod
import time
def modes(n,g,a,nu):
    # Return analytic jets of nu^((j+1)*[g>0]) times the regulated moment.
    assert g>0 or a==0
    out=[]
    for k in range(n):
        p=arb_series([0])
        q=arb_series([0])
        c=1
        for j in range(k+1):
            r=j+1-a
            if not r:
                assert g>0
                u=arb_series([arb(1)/g])
            else:u=(nu if g else 1)/(r+g*nu)
            p+=c*u;q-=c*u*u
            c=c*(-2)*(k-j)*(k+j)//((2*j+1)*(j+1))
        out.append((p,q))
    table=[]
    for i in range(n):
        co=[(arb((2*i+1)*k)/(2*n)).cos_pi()*(2 if k else 1)/n for k in range(n)]
        table.append(tuple(sum(x*c for x,c in zip(row,co)) for row in zip(*out)))
    return table

def sector(kind,z,bits,entry,box,n,order=None):
    """Return all Laurent coefficients down to -(1+number of mass axes).

    order=None uses the logarithmic power count of the physical integrand.
    Any larger positive orders on mass axes also work. The optional argument
    affects the finite truncation, not the limiting integral.
    """
    m=len(bits)
    b=[q[0] for q in box];h=[q[1]-q[0] for q in box]
    active=[q.is_zero() for q in b]
    gam=[q if covered else 0 for q,covered in zip(entry['mass'],active)]
    a=order or [int(g>0) for g in gam]
    N=1+sum(int(g>0) for g in gam)
    old=ctx.cap
    try:
        ctx.cap=N+1
        nu=arb_series([0,1])
        T=[modes(n,g,r,nu) for g,r in zip(gam,a)]
        xs=[(1-(arb(2*i+1)/(2*n)).cos_pi())/2 for i in range(n)]
        res=arb_series([0])
        arg=(kind,z,bits,entry['M'])
        for I in product(range(n),repeat=m):
            x=[xs[i] for i in I]
            xi=[b[j]+h[j]*y for j,y in enumerate(x)]
            u,F=node(*arg,xi)
            U=u/prod(t**g for t,g in zip(x,gam))
            pref=prod(h)*prod(t**k for t,k in zip(x,a))
            M=[T[j][i] for j,i in enumerate(I)]
            P=nu*F*prod(q[0] for q in M)
            for j in range(m):
                if not active[j]:continue
                d=node(*arg,xi,[int(k==j) for k in range(m)])[1]-F
                before=M[j][1]*(1 if gam[j] else nu)
                after=nu*M[j][0]*x[j].log()
                P+=d*(before-after)*prod(q[0] for k,q in enumerate(M) if k!=j)
            res+=P*pref*(nu*U.log()).exp()
        return {i-N:res[i] for i in range(N+1)}
    finally:ctx.cap=old

def sectors(z,kinds=('PP','PG','GP','PS','SS')):
    for kind,group in atlas().items():
        if kind not in kinds:continue
        for r in group['data']:
            for entry in r['charts']:
                for box in subboxes(kind,z,r['bits'],entry):yield kind,r['bits'],entry,box

def stable_sector(kind,z,b,e,q,n,order=None,dps=150,guard=24,max_dps=4800):
    """Raise working precision when nearly parallel projected lines cancel.
    The intervals enclose the truncated sum only."""
    while dps<=max_dps:
        with ctx.workdps(dps):
            row=sector(kind,z,b,e,q,n,order)
            tol=arb(10)**(-guard)
            if all(c.is_finite() and c.rad()<tol*(1+abs(c.mid())) for c in row.values()):
                return row,dps
        dps*=2
    raise ArithmeticError('Increase max_dps for this chart')

def partial_sum(z,n,kinds=('PP','PG','GP','PS','SS'),wide=False,dps=150):
    """Direct reference formula. Full four-dimensional sums are expensive."""
    with ctx.workdps(dps):
        out={}
        for kind,b,e,q in sectors(z,kinds):
            order=[256*sum(axis) if g and x.is_zero() else 0
                   for axis,g,(x,_) in zip(e['M'],e['mass'],q)] if wide else None
            for i,c in stable_sector(kind,z,b,e,q,n,order,dps=dps)[0].items():
                out[i]=out.get(i,arb(0))+c
        return out

def demo(n):
    with ctx.workdps(70):
        d=atlas()['PP']['data'][-1]
        b=d['bits'];f=d['charts'][-1]
        box=next(subboxes('PP',.5,b,f))
        start=time.time()
        a=sector('PP',.5,b,f,box,n)
        assert all(x.is_finite() for x in a.values())
        return dict(kind='PP',z=.5,bits=b,M=f['M'],n=n,finite_sum={k:c.str(23) for k,c in a.items()},elapsed=time.time()-start)
if __name__=='__main__':
    import sys
    rows=[]
    for n in map(int,sys.argv[1:]):
        z=demo(n);print(z,flush=True);rows.append(z)
        (ROOT/'results/v20ab_rrmoment.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
