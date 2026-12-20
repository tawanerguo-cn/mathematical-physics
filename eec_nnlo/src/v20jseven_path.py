"""Alternative coordinates and path planner for the 7/15 forests."""
import v20jseven as base
from v20tree import (Set,expand,sparse,identity,exact,fkey,pp,ring,
                      firsts,deg,mul,power,plus,Geometry,Rat,Q,initial,scaled,ctx)
from v20lastpath import search0
from v20star import Star
from v20fraction import FractionChart
from v20rayaudit import audit
from collections import defaultdict
from functools import lru_cache
from math import prod

def change(D,E,repl,jac,variables):
    B={};G={}
    for i,k in enumerate(Set(D).keys):
        if D[k][0,0] or any(e[i]for e in E):
            G[i]=repl(k)
            for f,n in G[i]:expand(B,f,identity(1),n*int(D[k][0,0]))
    for f,n in jac:expand(B,f,sparse(1))
    for j in variables:expand(B,ring().gens()[j],sparse(1))
    K=Set(B);v=K.product(jac)
    q={i:K.product(t)for i,t in G.items()}
    out=defaultdict(Rat)
    for e,c in E.items():
        t=v
        for i,l in enumerate(e):
            if l:t=mul(t,power(q[i],l))
        out[t[1]]+=c*t[0]
    return {k:exact(w)for k,w in B.items()},{k:c for k,c in out.items()if c}

def shifted(R,D,E):
    # v=u*x3 with x3 the energy in the Gaussian chart before the 1+u rescaling.
    z=R.x[R.ext]
    def repl(k):
        P=pp(k)
        if not deg(k)[4]:return [(P,1)]
        assert deg(k)[4]==1
        H=P.derivative(4)
        return [((P-R.u*H)*z+R.u*H,1),(z,-1)]
    return change(D,E,repl,[(z,-1)],R.vars)

def squeezed(D,E,p,variables):
    # Undo the common factor 1+u on the external pair corner. This sends
    # the divergent simultaneous scaling to a single face u=infinity.
    h=1+ring().gens()[4]
    axes=(2,3,7+p[0])
    def repl(f):
        def n(m):return sum(m[j]for j in axes)
        d=max(n(m)for m,c in f)
        if not d:return [(pp(f),1)]
        P=sum((ring().from_dict({m:c})*h**(d-n(m)) for m,c in f),ring().constant(0))
        return [(P,1),(h,-d)]
    return change(D,E,repl,[(h,-3)],variables)

def geometry(k,c,v,kind):
    I,p,J=k
    if kind.startswith('ratio.'):
        from v20jthirteen_axes import axis
        _,base0,a,b=kind.split('.')
        D,E,var=geometry(k,c,v,base0)
        H,A=axis(D,E,(int(a),int(b)),var)
        return H,A,var
    if kind in ('raw','scaled'):
        D={f:exact(t)for f,t in (initial if kind=='raw'else scaled)(*k).items()}
        var=tuple(sorted([0,1,2,3,4]+[j+7 for j in p]))
        return D,None,var
    if kind=='reverse':
        def mask(m):return (m&3)|((m&4)<<1)|((m&8)>>1)
        assert p==(4,)
        k=(tuple(map(mask,I)),p,tuple(map(mask,J)))
        v=[(j,(x[0],x[1],x[3],x[2]),(d[1],d[0],d[3],d[2],d[4]),a,b)for j,x,d,a,b in v]
    R={'fraction':FractionChart,'geometry':Geometry,'squeeze':base.prefer(k)}.get(kind,Star)(*k)
    assert len(p)<2 or 4 not in p or kind in ('fraction','squeeze')
    D,E=R.lean(R.expression(c,v))
    if kind=='shift':D,E=shifted(R,D,E)
    if kind=='squeeze':D,E=squeezed(D,E,p,R.vars)
    return D,E,tuple(sorted(R.vars))

@lru_cache(None)
def choices(K,var):
    paths=[t for t in firsts(K,var)if min(t[0])>0]
    if paths:return [(False,path,prod(w)) for w,path,tail in paths]
    special=search0(K,var)
    return [(bool(v[2]),v[-2],v[3]) for v in special if min(v[4])>0 and not v[0]and (not v[2]or v[4][-1]==2)]

def paths(D,var):return choices(frozenset(k for k in D if len(k)>1),var)

def check(D,E,order):
    if not E:return dict(rays=0,bad=[])
    rays=audit(D,E,list(order),False)
    return dict(rays=len(rays),bad=[v for v in rays if v[1]==0 and v[2]<=0])

def methods(k):
    p=k[1]
    if 4 not in p:return ['star','shift','raw','scaled']
    if len(p)==1:return ['squeeze','geometry','fraction','reverse','raw','scaled']
    return ['squeeze','fraction','raw','scaled']
def survey():
    ctx.cap=max(ctx.cap,14)
    data=base.domain();out=base.stored()
    for k,T in sorted(data.items(),key=lambda x:(len(x[0][1]),x[0])):
        if 4 not in k[1]and k[0]!=(7,15):continue
        c=min(T,key=lambda c:len(T[c]))
        if (k,c)in out:continue
        if 4 not in k[1]:
            D,E,var=geometry(k,c,T[c],'star')
            if firsts(frozenset(w for w in D if len(w)>1),var):continue
        row=[]
        for kind in methods(k):
            try:
                D,E,var=geometry(k,c,T[c],kind)
                V=paths(D,var)
                if not V:row.append((kind,'no'));continue
                last,order,n=V[0]
                if E is None:row.append((kind,order,n,last,'unchecked'));continue
                a=check(D,E,order)
                row.append((kind,len(E),order,n,last,a['bad']))
            except Exception as exc:row.append((kind,repr(exc)[:140]))
        print(k,c,row,flush=True)
if __name__=='__main__':survey()
