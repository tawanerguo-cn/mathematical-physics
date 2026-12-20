"""Residue of a single u=infinity face in a logarithmic Schwinger chart."""
from collections import defaultdict
from v20jseven_path import (pp,ring,deg,identity,expand,exact,sparse,
                            Set,Rat,Q,change,mul,power,plus,paths,check)
from v20jseven import action,normalise,mzv,vectors
from v20tree import fkey

def top(D,E,var,j=4):
    """Return the exact [u^-1] coefficient including the subleading Taylor
    term if the degree at infinity is zero. Requires a zero b slope.
    """
    x=ring().gens()[j]
    v0=tuple(a for a in var if a!=j)
    keys=Set(D).keys;H={};terms=[];linear=[];twist=0
    for i,k in enumerate(keys):
        l=int(D[k][0,0]);P=pp(k);d=deg(k)[j]
        assert d<=1,(d,P)
        if d:
            twist+=l
            lead=P.derivative(j);r=P-lead*x
            linear.append((i,l,lead,r))
        else:lead=P
        terms.append(lead)
        expand(H,lead,identity(1),l)
    assert twist==0
    for i in v0:expand(H,ring().gens()[i],sparse(1))
    K=Set(H);V=[K.product([(p,1)])for p in terms]
    shifts={}
    for i,l,lead,r in linear:
        if not r:continue
        shifts[i]=[]
        for m,z in r.terms():
            a=ring().from_dict({m:z})
            shifts[i].append(K.product([(a,1),(lead,-1)]))
    out=defaultdict(Rat)
    for k,g in E.items():
        order=1+sum(k[i]for i,*_ in linear)
        if order<0:continue
        assert order<=1,order
        w=K.one
        for i,a in enumerate(k):
            if a:w=mul(w,power(V[i],a))
        if order==0:out[w[1]]+=w[0]*g
        else:
            for i,l,lead,r in linear:
                if r and (k[i]or l):
                    e=g*Rat([k[i],l])
                    for t in shifts[i]:
                        a,v=mul(w,t)
                        out[v]+=a*e
    return {k:exact(w)for k,w in H.items()},{k:g for k,g in out.items()if g},v0

def residue(D,E,var,show=False,extra=0):
    H,F,V=top(D,E,var)
    if not F:return dict(chart='empty',zero=True)
    plans=paths(H,V)
    if not plans:raise ValueError('no path for u face')
    last,path,cost=plans[0]
    assert not last
    a=check(H,F,path)
    assert not a['bad'],a
    n=len(path)+extra;N=n+3
    R=action(H,vectors(F,N),path,mzv(N),N,show)
    u=normalise(R,n+1)
    return dict(order=path,terms=len(F),audit=a,zero=not any(u.values()),
                b={str(i):str(q)for i,q in u.items()if q})

def raytop(D,E,var,order,ray,j=4):
    """Extract a general scaling face in the gauge t=u, z_i=Z_i*t^-v_i.
    The return includes the last nonzero coordinate in the elimination order.
    """
    v=dict(zip(order,ray));assert v[j]==-1
    last=next(i for i in reversed(order)if v[i])
    axis=tuple(a for a in var if a!=j)
    keys=Set(D).keys;H={};levels=[];shift={}
    for i,f in enumerate(keys):
        vals=defaultdict(dict)
        for m,c in f:
            h=-sum(m[k]*a for k,a in v.items())
            n=list(m);n[j]=0
            vals[h][tuple(n)]=c
        top=max(vals);q=ring().from_dict(vals[top])
        p=ring().from_dict(vals[top-1])
        levels.append((top,q,p,int(D[f][0,0])))
        expand(H,q,identity(1),int(D[f][0,0]))
    assert not sum(d*n for d,a,b,n in levels)
    for i in axis:expand(H,ring().gens()[i],sparse(1))
    K=Set(H);lead=[K.product([(q,1)])for d,q,p,n in levels]
    for i,(d,q,p,n) in enumerate(levels):
        if not p:continue
        shift[i]=[K.product([(ring().from_dict({m:c}),1),(q,-1)])for m,c in p.terms()]
    out=defaultdict(Rat)
    for k,g in E.items():
        n=sum(m*l[0]for m,l in zip(k,levels))-sum(v.values())
        if n<0:continue
        assert n<=1,n
        w=K.one
        for i,a in enumerate(k):
            if a:w=mul(w,power(lead[i],a))
        if n==0:out[w[1]]+=w[0]*g
        else:
            for i,terms in shift.items():
                slope=levels[i][-1]
                if not slope and not k[i]:continue
                b=g*Rat([k[i],slope])
                for s in terms:
                    c,x=mul(w,s)
                    out[x]+=c*b
    return {k:exact(m)for k,m in H.items()},{k:g for k,g in out.items()if g},axis,(last,v[last])

def match(D,E,var,order,a,report=False):
    """Match the sequential finite part to the original u^(-eta) prescription."""
    from v20tree import Mat,eye,zero,join
    assert len(a['bad'])==1
    ray=a['bad'][0][0]
    H,F,V,(last,val)=raytop(D,E,var,order,ray)
    info=dict(last=last,val=val,terms=len(F))
    if not F:return {**info,'zero':True},{}
    assert abs(val)==1
    P=paths(H,V)
    if not P:raise NotImplementedError(('no face order',last,val,len(F),[str(pp(k))for k in H]))
    no,ord0,n=P[0]
    if no:raise NotImplementedError(('signed face',ord0))
    diag=check(H,F,ord0)
    assert not diag['bad'],diag
    d=len(order);N=d+2;Z=mzv(N)
    if report:print('face',ord0,len(F),last,val,flush=True)
    if last==4:
        Y=action(H,vectors(F,N),ord0,Z,N,report)
        raw=normalise(Y,d-1);corr={}
    else:
        # The logarithm is relative to the ORIGINAL projective gauge.
        g,=set(range(4))-set(order)
        K={f:eye(2)*m[0,0]for f,m in H.items()}
        u=Mat([[0,0],[1,0]])
        assert last<4 or last in (7,8,9,10,11)
        K[fkey(ring().gens()[last])]-=u*val
        K[fkey(ring().gens()[g])]+=u*val
        outs=[]
        for index in (0,1):
            A={k:Mat([[p[i]if t==index else 0 for t in (0,1)]for i in range(N+1)])for k,p in F.items()}
            Y=action(K,A,ord0,Z,N,report,join(Z.base,zero(1,Z.r)))
            outs.append(normalise(Y,d-int(index==0)))
        raw,corr=outs
    info.update(order=ord0,audit=diag,zero=not any(raw.values()),
                residue={str(i):str(q)for i,q in raw.items()if q},
                correction={str(i):str(q)for i,q in corr.items()if q})
    return info,corr

