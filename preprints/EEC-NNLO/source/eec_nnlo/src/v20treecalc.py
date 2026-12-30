"""Integrate a positive forest by logarithmic transport."""
from v20tree import *
from v20raycalc import normalise
from v20jetline import mzv,sumrows
from v20raypush import forward
import sympy as sy
import time,json,gc
def action(D,A,order,Z,N,show=False,C=None):
    if C is None:C=Z.base
    now=time.monotonic()
    assert N>=Z.N
    for i,j in enumerate(order):
        if not A:return [sy.S.Zero]*(N+1)
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,L.n,L.s,len(A),drop,L.flags,flush=True)
        D,C=L.advance(C,Z,drop)
        A=forward(A,L,show)
        if show:print('out',j,C.nrows(),len(A),round(time.monotonic()-now,2),flush=True)
    for k in A:
        for u,f in zip(k,Set(D).keys):
            if u:assert len(f)==1,(u,pp(f))
    V=sum(A.values(),zero(N+1,C.nrows()))
    assert all(not a for row in V.tolist()[:N-Z.N]for a in row)
    return coefficients(V,C,Z,N)
def evaltree(key,col,show=False,data=None,choice=0,kind=Geometry):
    ctx.cap=max(ctx.cap,14)
    I,p,J=key
    T=defaultdict(int)
    if data is None:data=cases(col)[key]
    used=[]
    for q in ((0,)if getattr(kind,'single',False)else sectors(p)):
        R=kind(I,p,J,q)
        D,E=R.lean(R.expression(col,data))
        orders=R.paths(D)
        if not orders:raise NotImplementedError((key,q))
        order=orders[choice][1]
        d=len(order);N=d+2
        assert all(f.prec>N for f in E.values())
        A=vectors(E,N)
        used.append(order)
        if show:print('order',order,len(A),flush=True)
        S=normalise(action(D,A,order,mzv(N),N,show),d)
        for i,z in S.items():T[i]+=z
    return dict(I=I,edges=p,J=J,count=len(data),id=data[0][-1],forest=used,method=kind.__name__,
                b={str(i):str(sy.expand(z))for i,z in T.items()if sy.expand(z)})
def check(item):
    root=json.loads((results/'v20jetline_7_FFf.json').read_text(encoding='utf8'))
    for v in root['rows']:
        if tuple(v['I'])==item['I']and tuple(v['J'])==item['J']and tuple(v['edges'])==item['edges']:
            checkeq(v,item);return True
    return False
def checkeq(v,item):
    for i in set(v['b'])|set(item['b']):
        z=sy.expand(sy.sympify(v['b'].get(i,'0'))-sy.sympify(item['b'].get(i,'0')))
        assert not z,(i,z)
if __name__=='__main__':
    for k in [((7,15),(),()),((7,15),(0,),(5,13)),((7,15,15),(1,),()),((7,15),(0,3),(5,)),((7,15),(1,2),()),((7,15,15),(1,2),())]:
        print(k,flush=True)
        v=evaltree(k,3,True)
        print(v,check(v),flush=True)
