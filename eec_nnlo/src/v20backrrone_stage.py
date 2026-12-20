"""Exact central Gaussian periods via two Schwinger pushforwards and rapidity interpolation."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(854)
from v20backgap12_gauss import families,H,tag
from v20backgap12_mirror import reflected_families
from v20backgap12_fan import groups,Geo
from v20backrrone_order import all_orders,getset
from v20treecalc import action,mzv
from v20rayform import Mat,Set,Stage,add,eye,ring,fkey,vectors,coefficients,zero
from v20raypush import forward
from v20input import Q,Poly as P,colors,results
from collections import defaultdict,Counter
from functools import lru_cache,cache
from itertools import permutations,product
from math import prod,comb
from flint import fmpq_series as Series,ctx
import sympy as sy
import numpy as np
import sys,json,time
ctx.threads=1
ctx.cap=max(ctx.cap,14)
def shape(fs,rows):
    h=H(fs)
    f,A=groups(h,rows)
    g=Geo(h,A).bounds()
    return h,f,A,g
def unpack(h,r):
    return ring().from_dict({tuple(map(int,m[:-1]))+(0,)*(12-len(h.fs)-1):int(c)for m,c in r.terms()})

def initial(h,A,ids):
    n=len(h.fs)+1
    X=ring().gens()[:n]
    W=[unpack(h,p)for p in (h.U,h.V,*h.B)]
    D={}
    for x,e in zip(X,[1,1]+[0]*(n-2)):add(D,x,eye(1),e)
    add(D,W[0],eye(1),2)
    add(D,W[1],eye(1),-3)
    for i in ids:add(D,W[i+2],eye(1),0)
    K=Set(D)
    piv=[K.lookup[fkey(x)]for x in X]
    orders=all_orders(getset([W[0],W[1]]+[W[2+i]for i in ids]),tuple(range(n)))
    orders=[u for u in orders if all(z>=2 for z in u[:-2])]
    assert orders,ids
    T=defaultdict(lambda:defaultdict(P))
    for (c,u,v,w),p in A.items():
        if any(j not in ids and w[j] for j in (2,4,5,6)):continue
        t,z=K.product(zip(W,(-u,-v,*[-x for x in w])))
        assert t==1
        for m,q in p.terms():
            V=list(z)
            for i,j in enumerate(piv):V[j]+=int(m[i])-int(i>=2)
            T[c][tuple(V)][int(m[-1])]+=q
    return D,T,min(orders)

def prep(D,T,order,N,verbose=False,keep=2):
    Z=mzv(N);C=Z.base
    V={c:vectors(k,N) for c,k in T.items()}
    t0=time.monotonic()
    for i,j in enumerate(order[:-keep]):
        L=Stage(D,order[i:])
        idx=Set(D).lookup.get(L.x0)
        omit=idx is None or all(k[idx]>=0 for rows in V.values()for k in rows)
        D,C=L.advance(C,Z,omit)
        if verbose:print('  stage',j,omit,C.nrows(),usage(),flush=True)
        V={c:forward(x,L)for c,x in V.items()if x}
        if verbose:print('  raw',sum(map(len,V.values())),time.monotonic()-t0,usage(),flush=True)
    return D,C,V

def apply(D,C,V,order,N,a,c,verbose=False,tilt=None,backend=None,keep=2):
    Z=mzv(N)if backend is None else backend
    kind=Stage if backend is None else backend.kind
    D=D.copy()
    if tilt is None:tilt=((fkey(ring().gens()[0]),1,0),(fkey(ring().gens()[1]),0,1))
    for name,t,u in tilt:
        D[name]=D[name]+eye(C.nrows())*(t*a+u*c)
    for i,j in enumerate(order[-keep:]):
        L=kind(D,order[i-keep:])
        idx=Set(D).lookup.get(L.x0)
        omit=idx is None or all(k[idx]>=0 for rows in V.values()for k in rows)
        D,C=L.advance(C,Z,omit)
        if verbose:print('  sec',j,omit,C.nrows(),usage(),flush=True)
        V={c:forward(x,L)for c,x in V.items()if x}
    return {c:sum(rows.values(),zero(N+1,C.nrows()))*C for c,rows in V.items()}

def trial(k,name):
    fam=families(k)
    fs=next(f for f in fam if tag(f)==name)
    h,f,A,g=shape(fs,fam[fs]);N=4+int(f<=0)
    print('input',name,'floor',f,'terms',len(A),g.stats(),flush=True)
    x=initial(h,A,(2,4,5,6)if False else tuple(j for j in (2,4,5,6)if any(w[j]for c,u,v,w in A)))
    print('orders',x[2],sum(map(len,x[1].values())),flush=True)
    S=prep(*x,N,True)
    now=time.monotonic()
    V=apply(*S,x[2],N,Q(1,12),Q(-1,6),True)
    print('applied',len(V),time.monotonic()-now,usage(),flush=True)
    print(next(iter(V.values())))
def denominator(g,a,c,N):
    W=g.V[:,0]*a+g.V[:,1]*c
    D=Counter();unscaled=0
    for cone in g.cones:
        local=Counter();h=0
        for j in cone:
            if g.low[j]>0:continue
            if W[j]:local[Q(int(g.slp[j]),int(W[j]))]+=1
            else:
                if not g.slp[j]:return
                h+=1
        D|=local
        unscaled=max(h,unscaled)
    d=P([1])
    for j,n in D.items():d*=P([j,1])**n
    return d,max(0,d.degree()+N-g.V.shape[1]+unscaled)

def samples(d,n):
    pts=[]
    for k in range(n+2):
        x=Q(1,k+11)
        assert d(x)
        pts.append(x)
    last=pts.pop()
    nodal=prod((P([-x,1])for x in pts),start=P([1]))
    low=next(i for i,x in enumerate(d.coeffs())if x)
    den=Series(d.coeffs()[low:],prec=low+1)
    for x in pts:
        g,r=divmod(nodal,P([-x,1]))
        assert not r
        p=g*(d(x)/g(x))
        ct=(Series(p.coeffs(),prec=low+1)/den)[low]
        chk=p(last)/d(last)
        yield x,ct,chk
    yield last,Q(0),Q(-1)

def final_gamma(f,N):
    # e^-2γb * Gamma(f-2b), possibly multiplied by b
    from v20backgap12_high import shift_gamma
    q=shift_gamma(f,N)
    V=[sy.S.One]
    for n in range(1,N+1):
        V.append(sy.expand(sum((2**k*sy.zeta(k)*V[n-k]for k in range(2,n+1)),sy.S.Zero)/n))
    return [sy.expand(sum(V[n-i]*sy.Rational(str(q[i]))for i in range(n+1)))for n in range(N+1)]

def stage_eval(h,f,A,g,verbose=False,allperms=False,chart=None,backend=None,keep=2,pusher=None):
    N=g.V.shape[1]+int(f<=0)
    ids=tuple(j for j in (2,4,5,6)if any(w[j]for c,u,v,w in A))
    if chart is None:D,T,order=initial(h,A,ids);tilt=None
    else:D,T,order,tilt=chart(h,A,ids)
    print('setup',order,sum(map(len,T.values())),usage(),flush=True)
    X=(pusher or prep)(D,T,order,N,verbose,keep)
    Z=mzv(N)
    if backend is not None:
        X=backend.translate(X,N)
        Z=backend
    def empty():return zero(N+1,len(Z.basis))
    Y=defaultdict(empty)
    modes=((1,1),(1,-2),(-2,1))
    if allperms or any(denominator(g,*m,N)is None for m in modes):modes=tuple(permutations((-2,3,-1),2))
    print('radial',X[1].nrows(),sum(map(len,X[2].values())),flush=True)
    for a,c in modes:
        q=denominator(g,a,c,N)
        assert q is not None,(a,c)
        U=defaultdict(empty)
        t0=time.monotonic()
        for x,p,d in samples(*q):
            V=apply(*X,order,N,x*a,x*c,tilt=tilt,backend=backend,keep=keep)
            for col,M in V.items():
                Y[col]+=M*(p/len(modes))
                U[col]+=M*d
        for col,M in U.items():
            for j,row in enumerate(M.tolist()):
                for i,w in enumerate(Z.w):
                    if j+w<=N:assert not row[i],(col,j,w,row[i],a,c,q)
        print('checked',a,c,q[1],round(time.monotonic()-t0,2),usage(),flush=True)
    pre=final_gamma(f,N)
    out={}
    for c in range(7):
        V=coefficients(Y[c],eye(len(Z.basis)),Z,N)
        A=[sy.expand(sum(pre[i-j]*V[j]for j in range(i+1)))for i in range(N+1)]
        if any(A[:N-4]):print('deep',c,A[:N-4],flush=True)
        out[colors[c]]={str(j-N):str(A[j])for j in range(N-4,N+1)}
    return out

def solve(k,name,fam=None,verbose=False):
    if fam is None:fam=reflected_families(k)if name.startswith('m_')else families(k)
    fs=next((f for f in fam if tag(f)==name.removeprefix('m_')),None)
    if not fs:return
    print('solve',k,name,flush=True)
    h,f,A,g=shape(fs,fam[fs])
    ans=stage_eval(h,f,A,g,verbose)
    out=results/f'v20backrrone_d4_{k}_{name}.json'
    out.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    if name in ('A1_A2_C1','A1_A2_A4'):
        chk=json.loads((results/'v20backrrone_A4C1.json').read_text('utf8'))[name][str(k)]
        assert chk==ans,[(c,j,chk[c][j],ans[c][j])for c in colors for j in ans[c]if chk[c][j]!=ans[c][j]][:4]
        print('reproduced beta',name,k,flush=True)
    return ans
if __name__=='__main__':
    k=int(sys.argv[1]);A=families(k);B=None
    for name in sys.argv[2:]:
        if name.startswith('m_') and B is None:B=reflected_families(k)
        solve(k,name,B if name.startswith('m_')else A,True)
