"""Combine bare hard-loop Taylor coefficients with logarithmic periods."""
from v20r00_taylor import *
from v20r00_chart import best
from v20raypush import Stage,Set,Mat,MZV,eye,zero,deg,coefficients,forward
from v20rvjet_rat import gamma,reg,s,combine,norm,Series
from v20mzv import hpl
from v20kq import expgen
import json,sys,gc

@lru_cache(None)
def mzv(N):return MZV(N)
@lru_cache(None)
def pref(N):
    # Gamma(1-b) from the projective loop integral, together with norm().
    # log Gamma(1-b)^2 / (Gamma(1+b) Gamma(1+2b) Gamma(1-2b)).
    g=expgen(lambda j:2-(-1)**j-(-2)**j-2**j,N)
    return [sum((-1)**(j-k)*g[k]for k in range(j+1))/2 for j in range(N+1)]

def prepare(N,E,piv,A,K):
    D,mon,J=setup(N,E,piv)
    X=Set(D)
    q,key=X.product(J)
    assert q==1
    V=[]
    for i,L in enumerate(mon):
        if i==6 and 14 not in E or i==7 and 13 not in E:
            V.append([])
        else:
            q,u=X.product(L)
            assert q==1
            V.append([(a,h)for a,h in enumerate(u)if h])
    out={}
    for t,T in A.items():
        d={}
        for e,z in T.items():
            k=list(key)
            for i,j in enumerate(e):
                if j:
                    for a,h in V[i]:k[a]+=j*h
            addto(d,tuple(k),z)
        def vec(v):
            q=Series(v.u.coeffs(),prec=K+1)/Series(v.v.coeffs(),prec=K+1)
            return Mat([[q[i]]for i in range(K+1)])
        d={k:vec(v)for k,v in d.items()if v}
        if d:out[t]=d
    return D,out
def solve(N,E,limit=0,ids=None,show=False,fast=True,poly=False,sparse=True):
    cost,weights,piv,path=best(N,E)
    d=len(path)
    K=d+1
    if fast:
        from v20r00_pack import prepare_fast
        D,A=prepare_fast(N,E,piv,limit,ids,show)
    else:
        T=taylor(N,E,limit,ids,show)
        if not T:return []
        D,A=prepare(N,E,piv,T,K)
        del T
    return integrate(D,A,path,show,poly,sparse)

def integrate(D,A,path,show=False,poly=False,sparse=True):
    K=len(path)+1
    if not A:return []
    C=(Z:=mzv(K)).base
    if show:print('first',len(A),[len(v)for v in A.values()],time.monotonic(),flush=True)
    if poly:
        from v20r00_poly import convert,Project
        A={u:w for u,T in A.items()if(w:=convert(T,Set(D)))}
        if show:print('dense',[[len(x)for p,x in W.values()]for W in A.values()],time.monotonic(),flush=True)
    for i,j in enumerate(path):
        if not A:return []
        L=Stage(D,path[i:])
        if show:print('push',j,L.n,L.s,L.flags,time.monotonic(),flush=True)
        if len(path)-i==1 and (L.s>2 or poly):
            from v20last import close
            L.E=eye(L.dim);L.out=zero(L.dim,1)
            L.outconn={f:None for f in D if not deg(f)[j]}
            if poly:proj=Project(L,K)
            def value(T):
                from v20jetdbl_general_prepare import terminal
                h=proj.final(T)if poly else terminal(T,L)
                if L.s==2:return coefficients(h,L.boundary(C,Z),Z,K)
                if L.s==4:
                    from v20jetdbl_general import close as resolve
                    return resolve(L,C,Z,h)
                return close(L,C,Z,h)
            break
        k=Set(D).lookup.get(L.x0)
        drop=k is None or (all(t[k]>=0 for T in A.values()for t,v in T.values())if poly else all(t[k]>=0 for T in A.values()for t in T))
        D,C=L.advance(C,Z,drop)
        if poly:
            proj=Project(L,K)
            A={u:v for u,T in A.items()if(v:=proj.push(T))}
            if show:print('dense',[[len(x)for p,x in W.values()]for W in A.values()],time.monotonic(),flush=True)
        elif sparse=='transfer':
            from v20rhard_fast import transfer,DenseStage
            from v20penraw import compact
            def prop(T):
                try:
                    U=transfer(T,L,K,1,show,lambda B,keys,m:compact(B,keys,path[i+1:]))[0]
                except DenseStage:
                    if len(T)<=128:raise
                    U=None
                if U is None:
                    gc.collect()
                    F=list(T);j0=len(F)//2
                    U=prop({k:T[k]for k in F[:j0]})
                    for k,v in prop({k:T[k]for k in F[j0:]}).items():addto(U,k,v)
                    U={k:v for k,v in U.items()if v}
                if len(U)>300 and len(path)-i<=4:U=compact(U,D,path[i+1:])
                return U
            A={u:v for u,T in A.items()if(v:=prop(T))}
        elif sparse and sum(map(len,A.values()))>500:
            from v20r00_push import Transverse
            P=Transverse(L,K)
            A={u:v for u,T in A.items()if(v:=P.project(T))}
            P.factor.cache_clear();P.shift.cache_clear();P.block.cache_clear()
        else:A={u:v for u,T in A.items()if(v:=forward(T,L))}
        if show:print('new',j,[len(v)for v in A.values()],C.nrows(),time.monotonic(),flush=True)
    else:
        assert not D
        def value(T):
            return coefficients(sum(T.values(),zero(K+1,C.nrows())),C,Z,K)
    ans=[]
    for (c,n),T in A.items():
        v=value(T)
        for j in range(K+1):
            w=s.expand(sum(v[i]*pref(K)[j-i]for i in range(j+1)))
            if w:ans.append([colors[c],n,0,j-K,str(w)])
    return sorted(ans)
def run(i,limit=0,show=False,poly=False):
    N,E=list(groups())[i]
    ids=[g for g,*_ in groups()[N,E]]
    t0=time.monotonic()
    ans=solve(N,E,limit,None,show,poly=poly)
    p=results/f'v20r00_{i:02d}_{limit}.json'
    out=dict(N=N,E=E,plan=best(N,E),ids=ids,limit=limit,terms=ans)
    p.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('done',i,len(ids),len(ans),round(time.monotonic()-t0,2),flush=True)
    angular.cache_clear()
    gc.collect()
    return out
if __name__=='__main__':
    for i in sys.argv[1:]:run(int(i),show=True)
