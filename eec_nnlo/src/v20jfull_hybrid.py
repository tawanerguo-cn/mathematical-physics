"""Gaussian leaf plus unscaled Schwinger coordinates on the residual cycle."""
from v20jfull import *
from v20fraction import FractionChart
from v20raycompress import common
def choosevars(p):return tuple([0,1,2,3]+[7+i for i in p])
def transfer(f,chart):
    g=ring().gens();m=(0,)*12
    H={}
    forms={}
    for i,values in chart:
        w=g[i];u=w+sum(g[e]for e in values)
        forms[i]=(u,1)
        for e in values:forms[e]=(u*g[e],w)
        H[i]=(w,u,values)
    d={i:max(sum(a[e]for e in vals)for a,c in f)for i,(_,_,vals)in H.items()}
    P=ring().constant(0)
    for a,c in f:
        q=c
        for i,(w,u,vals)in H.items():
            n=sum(a[e]for e in vals)
            q=q*w**(d[i]-n)*u**(n+a[i])
        for i,v in enumerate(a):
            if i not in H and v:q*=g[i]**v
        P+=q
    return [(P,1),*[(g[i],-v)for i,v in d.items()if v]]
@lru_cache(None)
def hybrid_D(p,J,chart0):
    old=chart(p,J);g=ring().gens()
    maps={};H={};jac=[]
    for i,vals in chart0:
        n=len(vals)+1
        jac += [(g[i]+sum(g[e]for e in vals),n),(g[i],-n)]
    for f,M in old.items():
        T=transfer(f,chart0)
        maps[f]=T
        for P,c in T:expand(H,P,identity(1),c*int(M[0,0]))
    for v,d in jac:expand(H,v,sparse(1))
    for i in choosevars(p):expand(H,g[i],sparse(1))
    K=Set(H)
    return {s:exact(v)for s,v in H.items()},[K.product(maps[f])for f in Set(old).keys],K.product(jac)
def clean(D,A):
    K=Set(D);g=ring().gens()
    inds={i:K.lookup.get(fkey(w))for i,w in enumerate(g)}
    H={};Y=defaultdict(Poly)
    drop=set()
    for i,k in enumerate(K.keys):
        if not D[k][0,0]and len(k)>1 and all(v[i]>=0 for v in A):drop.add(i)
        else:H[k]=D[k]
    for v,c in A.items():
        q=prod((pp(K.keys[i])**v[i]for i in drop),start=ring().constant(1))
        for p,t in q.terms():
            h=list(v)
            for i,d in enumerate(p):
                if d:h[inds[i]]+=int(d)
            Y[tuple(q for i,q in enumerate(h)if i not in drop)]+=t*c
    return H,{h:y for h,y in Y.items()if y}
def hybrid(key,data,ch):
    I,p,J=key
    a,V=angular(I,p,J,data)
    D,maps,v0=hybrid_D(p,J,ch)
    T=defaultdict(Poly)
    for e,t in V.items():
        v=v0
        for x,m in zip(maps,e):
            if m:v=mul(v,power(x,m))
        T[v[1]]+=t*v[0]
    return clean(D,{k:v for k,v in T.items()if v})
def hybrid_paths(p,J,ch):
    D,_,_=hybrid_D(p,J,ch)
    V={k:t for k,t in D.items()if t[0,0]or len(k)==1}
    g=ring().gens()
    for m in J:
        for f,d in transfer(fkey(sum(g[i]for i in range(4)if m>>i&1)),ch):
            for k,n in facts(f):V[k]=D[k]
    return search0(V,choosevars(p))
if __name__=='__main__':
    for p in ((0,1,2),(0,1,2,3)):
        for ch in (((3,(8,)),),((2,(7,9)),),((2,(7,9)),(3,tuple(k+7 for k in p if k in (1,3))))):
            for J in ((),(5,),(5,7),(5,13),(7,)):
                V=hybrid_paths(p,J,ch)
                print(p,ch,J,len(V),V[:1],flush=True)
